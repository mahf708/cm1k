#include "radiation/cm1k_radiation.hpp"

#include "driver/cm1k_model.hpp"
#include "io/cm1k_output_impl.hpp"
#include "share/cm1k_libm.hpp"
#include "share/cm1k_math.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cm1k {

namespace {

constexpr Real kDegrad = Real(3.1415926535897932384626433)/180.0_r;
constexpr Real kDpd = 360.0_r/365.0_r;          // degrees the earth moves in a day
// LANDUSE.TBL, category 16 (water): emissivity and albedo. xland = 2: water.
constexpr Real kEmiss = 0.98_r, kAlbd = 8.0_r/100.0_r, kXland = 2.0_r;

// julday (init_physics.F): day of the year, 1..366
int day_of_year(int year, int month, int day) {
  constexpr int before[12] = {0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334};
  const bool leap = (year%4 == 0 && year%100 != 0) || year%400 == 0;
  return before[month - 1] + day + (leap && month > 2 ? 1 : 0);
}

// cal_cldfra1: cloud fraction after Xu and Randall (1996) from the humidity
// relative to saturation over water and ice, weighted by their share in qcld
KOKKOS_FUNCTION Real cloud_fraction(Real t, Real p, Real qv, Real qc, Real qi, Real qs) {
  constexpr Real alpha0 = 100.0_r, gamma = 0.49_r, qcldmin = 1.0e-12_r, pexp = 0.25_r, rhgrid = 1.0_r;
  constexpr Real svp1 = 0.6112_r, svp2 = 17.67_r, svpi2 = 21.8745584_r, svp3 = 29.65_r, svpi3 = 7.66_r, svpt0 = 273.15_r;
  constexpr Real ep_2 = 287.04_r/461.5_r;
  const Real qcld = qi + qc + qs;
  if (qcld < qcldmin) return 0.0_r;
  const Real tc = t - svpt0;
  const Real esw = 1000.0_r*svp1*libm::exp(svp2*tc/(t - svp3));
  const Real esi = 1000.0_r*svp1*libm::exp(svpi2*tc/(t - svpi3));
  const Real qvsw = ep_2*esw/(p - esw);
  const Real qvsi = ep_2*esi/(p - esi);
  const Real weight = (qi + qs)/qcld;
  const Real qvs = (1 - weight)*qvsw + weight*qvsi;
  const Real rhum = qv/qvs;
  if (rhum >= rhgrid) return 1.0_r;
  const Real subsat = Kokkos::max(1.0e-10_r, rhgrid*qvs - qv);
  const Real arg = Kokkos::max(-6.9_r, -alpha0*qcld/libm::pow(subsat, gamma));
  const Real cf = libm::pow(Kokkos::max(1.0e-10_r, rhum)/rhgrid, pexp)*(1.0_r - libm::exp(arg));
  return cf < 0.01_r ? 0.0_r : cf;
}

} // namespace

Sun sun_at(const Config::Radiation& o, int testcase, double mtime, Real dtrad) {
  Sun s;
  const int jday = day_of_year(o.year, o.month, o.day);
  s.julian = Real(double(Real(jday) - 1.0_r + Real(o.hour)/24.0_r + Real(o.minute)/(60.0_r*24.0_r))
                  + (o.second + mtime)/double(60.0_r*60.0_r*24.0_r));
  // radconst
  const Real sinob = std::sin(23.5_r*kDegrad);
  const Real sxlong = kDpd*(s.julian >= 80.0_r ? s.julian - 80.0_r : s.julian + 285.0_r)*kDegrad;
  s.declin = std::asin(sinob*std::sin(sxlong));
  const Real rjul = s.julian*360.0_r/365.0_r*kDegrad;
  const Real eccfac = 1.000110_r + 0.034221_r*std::cos(rjul) + 0.001280_r*std::sin(rjul) + 0.000719_r*std::cos(2*rjul)
                      + 0.000077_r*std::sin(2*rjul);
  s.solcon = 1370.0_r*eccfac;
  // calc_coszen at the middle of the radiation interval, with the equation of time
  const Real xtime = Real((mtime + double(0.5_r*dtrad))/60.0);
  const Real da = 6.2831853071795862_r*(s.julian - 1)/365.0_r;
  const Real eot = (0.000075_r + 0.001868_r*std::cos(da) - 0.032077_r*std::sin(da) - 0.014615_r*std::cos(2*da)
                    - 0.04089_r*std::sin(2*da))*229.18_r;
  const Real xt24 = std::fmod(xtime, 1440.0_r) + eot;
  // gmt with the start minute and second, as cm1-ucla since e640474 (item A12; radiation_driver.F)
  const Real gmt = Real(o.hour) + Real(o.minute)/60.0_r + Real(o.second)/3600.0_r;
  const Real tloctm = gmt + xt24/60.0_r + o.ctrlon/15.0_r;
  const Real hrang = 15.0_r*(tloctm - 12.0_r)*kDegrad;
  const Real xxlat = o.ctrlat*kDegrad;
  const Real cosz = std::sin(xxlat)*std::sin(s.declin) + std::cos(xxlat)*std::cos(s.declin)*std::cos(hrang);
  s.coszen = std::min(std::max(cosz, -1.0_r), 1.0_r);
  if (testcase == 8) {                           // Bretherton et al. (2005)
    s.solcon = 650.83_r;
    s.coszen = std::cos(50.5_r*phys::pi/180.0_r);
  }
  return s;
}

double Radiation::next_call_after(int nstep, double mtime, Real dt, Real dtrad) {
  auto advance = [&](double& radtim, double t) { do radtim += double(dtrad); while (!(radtim > t)); };
  double radtim = 0.0, t = 0.0;
  advance(radtim, t);
  for (int n = 1; n <= nstep; ++n) {
    t += double(dt);
    if (t >= radtim - 0.1*double(dt)) advance(radtim, t);
  }
  if (t == mtime) return radtim;
  return (std::floor(mtime/double(dtrad)) + 1.0)*double(dtrad);   // the time step has changed
}

std::vector<std::pair<const char*, FArray2*>> Radiation::fluxes() {
  auto& l = m_lw;
  auto& s = m_sw;
  return {{"lwupt", &l.lwupt}, {"lwuptc", &l.lwuptc}, {"lwdnt", &l.lwdnt}, {"lwdntc", &l.lwdntc}, {"lwupb", &l.lwupb},
          {"lwupbc", &l.lwupbc}, {"lwdnb", &l.lwdnb}, {"lwdnbc", &l.lwdnbc}, {"glw", &l.glw}, {"olr", &l.olr}, {"lwcf", &l.lwcf},
          {"swupt", &s.swupt}, {"swuptc", &s.swuptc}, {"swdnt", &s.swdnt}, {"swdntc", &s.swdntc}, {"swupb", &s.swupb},
          {"swupbc", &s.swupbc}, {"swdnb", &s.swdnb}, {"swdnbc", &s.swdnbc}, {"gsw", &s.gsw}, {"swcf", &s.swcf},
          {"swddir", &s.swddir}, {"swddni", &s.swddni}, {"swddif", &s.swddif}, {"swdownc", &s.swdownc},
          {"swddnic", &s.swddnic}, {"swddirc", &s.swddirc}};
}

void Radiation::setup(Model& m) {
  const auto& c = m.config();
  const auto& b = m.grid().b;
  m_adaptive = c.adapt_dt == 1;
  // With adapt_dt = 1 the interval is dtrad or the longest step at a call so far. A restart gets the latter from the file: the step at
  // which it starts does not count.
  m_dtrad = m_adaptive && m.restoring() ? c.radiation.dtrad : std::max(c.radiation.dtrad, m.dt());
  if (m_dtrad > c.radiation.dtrad) m_longest = double(m_dtrad);
  const auto prs0 = m.grid().prs0.to_host();
  const auto& g = m.grid();
  rrtmg::Rrtmg::Options o;
  o.ni = b.ni; o.nj = b.nj; o.nk = b.nk;
  o.g = m.constants().g;
  o.p_top = g.cgt1*prs0(b.nk) + g.cgt2*prs0(b.nk - 1) + g.cgt3*prs0(b.nk - 2);
  o.year = c.radiation.year;
  o.full_sun = c.radiation.full_sun;
  o.limit_direct = c.radiation.fix_swddni;
  o.clear_sky = c.diagfrq > 0;
  o.scratch_bytes = size_t(c.radiation.scratch_gib*double(size_t(1) << 30));
  m_scheme = std::make_unique<rrtmg::Rrtmg>(o, m.decomp());

  if (!m_lw.lwten.is_allocated()) {
    const std::vector<std::pair<const char*, FArray3*>> heating{{"lwten", &m_lw.lwten}, {"swten", &m_sw.swten}};   // named: for nvcc 12
    for (const auto& [n, a] : heating) {
      *a = FArray3(n, {b.ib, b.jb, b.kb}, {b.ie, b.je, b.ke});
      m.fields().add(n, *a);
    }
    for (const auto& [n, a] : fluxes()) {
      *a = FArray2(n, {b.ib, b.jb}, {b.ie, b.je});
      m.fields().add(n, *a);
    }
    if (c.radiation.keep_cldfra) {
      m_cldfra = FArray3("cldfra", {1, 1, 1}, {b.ni, b.nj, b.nk});
      m.fields().add("cldfra", m_cldfra);
    }
    if (c.diagfrq > 0)
      for (int n = 0; n < 3; ++n) {
        const char* names[3] = {"swtenc_mean", "lwtenc_mean", "cldfra_mean"};
        m_mean[n] = FArray1(names[n], {1}, {b.nk});
        m_mean[n].fill(-999999.9_r);             // missing, until the next call after a restart from a file without them
        m.fields().add(names[n], m_mean[n]);
      }
  }
}

std::vector<std::string> Radiation::warnings(const Model& m) const {
  std::vector<std::string> w;
  const auto& r = m.config().radiation;
  const auto& g = m.grid();
  const auto prs0 = g.prs0.to_host();
  const int nk = g.b.nk;
  const Real p_top = g.cgt1*prs0(nk) + g.cgt2*prs0(nk - 1) + g.cgt3*prs0(nk - 2);
  if (!r.full_sun && !(std::log(0.005_r*p_top) <= 4.56_r))      // as ShortwaveScheme's tropopause, with the base state
    w.push_back("the model top (" + std::to_string(int(p_top/100)) + " hPa) is so low that RRTMG, like CM1's, loses 7.2% of the sunlight (rad_full_sun = 0, stock CM1); "
                "rad_full_sun = 1, the default, corrects it");
  return w;
}

void Radiation::initialize(Model& m) {
  setup(m);
  m_radtim = next_call_after(m.nstep(), m.mtime(), m.dt(), m_dtrad);
  if (m.restoring()) return;        // the model fills the fields
  if (m.nstep() == 0) {
    call(m);
    return;
  }
  // the Fortran's state dumps do not hold the heating of the last call
  const DumpReader* r = m.restart_dump();
  if (!r || !r->has("lwten") || !r->has("swten"))
    throw std::runtime_error("cm1k: radiation cannot start at step " + std::to_string(m.nstep()) + ": the dump has no lwten and swten");
  m.read_field(*r, "lwten", m_lw.lwten, Stagger::C);
  m.read_field(*r, "swten", m_sw.swten, Stagger::C);
}

void Radiation::restart_fields(RestartFields& r) {
  r.carry("lwten");
  r.carry("swten");
  for (const auto& f : fluxes()) r.carry(f.first);
  if (m_cldfra.is_allocated()) r.optional_carry("cldfra");
  for (const auto& a : m_mean) if (a.is_allocated()) r.optional_carry(a.label());
  // next_call_after() needs a constant step
  if (m_adaptive) r.optional_scalar("longest", &m_longest);
  if (m_adaptive) r.scalar("radtim", &m_radtim);
  else r.scalar_or_found("radtim", &m_radtim);
}

// solve1.F, eqtset = 2
void Radiation::add_tendencies(Model& m) {
  const auto& b = m.grid().b;
  const auto thten1 = m.ten().thten1, ppi = m.state().ppi, swten = m_sw.swten, lwten = m_lw.lwten;
  const auto pi0 = m.grid().pi0;
  const Real rovcp = m.constants().rovcp;
  Kokkos::parallel_for("rad_heating", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    thten1(i, j, k) = thten1(i, j, k) + (1.0_r-rovcp)*(swten(i, j, k)+lwten(i, j, k))/(pi0(k)+ppi(i, j, k));
  });
}

void Radiation::diagnose(Model& m) {
  if (m.mtime() < m_radtim - 0.1*m.time().dbldt()) return;
  if (m.dt() > m_dtrad) m_longest = std::max(m_longest, double(m.dt()));     // the step may have grown (adapt_dt = 1)
  m_dtrad = std::max(m_dtrad, Real(m_longest));
  call(m);
  do m_radtim += double(m_dtrad); while (!(m_radtim > m.mtime()));
}

void Radiation::load(const Model& m, const rrtmg::Columns& x) const {
  const auto& f2 = m.fields().f2;
  const auto& f3 = m.fields().f3;
  for (const char* n : {"effc", "effi", "effs"})
    if (!f3.count(n)) throw std::runtime_error("cm1k: radiation needs the effective radii of the microphysics");
  if (!f2.count("tsk")) throw std::runtime_error("cm1k: radiation needs a surface model");
  const auto effc = f3.at("effc").a, effi = f3.at("effi").a, effs = f3.at("effs").a;
  const auto tsk = f2.at("tsk");
  const auto& s = m.state();
  const auto& gr = m.grid();
  const auto tha = s.tha, ppi = s.ppi, prs = s.prs, rho = s.rho;
  const auto qa = s.qa;
  const auto th0 = gr.th0, pi0 = gr.pi0, rmh = gr.rmh, c1 = gr.c1, c2 = gr.c2;
  const Real dz = gr.dz, g = m.constants().g;
  const Real cgs1 = gr.cgs1, cgs2 = gr.cgs2, cgs3 = gr.cgs3, cgt1 = gr.cgt1, cgt2 = gr.cgt2, cgt3 = gr.cgt3;
  const auto cldfra = m_cldfra;
  const bool keep = cldfra.is_allocated();
  const int nk = x.nk, nqv = m.config().nqv, nqc = m.config().nqc, nqi = m.config().nqs1, nqs = nqi + 1;
  Kokkos::parallel_for("rad_load", Kokkos::RangePolicy<ExeSpace, Kokkos::IndexType<int>>(0, x.n), KOKKOS_LAMBDA(int c) {
    const int i = x.i(c), j = x.j(c);
    x.tsk(c) = tsk(i, j);
    x.emiss(c) = kEmiss;
    x.albd(c) = kAlbd;
    x.xland(c) = kXland;
    for (int k = 1; k <= nk; ++k) {
      const Real t = (th0(k)+tha(i, j, k))*(pi0(k)+ppi(i, j, k)), p = prs(i, j, k);
      const Real qv = qa(i, j, k, nqv), qc = qa(i, j, k, nqc), qi = qa(i, j, k, nqi), qs = qa(i, j, k, nqs);
      x.t3d(c, k) = t;
      x.p3d(c, k) = p;
      x.qv(c, k) = qv;
      x.qc(c, k) = qc;
      x.qi(c, k) = qi;
      x.qs(c, k) = qs;
      x.effc(c, k) = effc(i, j, k);
      x.effi(c, k) = effi(i, j, k);
      x.effs(c, k) = effs(i, j, k);
      x.cldfra(c, k) = cloud_fraction(t, p, qv, qc, qi, qs);
      if (keep) cldfra(i, j, k) = x.cldfra(c, k);
    }
    // interfaces: temperature interpolated, pressure from the weight of the
    // moist air, so that it always decreases with height
    x.t8w(c, 1) = tsk(i, j);
    for (int k = 2; k <= nk; ++k) x.t8w(c, k) = c1(k)*x.t3d(c, k - 1)+c2(k)*x.t3d(c, k);
    x.t8w(c, nk + 1) = cgt1*x.t3d(c, nk)+cgt2*x.t3d(c, nk - 1)+cgt3*x.t3d(c, nk - 2);
    x.p8w(c, 1) = cgs1*prs(i, j, 1)+cgs2*prs(i, j, 2)+cgs3*prs(i, j, 3);
    for (int k = 2; k <= nk + 1; ++k)
      x.p8w(c, k) = x.p8w(c, k - 1)-(1.0_r+qa(i, j, k - 1, nqv))*rho(i, j, k - 1)*g*(dz*rmh(k - 1));
  });
}

void Radiation::call(Model& m) {
  Kokkos::fence();
  Kokkos::Timer timer;
  const Sun sun = sun_at(m.config().radiation, m.config().testcase, m.mtime(), m_dtrad);
  const auto& k = m.constants();
  const auto& cf = m.config();
  const auto& b = m.grid().b;
  const auto qa = m.state().qa;
  const Real cp = k.cp, cv = k.cv, cvv = k.cvv, cpl = k.cpl, cpi = k.cpi;
  const int nqv = cf.nqv, nqc = cf.nqc, nqi = cf.nqs1;      // then qr; qs, qg
  // heating at constant pressure to the temperature tendency of eqtset = 2
  const auto rcvm = KOKKOS_LAMBDA(int i, int j, int k) {
    return cp/( cv+cvv*Kokkos::max(0.0_r, qa(i, j, k, nqv))
                  +cpl*Kokkos::max(0.0_r, (qa(i, j, k, nqc)+qa(i, j, k, nqc + 1)))
                  +cpi*Kokkos::max(0.0_r, (qa(i, j, k, nqi)+qa(i, j, k, nqi + 1)+qa(i, j, k, nqi + 2))) );
  };
  const bool means = m_mean[0].is_allocated();
  std::vector<SumsOf<3>> sums(std::size_t(b.nk));
  rrtmg::Rrtmg::Loader done;
  if (means) done = [&](const rrtmg::Columns& x) {
    const Results<SumsOf<3>> r{std::size_t(b.nk)};
    for (int kk = 1; kk <= b.nk; ++kk)
      Kokkos::parallel_reduce("rad_means", Kokkos::RangePolicy<ExeSpace, Kokkos::IndexType<int>>(0, x.n), KOKKOS_LAMBDA(int c, SumsOf<3>& t) {
        const double f = rcvm(x.i(c), x.j(c), kk);
        t.v[0] += f*x.swtenc(c, kk); t.v[1] += f*x.lwtenc(c, kk); t.v[2] += x.cldfra(c, kk);
      }, Kokkos::Sum<SumsOf<3>, MemSpace>(r.at(std::size_t(kk - 1))));
    const auto part = r.get();
    for (std::size_t n = 0; n < sums.size(); ++n) sums[n] += part[n];
  };
  rrtmg::Rrtmg::Seeds seeds;
  seeds.by_index = cf.radiation.index_seeds;
  seeds.i0 = m.decomp().myi1 - 1; seeds.j0 = m.decomp().myj1 - 1; seeds.nx = cf.nx; seeds.step = m.nstep();
  m_scheme->run(sun.solcon, [&](const rrtmg::Columns& x) {
    load(m, x);
    Kokkos::deep_copy(Kokkos::View<Real*, Device, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(x.coszen.p, x.n), sun.coszen);
  }, m_lw, m_sw, done, seeds);

  const auto lwten = m_lw.lwten, swten = m_sw.swten;
  Kokkos::parallel_for("rad_rcvm", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real f = rcvm(i, j, k);
    lwten(i, j, k) = lwten(i, j, k)*f;
    swten(i, j, k) = swten(i, j, k)*f;
  });
  if (means) {
    sum_over_ranks(m.decomp(), sums);
    for (int n = 0; n < 3; ++n) {
      auto h = m_mean[n].to_host();
      for (int kk = 1; kk <= b.nk; ++kk) h(kk) = Real(sums[std::size_t(kk - 1)].v[n]/(double(cf.nx)*cf.ny));
      m_mean[n].deep_copy_from(h);
    }
  }
  Kokkos::fence();
  m_seconds += timer.seconds();
  ++m_calls;
}

} // namespace cm1k
