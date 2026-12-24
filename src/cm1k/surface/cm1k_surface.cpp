#include "surface/cm1k_surface.hpp"

#include "driver/cm1k_model.hpp"
#include "dynamics/cm1k_flux.hpp"
#include "share/cm1k_saturation.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cm1k {

namespace {
// Gustiness for grids coarser than 5 km (sfcdiags, SFCLAYREV): 0 here in practice
Real coarse_grid_gustiness(Real dx, Real dy) {
  const Real x = std::sqrt(dx*dx+dy*dy)/5000.0_r-1.0_r;
  return x > 0.0_r ? 0.32_r*pow_pos(x, 0.33_r) : 0.0_r;
}
} // namespace

void sfclayrev::Tables::build() {
  auto make = [](const char* name, Real sign, auto f) {
    FArray1 a(name, {0}, {1000});
    auto h = a.to_host();
    for (int n = 0; n <= 1000; ++n) h(n) = f(sign*(Real(n)*0.01_r));
    a.deep_copy_from(h);
    return a;
  };
  psim_stab   = make("psim_stab",   1.0_r,  [](Real x) { return psim_stable_full(x); });
  psih_stab   = make("psih_stab",   1.0_r,  [](Real x) { return psih_stable_full(x); });
  psim_unstab = make("psim_unstab", -1.0_r, [](Real x) { return psim_unstable_full(x); });
  psih_unstab = make("psih_unstab", -1.0_r, [](Real x) { return psih_unstable_full(x); });
}

void SurfaceFields::allocate(const Bounds& b) {
  auto a = [&](const char* n) { return FArray2(n, {b.ib, b.jb}, {b.ie, b.je}); };
  tsk = a("tsk"); znt = a("znt"); ust = a("ust"); mol = a("mol"); u1 = a("u1"); v1 = a("v1"); s1 = a("s1");
  thflux = a("thflux"); qvflux = a("qvflux"); psfc = a("psfc"); hpbl = a("hpbl"); cd = a("cd"); ch = a("ch");
  cq = a("cq"); cda = a("cda"); u10 = a("u10"); v10 = a("v10"); s10 = a("s10"); th2 = a("th2"); t2 = a("t2");
  q2 = a("q2"); qsfc = a("qsfc"); hfx = a("hfx"); qfx = a("qfx"); wspd = a("wspd"); br = a("br"); zol = a("zol");
  gz1oz0 = a("gz1oz0"); psim = a("psim"); psih = a("psih");
}

void Surface::initialize(Model& m) {
  const auto& o = m.config().surface;
  if (!m_f.tsk.is_allocated()) {
    m_f.allocate(m.grid().b);
    m_f.for_each([&](const char* n, const FArray2& a) { m.fields().add(n, a); });
    std::vector<HaloField> h;
    for (const auto& a : {m_f.ust, m_f.u1, m_f.v1, m_f.s1, m_f.znt}) h.push_back(HaloField{as_level(a), Stagger::C, 1, kAll, 1, 1});
    m_halo = HaloExchange("surface", m.decomp(), std::move(h));
    if (m.config().testcase == 16 || (o.sfcmodel == 5 && !m.config().sst_tv)) {
      m_tsk_rad = FArray2("tsk_rad", {m.grid().b.ib, m.grid().b.jb}, {m.grid().b.ie, m.grid().b.je});
      m.fields().add("tsk_rad", m_tsk_rad);
    }
    if (o.sfcmodel == 3) m_tables.build();
    if (o.sfcmodel == 3 && m.config().imove == 1) m_mover = SurfaceMover(m, {0.0001_r, 1.0_r, 200.0_r});
  }
  m_start = m.mtime();
  if (const auto& s = m.config().sst_tv) require_times(s->t, m_start, m.config().end_time(m_start), "sst_tv.dat");
  if (const auto& s = m.config().shflx_tv) require_times(s->t, m_start, m.config().end_time(m_start), "sfcflux_tv.dat");
  if (m.restoring()) return;   // the model fills the fields (restart_fields)
  if (m.nstep() == 0) {
    // cm1.F and init_surface.F; LANDUSE.TBL gives 0.01 cm for water, 50 cm for evergreen broadleaf forest
    m_f.for_each([](const char*, const FArray2& a) { a.fill(0.0_r); });
    m_f.tsk.fill(o.tsk0);
    m_f.znt.fill(o.set_znt == 1 ? std::fmax(1.0e-12_r, o.cnst_znt) : (o.lu0 == 13 ? 50.0_r : 0.01_r)/100.0_r);
    m_f.ust.fill(1.0e-6_r);
    m_f.hpbl.fill(100.0_r);
    diagnose(m);
  } else {
    // The scheme depends on its own previous values. The Fortran's state dumps
    // are taken before the step's call of sfc_and_turb, so diagnose() must still
    // run.
    const DumpReader* r = m.restart_dump();
    if (!r) throw std::runtime_error("cm1k: the surface layer cannot start at step > 0 without a dump");
    std::string missing;
    m_f.for_each([&](const char* n, const FArray2& a) {
      if (r->has(n)) { m.read_field(*r, n, as_level(a), Stagger::C); return; }
      a.fill(std::string(n) == "hpbl" ? 100.0_r : 0.0_r);
      for (const char* need : {"tsk", "znt", "ust"})
        if (std::string(n) == need) missing += " " + std::string(n);
      if (o.sfcmodel == 3 && std::string(n) == "mol") missing += " mol";
    });
    if (!missing.empty()) throw std::runtime_error("cm1k: the dump lacks surface fields needed to restart:" + missing);
    diagnose(m);
  }
}

void Surface::restart_fields(RestartFields& r) {
  m_f.for_each([&](const std::string& n, const FArray2&) {
    const bool halo = n == "ust" || n == "znt" || n == "u1" || n == "v1" || n == "s1";
    r.carry(n, halo ? unsigned(kAll) : 0u);
  });
  if (m_tsk_rad.is_allocated()) r.derived("tsk_rad");     // diagnose() sets it before the radiation reads it
}

void Surface::adjust(Model& m) {
  if (m_mover.active()) translate(m);
}

// The Fortran also moves hfx, qfx and qsfc, which the scheme overwrites before it
// reads them, and tmn and tslb, which only land uses. It does not move mol.
void Surface::translate(Model& m) { m_mover.move(m, {m_f.znt, m_f.ust, m_f.tsk}); }

void Surface::diagnose(Model& m) {
  lowest_level(m);
  boundary_layer_height(m);
  if (m.config().testcase == 16) prescribed_sst(m);
  if (const auto& s = m.config().sst_tv) m_f.tsk.fill(sst_at(*s, m.mtime(), m.config().end_time(m_start), m.time().dbldt()));
  if (m.config().surface.sfcmodel == 1) bulk(m);
  else if (m.config().surface.sfcmodel == 5) most(m);
  else mm5_revised(m);
  m_halo.exchange();
}

namespace {
Real series_at(const SeriesFile& s, double mtime, double end, double dt, const char* file) {
  // the last step may end up to one dt after the end of the run, and the file only needs to reach that. Not the steps after it (--steps)
  if (mtime > s.t.back() && mtime >= end && mtime-dt < end) return Real(s.x.back());
  return Real(s.at(mtime, file));
}
} // namespace

Real sst_at(const SeriesFile& s, double mtime, double end, double dt) { return series_at(s, mtime, end, dt, "sst_tv.dat"); }

HeatFluxes lba_fluxes(const Config::Surface& o, Real time) {
  if (o.lba_const) return {o.lba_shflx, o.lba_lhflx};
  const Real hours = time/3600.0_r;
  Real f = 0.0_r;
  if (!(hours >= 10.5_r)) f = std::max(0.0_r, std::cos( (phys::pi/2.0_r)*(5.25_r-hours)/5.25_r ));
  return {270.0_r*std::pow(f, 1.5_r), 554.0_r*std::pow(f, 1.3_r)};
}

HeatFluxes Surface::prescribed_fluxes(const Model& m) const {
  const auto& c = m.config();
  if (!c.shflx_tv) return lba_fluxes(c.surface, Real(m.mtime()));
  auto at = [&](const SeriesFile& s) { return series_at(s, m.mtime(), c.end_time(m_start), m.time().dbldt(), "sfcflux_tv.dat"); };
  return {at(*c.shflx_tv), at(*c.lhflx_tv)};
}

Real ss11_sst(Real time) {
  constexpr int n = 14;
  constexpr Real every = 6.0_r*3600.0_r;
  constexpr Real sst[n] = {293.75_r, 294.16_r, 294.55_r, 295.08_r, 295.57_r, 296.10_r, 296.55_r,
                           297.02_r, 297.54_r, 298.06_r, 298.44_r, 298.80_r, 299.17_r, 299.53_r};
  const Real t = std::min(time, Real(n - 1)*every);
  int k = 1;
  while (t > Real(k)*every && k < n - 1) ++k;
  const Real t1 = Real(k - 1)*every, t2 = Real(k)*every;
  return sst[k - 1]+(sst[k]-sst[k - 1])*(t-t1)/(t2-t1);
}

void Surface::prescribed_sst(Model& m) {
  m_tsk_rad.deep_copy_from(m_f.tsk);
  m_f.tsk.fill(ss11_sst(Real(m.mtime())));
}

void Surface::lowest_level(Model& m) {
  const auto& b = m.grid().b;
  const auto ua = m.state().ua, va = m.state().va, prs = m.state().prs;
  const auto u1 = m_f.u1, v1 = m_f.v1, s1 = m_f.s1, psfc = m_f.psfc;
  const Real umove = m.config().umove, vmove = m.config().vmove;      // 0 unless imove = 1
  const Real cgs1 = m.grid().cgs1, cgs2 = m.grid().cgs2, cgs3 = m.grid().cgs3;
  Kokkos::parallel_for("sfc_lowest", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) {
    psfc(i, j) = cgs1*prs(i, j, 1)+cgs2*prs(i, j, 2)+cgs3*prs(i, j, 3);
    const Real u = 0.5_r*( (ua(i, j, 1)+umove)+(ua(i + 1, j, 1)+umove) );
    const Real v = 0.5_r*( (va(i, j, 1)+vmove)+(va(i, j + 1, 1)+vmove) );
    u1(i, j) = u;
    v1(i, j) = v;
    s1(i, j) = Kokkos::sqrt(u*u+v*v);
  });
}

// Height of the largest vertical gradient of density potential temperature
// (the LES cases only, as in turb.F; hpbl keeps its initial value otherwise).
void Surface::boundary_layer_height(Model& m) {
  const auto& c = m.config();
  if (!((c.testcase >= 1 && c.testcase <= 7) || c.testcase >= 16)) return;
  const auto& b = m.grid().b;
  const int nk = b.nk, nqv = c.nqv, nql1 = c.nql1, nql2 = c.nql2, nqs1 = c.nqs1, nqs2 = c.nqs2;
  const auto tha = m.state().tha;
  const auto qa = m.state().qa;
  const auto th0 = m.grid().th0, zf = m.grid().zf, mf = m.grid().mf;
  const auto hpbl = m_f.hpbl;
  const Real rdz = m.grid().rdz, repsm1 = m.constants().repsm1;
  Kokkos::parallel_for("hpbl", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) {
    auto thr = [&](int k) {
      Real q = 0.0_r;
      if (nql1 > 0) for (int n = nql1; n <= nql2; ++n) q = q+qa(i, j, k, n);
      if (nqs1 > 0) for (int n = nqs1; n <= nqs2; ++n) q = q+qa(i, j, k, n);
      return (th0(k)+tha(i, j, k))*(1.0_r+repsm1*qa(i, j, k, nqv)-q);
    };
    Real most = -1.0e30_r, above = thr(nk);
    for (int k = nk; k >= 2; --k) {
      const Real below = thr(k - 1);
      const Real dtdz = ( above-below )*rdz*mf(k);
      if (dtdz >= most) { most = dtdz; hpbl(i, j) = zf(k); }
      above = below;
    }
  });
}

void Surface::bulk(Model& m) {
  const auto& b = m.grid().b;
  const auto o = m.config().surface;
  const Constants c = m.constants();
  const int nqv = m.config().nqv, testcase = m.config().testcase;
  const bool fix_calm = m.config().fix_calm_znt;
  const Real karman = phys::karman, rp00 = phys::rp00;
  const Real rtime = Real(m.mtime());
  const Real vsgd = coarse_grid_gustiness(m.grid().dx, m.grid().dy);
  const Real ep1 = c.rv/c.rd-1.0_r;
  const auto th0 = m.grid().th0, zh = m.grid().zh;
  const auto tha = m.state().tha, rf = m.state().rf;
  const auto qa = m.state().qa;
  const SurfaceFields f = m_f;
  const bool in_time = bool(m.config().shflx_tv);      // do_sfcflux_tv: W/m2 to kinematic fluxes, as cm1most does
  const HeatFluxes flux = in_time ? prescribed_fluxes(m) : HeatFluxes{0.0_r, 0.0_r};

  int failed = 0;
  Kokkos::parallel_reduce("sfc_bulk", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j, int& bad) {
    const Real u1 = f.u1(i, j), v1 = f.v1(i, j), s1 = f.s1(i, j), za = zh(1);
    Real znt = f.znt(i, j), ust, cd, s10, var;

    // getcecd: drag coefficient, roughness length, friction velocity
    if (o.set_znt == 1) {
      const Real rznt = 1.0_r/znt;
      const Real x = karman/libm::log(10.0_r*rznt);
      cd = x*x;
      var = libm::log(10.0_r*rznt)/libm::log(za*rznt);
      s10 = s1*var;
      ust = Kokkos::fmax( s1*karman/libm::log(za*rznt), 1.0e-6_r );
    } else if (o.set_ust == 1) {
      ust = o.cnst_ust;
      const Real e1 = libm::exp(Kokkos::fmax(1.0e-10_r, s1)*karman/Kokkos::fmax(1.0e-10_r, ust))-1.0_r;
      znt = za/(fix_calm ? Kokkos::fmax(1.0_r, e1) : e1);   // cm1-ucla 1915afa: at most za; without wind CM1's znt was infinite
      const Real rznt = 1.0_r/znt;
      const Real x = karman/libm::log((10.0_r+znt)*rznt);
      cd = x*x;
      var = libm::log((10.0_r+znt)*rznt)/libm::log((za+znt)*rznt);
      s10 = s1*var;
    } else if (o.cecd == 1) {
      cd = Kokkos::fmax(1.0e-10_r, o.cnstcd);
      znt = 10.0_r/(libm::exp(karman/Kokkos::sqrt(cd))-1.0_r);
      const Real rznt = 1.0_r/znt;
      var = libm::log((10.0_r+znt)*rznt)/libm::log((za+znt)*rznt);
      s10 = s1*var;
      ust = Kokkos::fmax( s1*karman/libm::log((za+znt)*rznt), 1.0e-6_r );
    } else {
      // Cd depends on the 10-m wind: iterate from the last roughness length
      constexpr Real dcd1 = 1.0e-3_r, dcd2 = 2.4e-3_r, dwsp1 = 5.0_r, dwsp2 = 25.0_r;
      constexpr Real dfac = (dcd2-dcd1)/(dwsp2-dwsp1);
      Real rznt = 1.0_r/znt;
      var = libm::log((10.0_r+znt)*rznt)/libm::log((za+znt)*rznt);
      s10 = s1*var;
      cd = f.cd(i, j);
      Real wlast = -1000.0_r;
      int n = 0;
      while (Kokkos::fabs(s10-wlast) > 0.001_r) {
        n = n+1;
        wlast = s10;
        if (o.cecd == 2) {                      // Deacon (Rotunno and Emanuel 1987)
          cd = 1.1e-3_r+(4.0e-5_r*s10);
        } else {                                // Fairall et al. 2003, Donelan et al. 2004
          cd = dcd1+(s10-dwsp1)*dfac;
          cd = Kokkos::fmin(cd, dcd2);
          cd = Kokkos::fmax(cd, dcd1);
        }
        znt = Kokkos::fmax( 1.0e-20_r, 10.0_r/(libm::exp(karman/Kokkos::sqrt(cd))-1.0_r) );
        rznt = 1.0_r/znt;
        var = libm::log((10.0_r+znt)*rznt)/libm::log((za+znt)*rznt);
        s10 = s1*var;
        if (n > 20) { ++bad; break; }
      }
      ust = Kokkos::fmax( s1*karman/libm::log((za+znt)*rznt), 1.0e-6_r );
    }
    f.znt(i, j) = znt;
    f.ust(i, j) = ust;
    f.cd(i, j) = cd;
    f.u10(i, j) = u1*var;
    f.v10(i, j) = v1*var;
    f.s10(i, j) = s10;

    const Real psfc = f.psfc(i, j), tsk = f.tsk(i, j);
    const Real pisfc = pow_pos(psfc*rp00, c.rovcp);
    const Real thgb = tsk/pisfc;
    const Real qvsat = rslf(psfc, tsk, c.eps);
    const Real qv = qa(i, j, 1, nqv);

    // exchange coefficients and sfcflux
    Real thflux = f.thflux(i, j), qvflux = f.qvflux(i, j);
    if (o.isfcflx == 1) {
      const Real ce = o.cecd == 1 ? o.cnstce : o.cecd == 2 ? 1.1e-3_r+(4.0e-5_r*s10) : 1.20e-3_r;
      f.ch(i, j) = ce;
      f.cq(i, j) = ce;
      if (in_time) {
        const Real rhosfc = psfc/( (th0(1)+tha(i, j, 1))*pisfc*(c.rd+Kokkos::fmax(0.0_r, qv)*c.rv) );
        thflux = flux.sensible/(c.cp*rhosfc);
        qvflux = flux.latent/(c.xlv*rhosfc);
      } else if (o.set_flx == 1) {
        thflux = o.cnst_shflx;
        qvflux = o.cnst_lhflx;
      } else {
        thflux = ce*s10*(thgb-th0(1)-tha(i, j, 1));
        qvflux = ce*s10*(qvsat-qv);
      }
      if (testcase == 6 && rtime > 3000.0_r) thflux = 0.0_r;
      if (testcase == 7) {                      // RICO, van Zanten et al. 2011
        thflux = 0.001094_r*s1*(thgb-th0(1)-tha(i, j, 1));
        qvflux = 0.001133_r*s1*(qvsat-qv);
      }
      f.thflux(i, j) = thflux;
      f.qvflux(i, j) = qvflux;
    }

    // sfcdiags
    const Real thx = th0(1)+tha(i, j, 1);
    const Real thvx = thx*(1.0_r+ep1*qv);
    const Real tskv = thgb*(1.0_r+ep1*qvsat);
    const Real govrth = c.g/thx;
    const Real rznt = 1.0_r/znt;
    const Real lnza = libm::log((za+znt)*rznt);
    const Real dthvdz = thvx-tskv;
    const Real fluxc = Kokkos::fmax(thflux+ep1*tskv*qvflux, 0.0_r);
    const Real vconv = libm::pow(c.g/tsk*f.hpbl(i, j)*fluxc, 0.33_r);
    Real wspd = Kokkos::sqrt( s1*s1+vconv*vconv+vsgd*vsgd );
    wspd = Kokkos::fmax(0.1_r, wspd);
    f.qsfc(i, j) = qvsat;
    f.gz1oz0(i, j) = lnza;
    f.wspd(i, j) = wspd;
    f.br(i, j) = govrth*za*dthvdz/(wspd*wspd);
    f.hfx(i, j) = thflux*c.cp*rf(i, j, 1);
    f.qfx(i, j) = qvflux*rf(i, j, 1);
    f.cda(i, j) = cd;
    const Real val = libm::log((2.0_r+znt)*rznt)/lnza;
    f.th2(i, j) = thgb+(thx-thgb)*val;
    f.q2(i, j) = qvsat+(qv-qvsat)*val;
    f.t2(i, j) = f.th2(i, j)*pisfc;
  }, failed);
  if (failed > 0) throw std::runtime_error("cm1k: the drag coefficient did not converge (getcecd)");
}

namespace {
// stabil_funcs (sfcphys.F), Hogstrom (1988): integrated stability functions of momentum and heat at zeta = z/L
struct Psi { Real m, h; };
KOKKOS_INLINE_FUNCTION Psi stability(Real zeta) {
  if (zeta < -1.0e-6_r) {
    const Real x = Kokkos::sqrt(Kokkos::sqrt(1.0_r-19.3_r*zeta)), y = Kokkos::sqrt(1.0_r-12.0_r*zeta);
    return {2.0_r*libm::log(0.5_r*(1.0_r+x)) + libm::log(0.5_r*(1.0_r+x*x)) - 2.0_r*libm::atan(x) + 1.570796327_r, 2.0_r*libm::log(0.5_r*(1.0_r+y))};
  }
  if (zeta > 1.0e-6_r) return {-4.8_r*zeta, -7.8_r*zeta};
  return {0.0_r, 0.0_r};
}
} // namespace

// Similarity theory with prescribed fluxes. testcase = 20 has cm1most's own iteration, with ust = cnst_ust.
// do_sfcflux_tv is not in CM1: the largest ust that satisfies ust = k wspd/(ln(z/z0)-psi_m(z/L)), by bisection. cm1most's
// iteration for such fluxes (testcase = 14) does not converge in light wind over rough land.
void Surface::most(Model& m) {
  const auto& b = m.grid().b;
  const Constants c = m.constants();
  const int nqv = m.config().nqv;
  const bool lba = m.config().testcase == 20;
  const HeatFluxes flux = prescribed_fluxes(m);
  const Real cnst_ust = m.config().surface.cnst_ust, karman = phys::karman, rkarman = 1.0_r/phys::karman, rp00 = phys::rp00;
  const Real ep1 = c.rv/c.rd-1.0_r;
  const auto th0 = m.grid().th0, thv0 = m.grid().thv0, zh = m.grid().zh;
  const auto tha = m.state().tha, rf = m.state().rf;
  const auto qa = m.state().qa;
  const SurfaceFields f = m_f;
  const bool save_tsk = m_tsk_rad.is_allocated(), diagnose_tsk = !m.config().sst_tv;
  if (save_tsk) m_tsk_rad.deep_copy_from(m_f.tsk);
  Kokkos::parallel_for("cm1most", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) {
    constexpr Real ustmin = 1.0e-6_r;
    const Real u1 = f.u1(i, j), v1 = f.v1(i, j), s1 = f.s1(i, j), za = zh(1), znt = f.znt(i, j);
    const Real t1 = th0(1)+tha(i, j, 1), q1 = qa(i, j, 1, nqv), psfc = f.psfc(i, j);
    const Real kgt = karman*c.g/thv0(1), gt = c.g/thv0(1);
    const Real pisfc = pow_pos(psfc*rp00, c.rovcp);
    const Real rhosfc = psfc/( t1*pisfc*(c.rd+Kokkos::fmax(0.0_r, q1)*c.rv) );
    Real rznt = 1.0_r/Kokkos::fmax(1.0e-20_r, znt);
    const Real lnz = libm::log(za*rznt);
    const Real thflux = flux.sensible/(c.cp*rhosfc), qvflux = flux.latent/(c.xlv*rhosfc);
    const Real buoy = thflux+c.repsm1*thv0(1)*qvflux;
    Real ust, rmol, zeta, wspd;
    Psi psi;
    if (lba) {
      ust = Kokkos::fmax( s1*karman/lnz, ustmin );
      Real last = -1000.0_r, th = 0.0_r, qv = 0.0_r, wth = 0.0_r;
      int n = 0;
      do {
        ++n;
        last = ust;
        rmol = -kgt*(th+c.repsm1*thv0(1)*qv)/(ust*ust*ust);
        zeta = za*rmol;
        psi = stability(Kokkos::fabs(th) < 1.0e-4_r && Kokkos::fabs(qv) < 1.0e-9_r ? 0.0_r : zeta);
        const Real x = Kokkos::fabs(gt*wth*2.0_r*za);
        const Real vconv = Kokkos::fmax( 1.0e-4_r, 0.07_r*( x > 0.0_r ? libm::pow(x, 0.33333333_r) : 0.0_r ) );
        wspd = Kokkos::fmax( s1, vconv );
        psi.m = Kokkos::fmin( psi.m, 0.99_r*lnz );
        psi.h = Kokkos::fmin( psi.h, 0.99_r*lnz );
        th = thflux;
        qv = qvflux;
        wth = -cnst_ust*(-th/cnst_ust);
        ust = cnst_ust;
      } while (Kokkos::fabs(ust-last) > 0.001_r || n < 6);
    } else {
      const Real x = Kokkos::fabs(gt*buoy*2.0_r*za);
      wspd = Kokkos::fmax( s1, Kokkos::fmax( 1.0e-4_r, 0.07_r*( x > 0.0_r ? libm::pow(x, 0.33333333_r) : 0.0_r ) ) );
      auto wanted = [&](Real u) {
        const Real p = stability(-za*kgt*buoy/(u*u*u)).m;
        return wspd*karman/(lnz-Kokkos::fmin( p, 0.99_r*lnz ));
      };
      const Real neutral = wspd*karman/lnz;
      Real lo = ustmin, hi = buoy > 0.0_r ? wspd : neutral;      // stable air: at most the neutral value
      if (buoy < 0.0_r) {
        // the larger of two solutions, above the minimum of u (lnz + a/u3) at u = (2 a/lnz)^(1/3); if there is none, that minimum
        lo = Kokkos::fmin( neutral, libm::pow(-9.6_r*za*kgt*buoy/lnz, 0.33333333_r) );
      }
      for (int n = 0; n < 40; ++n) {
        const Real mid = 0.5_r*(lo+hi);
        if (wanted(mid) >= mid) lo = mid; else hi = mid;
      }
      ust = Kokkos::fmax( 0.5_r*(lo+hi), ustmin );
      rmol = -kgt*buoy/(ust*ust*ust);
      zeta = za*rmol;
      psi = stability(zeta);
      psi.m = Kokkos::fmin( psi.m, 0.99_r*lnz );
      psi.h = Kokkos::fmin( psi.h, 0.99_r*lnz );
    }
    const Real tst = -thflux/ust, qst = -qvflux/ust;
    f.ust(i, j) = ust;
    f.thflux(i, j) = thflux;
    f.qvflux(i, j) = qvflux;
    f.wspd(i, j) = wspd;
    f.zol(i, j) = zeta;
    f.psim(i, j) = psi.m;
    f.psih(i, j) = psi.h;
    f.mol(i, j) = Kokkos::fabs(rmol) <= smeps ? (rmol < 0.0_r ? -1.0e10_r : 1.0e10_r) : 1.0_r/rmol;    // here the Obukhov length (m)
    // at 10 m
    const Psi p10 = stability(10.0_r*rmol);
    rznt = 1.0_r/znt;
    const Real ln10 = libm::log(10.0_r*rznt);
    const Real var = (ln10-p10.m)/(lnz-psi.m);
    f.u10(i, j) = u1*var;
    f.v10(i, j) = v1*var;
    f.s10(i, j) = s1*var;
    const Real varm = ln10-p10.m, varh = ln10-p10.h;
    const Real cd = karman/varm;
    f.cd(i, j) = cd*cd;
    f.ch(i, j) = karman*karman/(varm*varh);
    f.cq(i, j) = karman*karman/(varm*varh);
    // surface temperature and vapour that fit the fluxes; with do_sst_tv the temperature is given
    if (diagnose_tsk) f.tsk(i, j) = ( t1-tst*rkarman*(lnz-psi.h) )*pisfc;
    const Real qsfc = q1-qst*rkarman*(lnz-psi.h);
    f.qsfc(i, j) = qsfc;
    // turb.F
    const Real cpmm = c.cp*(1.0_r+0.8_r*q1);
    f.hfx(i, j) = thflux*cpmm*rf(i, j, 1);
    f.qfx(i, j) = qvflux*rf(i, j, 1);
    const Real thgb = f.tsk(i, j)/pisfc;
    const Real tskv = thgb*(1.0_r+ep1*qsfc);
    const Real thvx = t1*(1.0_r+ep1*q1);
    f.br(i, j) = c.g/t1*za*(thvx-tskv)/(wspd*wspd);
    f.gz1oz0(i, j) = libm::log(za*rznt);
  });
}

void Surface::mm5_revised(Model& m) {
  const auto& b = m.grid().b;
  const Constants c = m.constants();
  const int nqv = m.config().nqv;
  sfclayrev::Params p{};
  p.cp = c.cp; p.g = c.g; p.rovcp = c.rovcp; p.ep1 = c.rv/c.rd-1.0_r; p.ep2 = c.rd/c.rv;
  p.karman = phys::karman; p.p1000mb = 100000.0_r;
  p.vsgd = coarse_grid_gustiness(m.grid().dx, m.grid().dy);
  p.set_znt = m.config().surface.set_znt == 1;
  const Real dz = m.grid().dz;
  const auto th0 = m.grid().th0, pi0 = m.grid().pi0, rmh = m.grid().rmh;
  const auto tha = m.state().tha, ppi = m.state().ppi, prs = m.state().prs, rf = m.state().rf;
  const auto qa = m.state().qa;
  const SurfaceFields f = m_f;
  const sfclayrev::Tables tables = m_tables;
  Kokkos::parallel_for("sfclayrev", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) {
    sfclayrev::Input a;
    a.u = f.u1(i, j); a.v = f.v1(i, j);
    a.t = (th0(1)+tha(i, j, 1))*(pi0(1)+ppi(i, j, 1));
    a.qv = qa(i, j, 1, nqv);
    a.p = prs(i, j, 1);
    a.dz8w = dz*rmh(1);
    a.psfc = f.psfc(i, j); a.tsk = f.tsk(i, j); a.rho = rf(i, j, 1);
    const auto o = sfclayrev::column(tables, p, a, f.znt(i, j), f.ust(i, j), f.mol(i, j));
    f.cd(i, j) = o.cd; f.cda(i, j) = o.cda;
    f.ch(i, j) = o.ck; f.cq(i, j) = o.ck;
    f.u10(i, j) = o.u10; f.v10(i, j) = o.v10;
    f.s10(i, j) = Kokkos::sqrt(o.u10*o.u10+o.v10*o.v10);
    f.th2(i, j) = o.th2; f.t2(i, j) = o.t2; f.q2(i, j) = o.q2; f.qsfc(i, j) = o.qsfc;
    f.hfx(i, j) = o.hfx; f.qfx(i, j) = o.qfx;
    f.thflux(i, j) = o.hfx/(o.cpm*rf(i, j, 1));
    f.qvflux(i, j) = o.qfx/rf(i, j, 1);
    f.wspd(i, j) = o.wspd; f.br(i, j) = o.br; f.zol(i, j) = o.zol; f.gz1oz0(i, j) = o.gz1oz0;
    f.psim(i, j) = o.psim; f.psih(i, j) = o.psih;
  });
}

} // namespace cm1k
