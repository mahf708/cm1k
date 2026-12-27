// The variables of cm1out_diag.nc (domaindiag.F): horizontal means, cloud
// statistics, moments and vertical fluxes. Names and definitions are CM1's.
// Sums are in double whatever the precision of the model.

#include "io/cm1k_output.hpp"
#include "io/cm1k_output_impl.hpp"
#include "dynamics/cm1k_numdiss.hpp"
#include "driver/cm1k_budget.hpp"
#include "driver/cm1k_time_varying.hpp"
#include "dynamics/cm1k_flux.hpp"
#include "io/cm1k_cape.hpp"
#include "radiation/cm1k_radiation.hpp"
#include "share/cm1k_libm.hpp"
#include "share/cm1k_saturation.hpp"
#include "radiation/cm1k_simplerad.hpp"

namespace cm1k {

namespace {

// Vertical interpolation of a(i,j,:) to w level k (2..nk) as the advection
// scheme does it, and its centred counterpart (interp_routines.F): 6th order
// for the upwind schemes, else the scheme itself, which has no diffusion (the
// Fortran takes linear interpolation at 4th order). lin is the linear one.
struct Interpolated { Real scheme, centred; };
KOKKOS_INLINE_FUNCTION Interpolated interpolated(flux::Scheme s, Real w, const FArray3& a, int i, int j, int k, int nk, Real lin, double weps, bool skip_zero) {
  using flux::Scheme;
  const flux::Pencil p(a.at(i, j, k), a.stride_k(), k, 1, nk);
  const flux::Before l{p};
  if (s == Scheme::Centred4) {
    const Real c = flux::vface_centred<Scheme::Centred4>(1.0_r, l, k - 1, 1, nk, lin);
    return {c, c};
  }
  const Real c = flux::vface_centred<Scheme::Centred6>(1.0_r, l, k - 1, 1, nk, lin);
  if (s == Scheme::Centred6) return {c, c};
  const Real one = w >= 0.0_r ? 1.0_r : -1.0_r;
  return {one*(s == Scheme::Weno5 ? flux::vface_weno5(one, l, k - 1, 1, nk, one*lin, weps, skip_zero) : flux::vface_flx5(one, l, k - 1, 1, nk, one*lin)), c};
}

// x = f at all points of levels k1..k2
template <typename F> void fill_levels(const Decomp& d, const FArray3& x, int k1, int k2, const F& f) {
  Kokkos::parallel_for("output_scalar", box3(1, d.ni, 1, d.nj, k1, k2), KOKKOS_LAMBDA(int i, int j, int k) { x(i, j, k) = f(i, j, k); });
}

// Cloud water of a parcel that rises from `low` to `high` without mixing and
// keeps its water: it conserves thl and qt (domaindiag.F, qc_ad). The parcel is
// the mean air of the levels in that range, or of level 1 if there are none.
struct Parcel { std::vector<double> qc; double lcl; };
Parcel adiabatic_parcel(double low, double high, const FArray<1, HostSpace>& zh, const std::vector<double>& thavg, const std::vector<double>& qvavg,
                        const std::vector<double>& pavg, const Constants& K) {
  const size_t nk = thavg.size();
  Real thl = 0, qt = 0;
  int n = 0;
  for (size_t k = 0; k < nk; ++k) {
    const Real z = zh(int(k) + 1);
    if (z >= Real(low) && z <= Real(high)) { thl = thl+Real(thavg[k]); qt = qt+Real(qvavg[k]); ++n; }
  }
  if (n == 0) { thl = Real(thavg[0]); qt = Real(qvavg[0]); n = 1; }
  thl = thl/Real(n); qt = qt/Real(n);
  Parcel r{{}, -1.0};
  for (size_t k = 0; k < nk; ++k) {
    const Real p = Real(pavg[k]), pi = libm::pow(p*phys::rp00, K.rovcp);
    auto water = [&](Real t) { return Kokkos::fmax(0.0_r, qt-rslf(p, t, K.eps)); };
    auto too_warm = [&](Real t) { return (t/pi)*(1.0_r-K.xlv*water(t)/(K.cp*t)) > thl; };
    Real lo = thl*pi-1.0_r, hi = thl*pi+20.0_r;
    // CM1 stops at +20 K, which is too little if more than about 8 g/kg condense
    while (!too_warm(hi) && hi < thl*pi+200.0_r) hi = hi+20.0_r;
    for (int it = 0; it < 40; ++it) {
      const Real t = 0.5_r*(lo+hi);
      (too_warm(t) ? hi : lo) = t;
    }
    r.qc.push_back(water(0.5_r*(lo+hi)));
    if (r.qc.back() > 0 && r.lcl < 0) r.lcl = zh(int(k) + 1);
  }
  return r;
}

} // namespace

SeriesList domain_diagnostics(Model& m, const Namelist& nl) {
  SeriesList out;
  const Config& c = m.config();
  const Decomp& d = m.decomp();
  const Grid& g = m.grid();
  const Forcing& fc = m.forcing();
  const State& st = m.state();
  const Constants K = m.constants();
  const auto& f2 = m.fields().f2;
  const auto& f3 = m.fields().f3;
  const int nk = c.nz;
  const double points = double(c.nx) * double(c.ny);
  auto scheme = [](int order, int advweno) {
    return order == 4 ? flux::Scheme::Centred4 : order == 6 ? flux::Scheme::Centred6 : advweno >= 1 ? flux::Scheme::Weno5 : flux::Scheme::Upwind5;
  };
  const flux::Scheme scheme_s = scheme(c.advords, c.advwenos), scheme_v = scheme(c.advordv, c.advwenov);

  auto scalar = [&](const std::string& n, const std::string& l, const std::string& u, double v, const std::string& former = "") {
    out.push_back({n, l, u, Series::Scalar, {v}, former});
  };
  auto column = [&](const std::string& n, const std::string& l, const std::string& u, Series::Kind kind, std::vector<double> v, const std::string& former = "") {
    v.resize(size_t(kind == Series::AtS ? nk : nk + 1), missing_value);
    out.push_back({n, l, u, kind, std::move(v), former});
  };
  const auto S = Series::AtS, W = Series::AtW;
  auto unpack = [&](const auto& s, int n) {
    std::vector<double> v;
    for (const auto& x : s) v.push_back(x.v[n] / points);
    return v;
  };
  auto mean3 = [&](const FArray3& a, int k1, int k2) {
    return unpack(level_sums<1>(d, k1, k2, KOKKOS_LAMBDA(int i, int j, int k, double* t) { t[0] += a(i, j, k); }), 0);
  };
  // values at levels 2..nk with 0 (or the missing value) at the ends
  auto at_w = [&](const std::vector<double>& v, double end) {
    std::vector<double> r(size_t(nk + 1), end);
    for (int k = 2; k <= nk; ++k) r[size_t(k - 1)] = v[size_t(k - 2)];
    return r;
  };
  auto between = [&](const std::vector<double>& v) {   // mean of the levels below and above
    std::vector<double> r(size_t(nk + 1), double(missing_value));
    for (int k = 2; k <= nk; ++k) r[size_t(k - 1)] = 0.5 * (v[size_t(k - 2)] + v[size_t(k - 1)]);
    return r;
  };
  // on the device, index k = 1..size
  auto on_device = [&](const std::vector<double>& v) {
    Kokkos::View<double*, Device> a("profile", v.size() + 1);
    const auto h = Kokkos::create_mirror_view(a);
    for (size_t k = 0; k < v.size(); ++k) h(k + 1) = v[k];
    Kokkos::deep_copy(a, h);
    return a;
  };

  const auto ua = st.ua, va = st.va, wa = st.wa, tha = st.tha, ppi = st.ppi, prs = st.prs, rho = st.rho, rf = st.rf;
  const auto qa = st.qa;
  const auto th0 = g.th0, pi0 = g.pi0, rmh = g.rmh, mf = g.mf, zhd = g.zh, c1 = g.c1, c2 = g.c2;
  const auto qv = species(qa, c.nqv);
  const Real umove = c.umove, vmove = c.vmove, rdz = g.rdz, rdx = g.rdx, rdy = g.rdy;
  auto number = [&](const std::string& q) {
    for (int n = 1; n <= c.numq; ++n) if (c.qname[size_t(n - 1)] == q) return n;
    return 0;
  };
  const int nqc = c.nqc /* ptype = 6: "ql" */, nqr = number("qr"), nqi = number("qi"), nqs = number("qs"), nqg = number("qg");
  const bool ice = c.nqs1 > 0 && c.nqs2 >= c.nqs1;
  const int lq1 = c.nql1 > 0 ? c.nql1 : 1, lq2 = c.nql1 > 0 ? c.nql2 : 0, sq1 = ice ? c.nqs1 : 1, sq2 = ice ? c.nqs2 : 0;
  const auto liquid = KOKKOS_LAMBDA(int i, int j, int k) { Real q = 0; for (int n = lq1; n <= lq2; ++n) q = q+qa(i, j, k, n); return q; };
  const auto frozen = KOKKOS_LAMBDA(int i, int j, int k) { Real q = 0; for (int n = sq1; n <= sq2; ++n) q = q+qa(i, j, k, n); return q; };
  const auto one_q = KOKKOS_LAMBDA(int i, int j, int k, int n) { return n > 0 ? qa(i, j, k, n) : 0.0_r; };
  const auto theta = KOKKOS_LAMBDA(int i, int j, int k) { return th0(k)+tha(i, j, k); };
  const auto theta_v = KOKKOS_LAMBDA(int i, int j, int k) {
    return theta(i, j, k)*(1.0_r+K.repsm1*qv(i, j, k)-liquid(i, j, k)-frozen(i, j, k));
  };
  const auto theta_l = KOKKOS_LAMBDA(int i, int j, int k) {
    const Real t = theta(i, j, k);
    return t*(1.0_r-K.xlv*liquid(i, j, k)/(K.cp*t*(pi0(k)+ppi(i, j, k))));
  };

  // ---- means at scalar levels -------------------------------------------
  enum { U, V, TH, T, P, R, PI, QV, QL, QI, THV, THL, RH, RHI, THE, WSP, TM, QC, QR, QI1, QSG, MFU, MFD, NMEAN };
  const bool bulk = c.ptype != 0;
  const auto s = level_sums<NMEAN>(d, 1, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) {
    const Real th = theta(i, j, k), pi = pi0(k)+ppi(i, j, k), tk = th*pi, q = qv(i, j, k), p = prs(i, j, k), ql = liquid(i, j, k), qi = frozen(i, j, k);
    t[U] += ua(i, j, k); t[V] += va(i, j, k); t[TH] += th; t[T] += tk; t[P] += p; t[R] += rho(i, j, k); t[PI] += pi;
    t[QV] += q; t[QL] += ql; t[QI] += qi; t[THV] += theta_v(i, j, k); t[THL] += theta_l(i, j, k);
    t[RH] += q/rslf(p, tk, K.eps); t[RHI] += q/rsif(p, tk, K.eps);
    Real tlcl = tk;   // Bolton (1980)
    if (!(bulk && one_q(i, j, k, nqc) >= 1.0e-6_r)) {
      const Real e = Kokkos::fmax(0.0_r, 0.01_r*p*q/(K.eps+q));    // centred advection can leave q a little below 0
      tlcl = 55.0_r+2840.0_r/(3.5_r*libm::log(tk)-libm::log(1.0e-20_r+e)-4.805_r);
    }
    t[THE] += tk*libm::pow(phys::p00/p, 0.2854_r*(1.0_r-0.28_r*q))*libm::exp(((3376.0_r/tlcl)-2.54_r)*q*(1.0_r+0.81_r*q));
    const Real u = 0.5_r*(ua(i, j, k)+ua(i + 1, j, k))+umove, v = 0.5_r*(va(i, j, k)+va(i, j + 1, k))+vmove;
    t[WSP] += Kokkos::sqrt(u*u+v*v);
    const double r = rho(i, j, k);
    t[TM] += r*(1.0+double(q)+double(ql)+double(qi));
    t[QC] += r*one_q(i, j, k, nqc); t[QR] += r*one_q(i, j, k, nqr); t[QI1] += r*one_q(i, j, k, nqi);
    t[QSG] += r*(double(one_q(i, j, k, nqs))+double(one_q(i, j, k, nqg)));
    const double f = r*0.5*(double(wa(i, j, k))+double(wa(i, j, k + 1)));
    t[f > 0 ? MFU : MFD] += f;
  });
  const auto uavg = unpack(s, U), vavg = unpack(s, V), thavg = unpack(s, TH), pavg = unpack(s, P), qvavg = unpack(s, QV), qlavg = unpack(s, QL),
             thvavg = unpack(s, THV), thlavg = unpack(s, THL), wsp = unpack(s, WSP), qiavg = unpack(s, QI);
  const auto wavg = mean3(wa, 1, nk + 1);
  std::vector<double> qtavg;
  for (int k = 0; k < nk; ++k) qtavg.push_back(qvavg[size_t(k)] + qlavg[size_t(k)] + qiavg[size_t(k)]);

  // cloud threshold: 1e-5, or 1% of saturation if that is less
  std::vector<double> qcrit;
  for (int k = 0; k < nk; ++k) {
    const Real p = Real(pavg[size_t(k)]), t = Real(thavg[size_t(k)]);
    qcrit.push_back(Kokkos::fmin(1.0e-5_r, 0.01_r*rslf(p, t*libm::pow(p*phys::rp00, K.rovcp), K.eps)));
  }

  // ---- numbers and surface values ---------------------------------------
  scalar("mtime", "model time since beginning of simulation", "s", m.mtime());
  scalar("nstep", "time steps since beginning of simulation", "nondimensional", m.nstep());
  scalar("umove", "x component of domain translation velocity (grid motion relative to ground)", "m/s", umove);
  scalar("vmove", "y component of domain translation velocity (grid motion relative to ground)", "m/s", vmove);
  const struct { const char *name, *field, *long_name, *units, *former; } surface[] = {
      {"ust", "ust", "surface friction velocity (u*)", "m/s", ""}, {"znt", "znt", "surface roughness length", "m", ""},
      {"tsk", "tsk", "surface skin temperature (soil/ocean)", "K", ""}, {"psfc", "psfc", "surface pressure", "Pa", ""},
      {"qvsfc", "qsfc", "surface water vapor mixing ratio (sfcmodel=7: approximate)", "kg/kg", "qsfc"},
      {"thflux", "thflux", "surface potential temperature flux", "K m/s", ""}, {"qvflux", "qvflux", "surface water vapor mixing ratio flux", "kg/kg m/s", ""},
      {"u10", "u10", "diagnostic 10 m u wind component (ground-relative)", "m/s", ""}, {"v10", "v10", "diagnostic 10 m v wind component (ground-relative)", "m/s", ""},
      {"s10", "s10", "diagnostic 10 m wind speed (same frame as u10, v10)", "m/s", ""}, {"t2", "t2", "diagnostic 2 m temperature", "K", ""},
      {"qv2", "q2", "diagnostic 2 m water vapor mixing ratio", "kg/kg", "q2"}, {"th2", "th2", "diagnostic 2 m potential temperature", "K", ""},
      {"cd", "cd", "surface exchange coefficient for momentum at 10 m", "nondimensional", ""}, {"ch", "ch", "surface exchange coefficient for heat at 10 m", "nondimensional", ""},
      {"cq", "cq", "surface exchange coefficient for moisture at 10 m", "nondimensional", ""}, {"hpbl", "hpbl", "PBL height: z of max d(theta_rho)/dz", "m", ""},
      {"wspd", "wspd", "surface-layer wind speed (with gust)", "m/s", ""}, {"br", "br", "bulk Richardson number in surface layer", "nondimensional", ""},
      {"psim", "psim", "integrated stability correction psi_m, lowest level", "nondimensional", ""}, {"psih", "psih", "integrated stability correction psi_h, lowest level", "nondimensional", ""},
      {"fm", "fm", "integrated similarity function for momentum, lowest level", "nondimensional", ""}, {"fh", "fh", "integrated similarity function for heat, lowest level", "nondimensional", ""},
      {"rain", "rain", "surface precip. accumulated since model start, all species (liquid equiv.)", "cm", ""},
      {"prate", "prate", "sfc precip. rate, last time step only (ptype=2,4: last fallout species only)", "kg/m^2/s", ""},
      {"lwcf", "lwcf", "longwave cloud forcing at top of atmosphere", "W/m^2", ""}, {"swcf", "swcf", "shortwave cloud forcing at top of atmosphere", "W/m^2", ""},
      {"lwupt", "lwupt", "longwave flux, upward, top of atmosphere (OLR)", "W/m^2", ""}, {"lwdnt", "lwdnt", "longwave flux, downward, top of atmosphere", "W/m^2", ""},
      {"lwupb", "lwupb", "longwave flux, upward, surface", "W/m^2", ""}, {"lwdnb", "lwdnb", "longwave flux, downward, surface", "W/m^2", ""},
      {"swupt", "swupt", "shortwave flux, upward, top of atmosphere", "W/m^2", ""}, {"swdnt", "swdnt", "shortwave flux, downward, top of atmosphere", "W/m^2", ""},
      {"swupb", "swupb", "shortwave flux, upward, surface", "W/m^2", ""}, {"swdnb", "swdnb", "shortwave flux, downward, surface", "W/m^2", ""},
      {"lwuptc", "lwuptc", "longwave flux, upward, top of atmosphere, clear sky", "W/m^2", ""}, {"lwdntc", "lwdntc", "longwave flux, downward, top of atmosphere, clear sky", "W/m^2", ""},
      {"lwupbc", "lwupbc", "longwave flux, upward, surface, clear sky", "W/m^2", ""}, {"lwdnbc", "lwdnbc", "longwave flux, downward, surface, clear sky", "W/m^2", ""},
      {"swuptc", "swuptc", "shortwave flux, upward, top of atmosphere, clear sky", "W/m^2", ""}, {"swdntc", "swdntc", "shortwave flux, downward, top of atmosphere, clear sky", "W/m^2", ""},
      {"swupbc", "swupbc", "shortwave flux, upward, surface, clear sky", "W/m^2", ""}, {"swdnbc", "swdnbc", "shortwave flux, downward, surface, clear sky", "W/m^2", ""}};
  {
    const Results<SumsOf<1>> r(std::size(surface));
    for (size_t n = 0; n < std::size(surface); ++n) {
      if (!f2.count(surface[n].field)) continue;
      const auto a = f2.at(surface[n].field);
      Kokkos::parallel_reduce("surface_mean", box2(1, d.ni, 1, d.nj), KOKKOS_LAMBDA(int i, int j, SumsOf<1>& t) { t.v[0] += a(i, j); },
                              Kokkos::Sum<SumsOf<1>, MemSpace>(r.at(n)));
    }
    auto sum = r.get();
    sum_over_ranks(d, sum);
    const auto computed = [&](const std::string& f) { return m.config().surface.sfcmodel != 5 || (f != "t2" && f != "q2" && f != "th2"); };   // cm1most: no 2 m values
    for (size_t n = 0; n < std::size(surface); ++n)
      if (const auto& x = surface[n]; f2.count(x.field) && computed(x.field)) scalar(x.name, x.long_name, x.units, sum[n].v[0] / points, x.former);
  }
  if (SurfaceHeatFluxes::available(m.fields())) {
    const auto h = SurfaceHeatFluxes::of(m);
    const auto r = domain_sums<2>(d, 1, 1, KOKKOS_LAMBDA(int i, int j, int, double* t) { t[0] += h.sensible(i, j); t[1] += h.latent(i, j); });
    scalar("shf", "surface sensible heat flux, rho*cpm*thflux", "W/m^2", r.v[0] / points, "hfx");
    scalar("lhf", "surface latent heat flux, rho*Lv(tsk)*qvflux", "W/m^2", r.v[1] / points, "qfx");
  }
  if (f3.count("t13")) {
    const auto t13 = f3.at("t13").a, t23 = f3.at("t23").a;
    scalar("stau", "surface kinematic stress magnitude (tau/rho)", "m^2/s^2",
           domain_sums<1>(d, 1, 1, KOKKOS_LAMBDA(int i, int j, int, double* t) { t[0] += surface_stress(t13, t23, rf, i, j); }).v[0] / points);
  }
  {
    const Real s1 = g.cgs1, s2 = g.cgs2, s3 = g.cgs3;
    const auto air = KOKKOS_LAMBDA(int i, int j, int k, Real& p, Real& t, Real& q) {
      p = prs(i, j, k); t = theta(i, j, k)*(pi0(k)+ppi(i, j, k)); q = qv(i, j, k);
    };
    const auto r = domain_sums<4>(d, 1, 1, KOKKOS_LAMBDA(int i, int j, int, double* x) {
      const auto a = Parcel500::rise(nk + 1, [&](int k, Real& p, Real& t, Real& q) {
        if (k > 1) { air(i, j, k - 1, p, t, q); return; }
        Real pp[3], tt[3], qq[3];
        for (int n = 0; n < 3; ++n) air(i, j, n + 1, pp[n], tt[n], qq[n]);
        p = s1*pp[0]+s2*pp[1]+s3*pp[2]; t = s1*tt[0]+s2*tt[1]+s3*tt[2]; q = s1*qq[0]+s2*qq[1]+s3*qq[2];
      });
      x[0] += a.cape; x[1] += a.cin; x[2] += a.lcl; x[3] += a.lfc;
    });
    scalar("cape", "CAPE (500 m mixed-layer parcel)", "J/kg", r.v[0] / points);
    scalar("cin", "CIN (500 m mixed-layer parcel)", "J/kg", r.v[1] / points);
    scalar("lcl", "LCL height AGL (500 m mixed-layer parcel; -1 where none, kept in mean)", "m", r.v[2] / points);
    scalar("lfc", "LFC height AGL (500 m mixed-layer parcel; -1 where none, kept in mean)", "m", r.v[3] / points);
    const auto th0h = g.th0.to_host(), pi0h = g.pi0.to_host();
    if (th0h(nk)*pi0h(nk) < phys::to) {
      const auto z = domain_sums<2>(d, 1, 1, KOKKOS_LAMBDA(int i, int j, int, double* x) {
        Real tx = 1.0e30_r, below = tx;
        int k = 1;
        while (tx > 273.15_r && k < nk) { below = tx; ++k; tx = theta(i, j, k)*(pi0(k)+ppi(i, j, k)); }
        const Real w = (273.15_r-below)/(tx-below);
        x[0] += zhd(k - 1)+(zhd(k)-zhd(k - 1))*w; x[1] += prs(i, j, k - 1)+(prs(i, j, k)-prs(i, j, k - 1))*w;
      });
      scalar("zmelt", "height of melting level", "m", z.v[0] / points);
      scalar("pmelt", "pressure of melting level", "Pa", z.v[1] / points);
    }
  }
  const auto zh = g.zh.to_host();
  {
    int kmax = nk;
    for (int k = nk; k >= 1; --k) if (wsp[size_t(k - 1)] >= wsp[size_t(kmax - 1)]) kmax = k;
    scalar("zwspavgmax", "z AGL of max domain-mean wind speed (ground-relative)", "m", zh(kmax), "zwspmax");
  }

  // ---- columns: water paths, cloud cover, bases and tops ----------------
  enum { CWP, RWP, LWP, PWAT, SPWR, FWP, IWP, SWP, GWP, TCWP, CWP2, RWP2, LWP2, COL,
         CLOUDY = COL, RAINY, WET, ICY, ANY, BASE, BASE2 = BASE + 3, TOP = BASE2 + 3, TOP2 = TOP + 3, NCOL = TOP2 + 3 };
  {
    const auto crit = on_device(qcrit);
    const double dz = c.dz;
    SumsOf<NCOL> t;
    Kokkos::parallel_reduce("output_columns", box2(1, d.ni, 1, d.nj), KOKKOS_LAMBDA(int i, int j, SumsOf<NCOL>& r) {
      double path[CWP2] = {}, base[3] = {}, top[3] = {};
      bool has[5] = {};
      for (int k = 1; k <= nk; ++k) {
        const double mass = double(rho(i, j, k))*dz*rmh(k);
        const Real qc = one_q(i, j, k, nqc), qr = one_q(i, j, k, nqr), ql = liquid(i, j, k), qi = frozen(i, j, k);
        path[CWP] += mass*qc; path[RWP] += mass*qr; path[LWP] += mass*ql; path[PWAT] += mass*qv(i, j, k);
        path[SPWR] += mass*rslf(prs(i, j, k), theta(i, j, k)*(pi0(k)+ppi(i, j, k)), K.eps);
        path[FWP] += mass*qi; path[IWP] += mass*one_q(i, j, k, nqi); path[SWP] += mass*one_q(i, j, k, nqs); path[GWP] += mass*one_q(i, j, k, nqg);
        path[TCWP] += mass*(ql+qi);
        const Real x[5] = {qc, qr, ql, qi, ql+qi};
        for (int n = 0; n < 5; ++n) {
          if (!(x[n] >= Real(crit(k)))) continue;
          if (n < 3) { if (!has[n]) base[n] = zhd(k); top[n] = zhd(k); }
          has[n] = true;
        }
      }
      for (int n = 0; n < CWP2; ++n) r.v[n] += path[n];
      for (int n = 0; n < 3; ++n) {
        r.v[CWP2 + n] += path[n]*path[n];
        r.v[BASE + n] += base[n]; r.v[BASE2 + n] += base[n]*base[n]; r.v[TOP + n] += top[n]; r.v[TOP2 + n] += top[n]*top[n];
      }
      for (int n = 0; n < 5; ++n) r.v[COL + n] += has[n];
    }, Kokkos::Sum<SumsOf<NCOL>>(t));
    sum_over_ranks(d, t.v, NCOL);
    auto mean = [&](int n) { return t.v[n] / points; };
    auto variance = [](double x, double x2) { return std::max(0.0, x2 - x * x); };
    scalar("cwp", "cloud water path (qc only)", "kg/m^2", mean(CWP));
    scalar("rwp", "rain water path (qr only)", "kg/m^2", mean(RWP));
    scalar("lwp", "liquid water path (qc+qr; differs from CF clwvi)", "kg/m^2", mean(LWP));
    scalar("pwat", "water vapor path (qv only; CF: prw, precipitable water)", "kg/m^2", mean(PWAT));
    scalar("spwr", "saturated water vapor path wrt liquid (column RH = pwat/spwr)", "kg/m^2", mean(SPWR));
    if (ice) {
      scalar("fwp", "frozen water path (all ice species)", "kg/m^2", mean(FWP));
      scalar("iwp", "ice-crystal water path (qi only; closest CF: clivi)", "kg/m^2", mean(IWP));
      scalar("swp", "snow water path", "kg/m^2", mean(SWP));
      scalar("gwp", "graupel/hail water path", "kg/m^2", mean(GWP));
    }
    scalar("tcwp", "total condensate water path (all liquid + all ice = lwp + fwp)", "kg/m^2", mean(TCWP));
    scalar("cwpvar", "cloud water path variance", "kg^2/m^4", variance(mean(CWP), mean(CWP2)));
    scalar("rwpvar", "rain water path variance", "kg^2/m^4", variance(mean(RWP), mean(RWP2)));
    scalar("lwpvar", "liquid water path (qc+qr) variance", "kg^2/m^4", variance(mean(LWP), mean(LWP2)));
    scalar("qcfrac_col", "fraction of columns with cloud water", "nondimensional", mean(CLOUDY));
    scalar("qrfrac_col", "fraction of columns with rain water", "nondimensional", mean(RAINY));
    scalar("qlfrac_col", "fraction of columns with liquid (qc+qr)", "nondimensional", mean(WET));
    scalar("qifrac_col", "fraction of columns with ice (qs+qg+qi)", "nondimensional", mean(ICY));
    scalar("qtfrac_col", "fraction of columns with liquid+ice (qc+qr+qs+qg+qi)", "nondimensional", mean(ANY));
    // over the columns that have the species
    const char *id[3] = {"qc", "qr", "ql"}, *what[3] = {"qc", "qr", "ql (=qc+qr)"}, *over[3] = {"cloudy columns", "columns with qr", "columns with ql"};
    for (int pass = 0; pass < 2; ++pass) {
      const int a = pass ? TOP : BASE, a2 = pass ? TOP2 : BASE2;
      const std::string letter = pass ? "t" : "b", word = pass ? "top" : "base";
      for (int n = 0; n < 3; ++n) scalar(id[n] + letter, std::string("avg height of ") + what[n] + " " + word, "m", t.v[a + n] / std::max(1.0, t.v[COL + n]));
      for (int n = 0; n < 3; ++n) {
        const double count = std::max(1.0, t.v[COL + n]);
        const std::string w2 = n < 2 ? std::string(id[n]) + "-" + word : "ql (=qc+qr) " + word;
        scalar(id[n] + letter + "var", "variance of " + w2 + " height over " + over[n], "m^2", variance(t.v[a + n] / count, t.v[a2 + n] / count));
      }
    }
  }

  // ---- means ------------------------------------------------------------
  column("u", "u component of velocity (grid-relative)", "m/s", S, uavg);
  column("u_zf", "u component of velocity (grid-relative), averaged to w levels", "m/s", W, between(uavg), "uinterp");
  column("v", "v component of velocity (grid-relative)", "m/s", S, vavg);
  column("v_zf", "v component of velocity (grid-relative), averaged to w levels", "m/s", W, between(vavg), "vinterp");
  column("w", "vertical velocity", "m/s", W, wavg);
  column("th", "potential temperature", "K", S, thavg);
  column("th_zf", "potential temperature, averaged to w levels", "K", W, between(thavg), "thinterp");
  column("t", "temperature", "K", S, unpack(s, T));
  column("prs", "pressure", "Pa", S, pavg);
  column("prs_zf", "pressure, averaged to w levels", "Pa", W, between(pavg), "prsinterp");
  column("rho", "dry-air density", "kg/m^3", S, unpack(s, R));
  column("rho_zf", "dry-air density, averaged to w levels", "kg/m^3", W, mean3(rf, 1, nk + 1), "rhointerp");
  column("exner", "Exner function (nondimensional pressure)", "nondimensional", S, unpack(s, PI), "ppi");
  const std::map<std::string, const char*> names{
      {"qv", "water vapor mixing ratio"}, {"qc", "cloud water mixing ratio"}, {"ql", "liquid water mixing ratio"}, {"qr", "rain water mixing ratio"}, {"qi", "cloud ice mixing ratio"},
      {"qs", "snow mixing ratio"}, {"qg", "graupel/hail mixing ratio"}, {"nci", "cloud ice number concentration"}, {"ncs", "snow number concentration"},
      {"ncr", "rain number concentration"}, {"ncg", "graupel/hail number concentration"}};
  for (int n = 1; n <= c.numq; ++n) {
    const std::string q = c.qname[size_t(n - 1)];
    column(q, names.count(q) ? names.at(q) : q, q[0] == 'n' ? "1/kg" : "kg/kg", S, n == c.nqv ? qvavg : mean3(species(qa, n), 1, nk));
  }
  column("qliq", "liquid water mixing ratio", "kg/kg", S, qlavg);
  column("qice", "ice mixing ratio (all ice species)", "kg/kg", S, qiavg);
  column("qt", "total water mixing ratio", "kg/kg", S, qtavg);
  if (nl.geti("output_dbz", 0) >= 1) {
    if (const auto z = ReflectivityField::of(m)) {
      const auto ref = z->melting_levels(d);
      const auto x = *z;
      column("dbz", "reflectivity", "dBZ", S, unpack(level_sums<1>(d, 1, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) { t[0] += x(ref, i, j, k); }), 0));
    }
  }
  if (f3.count("vtc")) {     // output_fallvel = 1: fall speeds in the last step
    const char* q[5] = {"c", "r", "i", "s", "g"};
    const int nq[5] = {nqc, nqr, nqi, nqs, nqg};
    std::vector<double> flux[5], total(size_t(nk), 0.0);
    for (int n = 0; n < 5; ++n) {
      const auto vt = f3.at(std::string("vt") + q[n]).a, x = species(qa, nq[n]);
      const auto r = level_sums<2>(d, 1, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) { t[0] += vt(i, j, k); t[1] += double(rho(i, j, k))*vt(i, j, k)*x(i, j, k); });
      column(std::string("f") + q[n], std::string("fall velocity of q") + q[n], "m/s", S, unpack(r, 0));
      flux[n] = unpack(r, 1);
      for (size_t k = 0; k < total.size(); ++k) total[k] += flux[n][k];
    }
    for (int n = 0; n < 5; ++n) column(std::string("prec") + q[n], std::string("precip flux for q") + q[n], "kg/m^2/s", S, flux[n]);
    column("prec", "total precip flux", "kg/m^2/s", S, total);
  }
  column("qcrit", "cloud threshold mixing ratio: min(1e-5, 1% of saturation over liquid)", "kg/kg", S, qcrit);

  const Parcel mixed = adiabatic_parcel(100.0, 300.0, zh, thavg, qvavg, pavg, K), surface_air = adiabatic_parcel(-1.0e30, 50.0, zh, thavg, qvavg, pavg, K);
  column("qc_ad", "adiabatic qc of a parcel from the 100-300 m mean air (reversible, liquid)", "kg/kg", S, mixed.qc);
  column("qc_ad_sl", "adiabatic qc of a parcel from the z<=50 m mean air (reversible, liquid)", "kg/kg", S, surface_air.qc);
  scalar("zlcl_ad", "LCL of the mixed-layer parcel used for qc_ad (first level with qc_ad>0)", "m", mixed.lcl);

  // ---- second and third moments at scalar levels, cloud fractions -------
  const auto um = on_device(uavg), vm = on_device(vavg), wm = on_device(wavg), thm = on_device(thavg), qvm = on_device(qvavg), qlm = on_device(qlavg),
             qtm = on_device(qtavg), thvm = on_device(thvavg), thlm = on_device(thlavg), crit = on_device(qcrit);
  enum { FQC, FQR, FQL, FQI, FQT, UU, UUU, VV, VVV, WW, UV, UW, VW, TT, TTT, UT, VT, TVTV, TLTL, QQ, QQQ, QLQL, QTQT, WWT, WTT, UU1, VV1, NMOM };
  const auto a = level_sums<NMOM>(d, 1, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) {
    const Real cr = Real(crit(k)), qc = one_q(i, j, k, nqc), qr = one_q(i, j, k, nqr), ql = liquid(i, j, k), qi = frozen(i, j, k);
    t[FQC] += qc >= cr; t[FQR] += qr >= cr; t[FQL] += ql >= cr; t[FQI] += qi >= cr; t[FQT] += ql+qi >= cr;
    const double u = 0.5*((ua(i, j, k)-um(k))+(ua(i + 1, j, k)-um(k))), v = 0.5*((va(i, j, k)-vm(k))+(va(i, j + 1, k)-vm(k)));
    const double w = 0.5*((wa(i, j, k)-wm(k))+(wa(i, j, k + 1)-wm(k + 1)));
    const double th = double(theta(i, j, k))-thm(k), tv = theta_v(i, j, k)-thvm(k), tl = theta_l(i, j, k)-thlm(k), q = qv(i, j, k)-qvm(k);
    const double l = ql-qlm(k), qt = double(qv(i, j, k))+double(ql)+double(qi)-qtm(k), u1 = ua(i, j, k)-um(k), v1 = va(i, j, k)-vm(k);
    t[UU] += u*u; t[UUU] += u*u*u; t[VV] += v*v; t[VVV] += v*v*v; t[WW] += w*w; t[UV] += u*v; t[UW] += u*w; t[VW] += v*w;
    t[TT] += th*th; t[TTT] += th*th*th; t[UT] += u*th; t[VT] += v*th; t[TVTV] += tv*tv; t[TLTL] += tl*tl; t[QQ] += q*q; t[QQQ] += q*q*q;
    t[QLQL] += l*l; t[QTQT] += qt*qt; t[WWT] += w*w*th; t[WTT] += w*th*th; t[UU1] += u1*u1; t[VV1] += v1*v1;
  });
  if (nqc > 0) {
    std::vector<double> qcmax;
    const auto qc = species(qa, nqc);
    for (const auto& e : local_level_extremes(d, 1, nk, qc)) qcmax.push_back(std::max(0.0, e.max));
    max_over_ranks(d, qcmax.data(), nk);
    column("qcmax", "maximum cloud-water mixing ratio qc in the level", "kg/kg", S, qcmax);
  }
  column("qcfrac", "fraction of grid points with qc >= qcrit", "nondimensional", S, unpack(a, FQC));
  column("qrfrac", "fraction of grid points with qr >= qcrit", "nondimensional", S, unpack(a, FQR));
  column("qlfrac", "fraction of grid points with ql = qc+qr >= qcrit", "nondimensional", S, unpack(a, FQL));
  column("qifrac", "fraction of grid points with total ice (all ice species) >= qcrit", "nondimensional", S, unpack(a, FQI));
  column("qtfrac", "fraction of grid points with all liquid + all ice species >= qcrit", "nondimensional", S, unpack(a, FQT));
  const struct { const char *name, *long_name; int n; } fractions[] = {{"clw", "mass fraction of cloud liquid water", QC}, {"cli", "mass fraction of cloud ice", QI1},
      {"plw", "mass fraction of precipitating liquid water", QR}, {"pli", "mass fraction of precipitating ice", QSG}};
  for (const auto& x : fractions) {
    std::vector<double> v;
    for (const auto& y : s) v.push_back(y.v[x.n] / y.v[TM]);
    column(x.name, x.long_name, "kg/kg", S, v);
  }
  column("thv", "virtual (density) potential temperature: theta*(1+0.61qv-ql-qice)", "K", S, thvavg);
  column("thl", "liquid-water potential temperature (simple definition)", "K", S, thlavg);
  column("the", "equivalent potential temperature", "K", S, unpack(s, THE));
  column("rh", "relative humidity (wrt liquid)", "nondimensional", S, unpack(s, RH));
  if (ice) column("rhi", "relative humidity (wrt ice)", "nondimensional", S, unpack(s, RHI));
  const bool tke = c.use_tke();
  std::vector<double> stke;
  if (tke) {
    stke = mean3(st.tkea, 1, nk + 1);
    column("tke_sgs", "subgrid turbulence kinetic energy", "m^2/s^2", W, stke, "tke");
    std::vector<double> v;
    for (int k = 0; k < nk; ++k) v.push_back(0.5 * (stke[size_t(k)] + stke[size_t(k + 1)]));
    column("tke_sgs_zh", "subgrid turbulence kinetic energy, averaged to scalar levels", "m^2/s^2", S, v);
  }
  const struct { const char *name, *long_name, *units; } turb[] = {{"dissten", "subgrid tke dissipation rate", "m^2/s^3"},
      {"epst", "subgrid energy transfer (subgrid stress x strain rate)", "m^2/s^3"}, {"nm", "squared Brunt-Vaisala frequency", "1/s^2"},
      {"kmh", "horizontal eddy viscosity for momentum", "m^2/s"}, {"kmv", "vertical eddy viscosity for momentum", "m^2/s"},
      {"khh", "horizontal eddy diffusivity for scalars", "m^2/s"}, {"khv", "vertical eddy diffusivity for scalars", "m^2/s"}};
  for (const auto& x : turb) {
    if (!f3.count(x.name) || f3.at(x.name).a.ub(2) < nk + 1) continue;
    auto v = mean3(f3.at(x.name).a, 1, nk + 1);
    if (x.name[0] != 'k') v.front() = v.back() = missing_value;   // the terms exist at levels 2..nk only
    column(x.name, x.long_name, x.units, W, v);
  }
  if (m.numdiss()) {
    constexpr int NR = 11, NC = OpticalTurbulence::N;
    const bool valid = m.numdiss()->valid(m);
    const auto rate = m.numdiss()->rates();
    const auto o = m.numdiss()->optical(m);
    const auto x = level_sums<NR + NC>(d, 1, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) {
      for (int n = 0; n < 4; ++n) { t[2*n] += rate.lin[n](i, j, k); t[2*n + 1] += rate.nonlin[n](i, j, k); }
      for (int n = 0; n < 3; ++n) t[8 + n] += rate.sgs[n](i, j, k);
      o.add_to(i, j, k, t + NR);
    });
    const struct { const char *name, *long_name, *units; } names[NR] = {
        {"epsnum_lin", "numerical KE dissipation, linear 5th-order part", "m^2/s^3"}, {"epsnum_nl", "numerical KE dissipation, WENO/nonlinear part", "m^2/s^3"},
        {"chinum_thl_lin", "numerical theta_l variance dissipation, linear part", "K^2/s"}, {"chinum_thl_nl", "numerical theta_l variance dissipation, nonlinear part", "K^2/s"},
        {"chinum_qt_lin", "numerical q_t variance dissipation, linear part", "kg^2/kg^2/s"}, {"chinum_qt_nl", "numerical q_t variance dissipation, nonlinear part", "kg^2/kg^2/s"},
        {"chinum_thlqt_lin", "numerical theta_l-q_t covariance dissipation, linear part", "K kg/kg/s"}, {"chinum_thlqt_nl", "numerical theta_l-q_t covariance dissipation, nonlinear pt", "K kg/kg/s"},
        {"chisgs_thl", "subgrid theta_l variance dissipation", "K^2/s"}, {"chisgs_qt", "subgrid q_t variance dissipation", "kg^2/kg^2/s"}, {"chisgs_thlqt", "subgrid theta_l-q_t covariance dissipation", "K kg/kg/s"}};
    const auto put = [&](const auto& n, int at) {
      column(n.name, std::string("domain average of ")+n.long_name, n.units, S, valid ? unpack(x, at) : std::vector<double>());   // empty: missing
    };
    for (int n = 0; n < NR; ++n) put(names[n], n);
    for (int n = 0; n < NC; ++n) put(OpticalTurbulence::names[n], NR + n);
  }
  if (f3.count("swten") && f3.count("lwten")) {
    column("swten", "temperature tendency, shortwave radiation", "K/s", S, mean3(f3.at("swten").a, 1, nk));
    column("lwten", "temperature tendency, longwave radiation", "K/s", S, mean3(f3.at("lwten").a, 1, nk));
    const struct { const char *name, *field, *long_name, *units; } last_call[] = {
        {"swtenc", "swtenc_mean", "temperature tendency, shortwave radiation, clear sky", "K/s"},
        {"lwtenc", "lwtenc_mean", "temperature tendency, longwave radiation, clear sky", "K/s"}, {"cldfra", "cldfra_mean", "cloud fraction from radiation scheme", "nondimensional"}};
    for (const auto& x : last_call) {
      if (!m.fields().f1.count(x.field)) continue;
      const auto h = m.fields().f1.at(x.field).to_host();
      std::vector<double> v;
      for (int k = 1; k <= nk; ++k) v.push_back(h(k));
      column(x.name, x.long_name, x.units, S, v);
    }
  }

  if (f3.count("frad")) {     // testcase 4 and 5 (radiation/cm1k_simplerad.hpp)
    const auto frad = mean3(f3.at("frad").a, 1, nk + 1);
    const auto mhh = g.mh.to_host();
    std::vector<double> heating;
    for (int k = 1; k <= nk; ++k) heating.push_back(-(frad[size_t(k)]-frad[size_t(k - 1)])*g.rdz*mhh(k)/double(K.cp*SimpleRadiation::rhoi));
    column("frad", "net upward longwave flux of the simple radiation scheme, start of the last step", "W/m^2", W, frad);
    column("thrad", "potential temperature tendency from the simple radiation scheme, as applied", "K/s", S, heating);
    const auto zir = f2.at("zir");
    const auto z = domain_sums<1>(d, 1, 1, KOKKOS_LAMBDA(int i, int j, int, double* t) { t[0] += zir(i, j); });
    const double mean = z.v[0] / points;
    const auto var = domain_sums<1>(d, 1, 1, KOKKOS_LAMBDA(int i, int j, int, double* t) { t[0] += (zir(i, j)-mean)*(zir(i, j)-mean); });
    scalar("zir", "height where total water crosses 8 g/kg, from the simple radiation scheme", "m", mean);
    scalar("zirvar", "variance of zir", "m^2", var.v[0] / points);
  }

  auto base = [&](const char* n, const char* l, const char* u, const FArray1& x, Series::Kind kind = Series::AtS) {
    const auto h = x.to_host();
    std::vector<double> v;
    for (int k = 1; k <= nk; ++k) v.push_back(h(k));
    if (kind == Series::AtW) v.push_back(0.0);   // no motion through the model top
    column(n, l, u, kind, v);
  };
  base("ug", "u-component of geostrophic wind (grid-relative)", "m/s", fc.ug);
  base("vg", "v-component of geostrophic wind (grid-relative)", "m/s", fc.vg);
  base("u0", "base-state u (grid-relative)", "m/s", g.u0);
  base("v0", "base-state v (grid-relative)", "m/s", g.v0);
  base("th0", "base-state potential temperature", "K", g.th0);
  base("qv0", "base-state water vapor mixing ratio", "kg/kg", g.qv0);
  base("prs0", "base-state pressure", "Pa", g.prs0);

  const struct { const char *name, *long_name, *units; int n; } moments[] = {
      {"upup_zh", "< u-prime u-prime >, at scalar levels", "m^2/s^2", UU}, {"upupup_zh", "< u-prime u-prime u-prime >, at scalar levels", "m^3/s^3", UUU},
      {"vpvp_zh", "< v-prime v-prime >, at scalar levels", "m^2/s^2", VV}, {"vpvpvp_zh", "< v-prime v-prime v-prime >, at scalar levels", "m^3/s^3", VVV},
      {"wpwp_zh", "< w-prime w-prime >, at scalar levels (w averaged to them)", "m^2/s^2", WW}, {"upvp_zh", "< u-prime v-prime >, at scalar levels", "m^2/s^2", UV},
      {"upwp_zh", "< u-prime w-prime >, at scalar levels (w averaged to them)", "m^2/s^2", UW}, {"vpwp_zh", "< v-prime w-prime >, at scalar levels (w averaged to them)", "m^2/s^2", VW},
      {"thvarr_zh", "resolved potential temperature variance, at scalar levels", "K^2", TT}, {"tptptp_zh", "< theta-prime theta-prime theta-prime >, at scalar levels", "K^3", TTT},
      {"uptp_zh", "< u-prime theta-prime >, at scalar levels", "K m/s", UT}, {"vptp_zh", "< v-prime theta-prime >, at scalar levels", "K m/s", VT},
      {"thvvarr_zh", "resolved density potential temperature variance, at scalar levels", "K^2", TVTV},
      {"thlvarr_zh", "resolved liquid-water potential temperature variance, at scalar levels", "K^2", TLTL}, {"qvvarr_zh", "resolved qv variance, at scalar levels", "kg^2/kg^2", QQ},
      {"qpqpqp_zh", "< qv-prime qv-prime qv-prime >, at scalar levels", "kg^3/kg^3", QQQ}, {"qlvarr_zh", "resolved ql variance, at scalar levels", "kg^2/kg^2", QLQL},
      {"qtvarr_zh", "resolved variance of qt (qv + liquid + ice), at scalar levels", "kg^2/kg^2", QTQT},
      {"wpwptp_zh", "< w-prime w-prime theta-prime >, at scalar levels (w averaged to them)", "K m^2/s^2", WWT},
      {"wptptp_zh", "< w-prime theta-prime theta-prime >, at scalar levels (w averaged to them)", "K^2 m/s", WTT}};
  for (const auto& x : moments) column(x.name, x.long_name, x.units, S, unpack(a, x.n));

  // ---- averages over classes of points ----------------------------------
  // Cloudy: qc+qi >= qcrit. Precipitating condensate qp: all other condensate.
  //   _c   cloudy                  _cc  cloudy, thv > mean, w > 0 (cloud core)
  //   _cu  cloudy, w > 0           _bc  cloudy, thv > mean
  //   _dd  not cloudy, qp >= 1e-5, w < 0
  //   _cdn cloudy or qp >= 1e-4, thv < mean
  // Means are over the points of the class, 0 at levels without any; the mass
  // fluxes mf and mfm are per total area. Perturbations in the covariances are
  // from the domain mean, so that (fraction x mean) adds up between classes.
  {
    constexpr int nclass = 6;
    const struct { const char *suffix, *average, *label, *fraction; } classes[nclass] = {
        {"_c", "in-cloud", "cloud", "cloud area fraction (qc+qi>=qcrit)"},
        {"_cc", "in-cloud-core", "cloud-core", "cloud-core area fraction (cloudy, thv>thvavg, w>0)"},
        {"_cu", "in-cloudy-updraft", "cloudy-updraft", "cloudy-updraft area fraction (cloudy, w>0)"},
        {"_bc", "in-buoyant-cloud", "buoyant-cloud", "buoyant-cloud area fraction (cloudy, thv>thvavg)"},
        {"_dd", "in-precip-downdraft", "precip-downdraft", "precip-downdraft area fraction (not cloudy, qp>=1e-5, w<0)"},
        {"_cdn", "in-downdraft-core", "downdraft-core", "downdraft-core area fraction (cloudy or qp>=1e-4, thv<thvavg)"}};
    const auto cloud = KOKKOS_LAMBDA(int i, int j, int k) { return one_q(i, j, k, nqc)+one_q(i, j, k, nqi); };
    const auto precip = KOKKOS_LAMBDA(int i, int j, int k) { return Kokkos::fmax(0.0_r, liquid(i, j, k)+frozen(i, j, k)-cloud(i, j, k)); };
    const auto w_s = KOKKOS_LAMBDA(int i, int j, int k) { return 0.5_r*(wa(i, j, k)+wa(i, j, k + 1)); };
    const auto member = KOKKOS_LAMBDA(int n, int i, int j, int k) {
      const bool cloudy = cloud(i, j, k) >= Real(crit(k));
      const Real w = w_s(i, j, k);
      if (n == 0) return cloudy;
      if (n == 2) return cloudy && w > 0.0_r;
      if (n == 4) return !cloudy && w < 0.0_r && precip(i, j, k) >= 1.0e-5_r;
      if (n == 5) return (cloudy || precip(i, j, k) >= 1.0e-4_r) && theta_v(i, j, k) < Real(thvm(k));
      return cloudy && (n == 3 || w > 0.0_r) && theta_v(i, j, k) > Real(thvm(k));
    };
    enum { XW = nclass, XU, XV, XQC, NFIRST };
    auto first = local_level_sums<NFIRST>(d, 1, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) {
      for (int n = 0; n < nclass; ++n) t[n] += member(n, i, j, k);
      t[XW] += w_s(i, j, k); t[XU] += 0.5_r*(ua(i, j, k)+ua(i + 1, j, k)); t[XV] += 0.5_r*(va(i, j, k)+va(i, j + 1, k)); t[XQC] += one_q(i, j, k, nqc);
    });
    const auto here = first;
    sum_over_ranks(d, first);
    const auto wsm = on_device(unpack(first, XW)), usm = on_device(unpack(first, XU)), vsm = on_device(unpack(first, XV)), qcm = on_device(unpack(first, XQC)),
               ad = on_device(mixed.qc), ad_sl = on_device(surface_air.qc);
    enum { CU, CV, CW, CTH, CTHV, CTHL, CQV, CQL, CQI, CQT, CB, CMF, CMFM, CWW, CWTHL, CWQT, CWQC, CWTHV, CWU, CWV, CQP, CAF, CAFU, CAFSL, CAFUSL, CMSE, CMSEF, NC };
    const struct { const char *name, *long_name, *units; int n; } vars[] = {
        {"u", "u component of velocity (grid-relative)", "m/s", CU}, {"v", "v component of velocity (grid-relative)", "m/s", CV},
        {"w", "vertical velocity at scalar levels", "m/s", CW}, {"th", "potential temperature", "K", CTH},
        {"thv", "virtual pot. temp. incl. condensate loading", "K", CTHV}, {"thl", "liquid-water pot. temperature (simple def.)", "K", CTHL},
        {"qv", "water vapor mixing ratio", "kg/kg", CQV}, {"ql", "liquid water mixing ratio (qc+qr)", "kg/kg", CQL},
        {"qice", "ice mixing ratio (all ice species)", "kg/kg", CQI}, {"qt", "total water mixing ratio", "kg/kg", CQT},
        {"buoy", "buoyancy, g*(thv-thvavg)/thvavg", "m/s^2", CB}, {"mf", " dry-air mass flux, per unit total area", "kg/m^2/s", CMF},
        {"mfm", " moist-air mass flux, per unit total area", "kg/m^2/s", CMFM}, {"ww", "w-variance wrt domain avg", "m^2/s^2", CWW},
        {"wthl", "w-thl covariance wrt domain avg", "K m/s", CWTHL}, {"wqt", "w-qt covariance wrt domain avg", "kg/kg m/s", CWQT},
        {"wqc", "w-qc (cloud water) covariance wrt domain avg", "kg/kg m/s", CWQC}, {"wthv", "w-thv covariance wrt domain avg", "K m/s", CWTHV},
        {"wu", "w-u covariance wrt domain avg", "m^2/s^2", CWU}, {"wv", "w-v covariance wrt domain avg", "m^2/s^2", CWV},
        {"qp", "precip condensate (total condensate - qc - qi)", "kg/kg", CQP},
        {"af", "adiabatic fraction qc/qc_ad, 0 if qc_ad<1e-6", "nondimensional", CAF}, {"afund", "fraction of the class with qc/qc_ad >= 0.9", "nondimensional", CAFU},
        {"afsl", "adiabatic fraction qc/qc_ad_sl, 0 if qc_ad_sl<1e-6", "nondimensional", CAFSL},
        {"afundsl", "fraction of the class with qc/qc_ad_sl >= 0.9", "nondimensional", CAFUSL},
        {"mse", "moist static energy /cp, (cp T + g z + Lv qv)/cp", "K", CMSE}, {"msef", "frozen MSE /cp, (cp T + g z + Lv qv - Lf qice)/cp", "K", CMSEF}};
    // all classes in one sum over the ranks; a level without points on this rank costs nothing
    const Results<SumsOf<NC>> results(size_t(nclass * nk));
    for (int n = 0; n < nclass; ++n) {
      for (int k = 1; k <= nk; ++k) {
        if (here[size_t(k - 1)].v[n] == 0) continue;
        Kokkos::parallel_reduce("class_means", box2(1, d.ni, 1, d.nj), KOKKOS_LAMBDA(int i, int j, SumsOf<NC>& r) {
          if (!member(n, i, j, k)) return;
          double* t = r.v;
          const Real th = theta(i, j, k), tv = theta_v(i, j, k), tl = theta_l(i, j, k), q = qv(i, j, k), ql = liquid(i, j, k), qi = frozen(i, j, k), qt = q+ql+qi;
          const Real w = w_s(i, j, k), wp = w-Real(wsm(k)), tvm = Real(thvm(k)), qc = one_q(i, j, k, nqc);
          const Real u = 0.5_r*(ua(i, j, k)+ua(i + 1, j, k)), v = 0.5_r*(va(i, j, k)+va(i, j + 1, k));
          t[CU] += u; t[CV] += v; t[CW] += w; t[CTH] += th; t[CTHV] += tv; t[CTHL] += tl; t[CQV] += q; t[CQL] += ql; t[CQI] += qi; t[CQT] += qt;
          t[CB] += K.g*(tv-tvm)/tvm; t[CMF] += rho(i, j, k)*w; t[CMFM] += rho(i, j, k)*(1.0_r+q+ql+qi)*w;
          t[CWW] += wp*wp; t[CWTHL] += wp*(tl-Real(thlm(k))); t[CWQT] += wp*(qt-Real(qtm(k))); t[CWQC] += wp*(qc-Real(qcm(k)));
          t[CWTHV] += wp*(tv-tvm); t[CWU] += wp*(u-Real(usm(k))); t[CWV] += wp*(v-Real(vsm(k))); t[CQP] += precip(i, j, k);
          const Real qa1 = Real(ad(k)), qa2 = Real(ad_sl(k));
          if (qa1 >= 1.0e-6_r) { t[CAF] += qc/qa1; t[CAFU] += qc >= 0.9_r*qa1; }
          if (qa2 >= 1.0e-6_r) { t[CAFSL] += qc/qa2; t[CAFUSL] += qc >= 0.9_r*qa2; }
          const Real temp = th*(pi0(k)+ppi(i, j, k)), e = K.g*zhd(k)+K.xlv*q;
          t[CMSE] += temp+e/K.cp; t[CMSEF] += temp+(e-(K.xls-K.xlv)*qi)/K.cp;
        }, Kokkos::Sum<SumsOf<NC>, MemSpace>(results.at(size_t(n * nk + k - 1))));
      }
    }
    auto sums = results.get();
    sum_over_ranks(d, sums);
    for (int n = 0; n < nclass; ++n) {
      const auto& x = classes[n];
      column(std::string("frac") + x.suffix, x.fraction, "nondimensional", S, unpack(first, n));
      for (const auto& y : vars) {
        if ((!ice && (y.n == CQI || y.n == CMSEF)) || (nqc == 0 && (y.n == CWQC || (y.n >= CAF && y.n <= CAFUSL)))) continue;
        const bool flux = y.n == CMF || y.n == CMFM;
        std::vector<double> v;
        for (int k = 0; k < nk; ++k) v.push_back(sums[size_t(n * nk + k)].v[y.n] / (flux ? points : std::max(1.0, first[size_t(k)].v[n])));
        column(std::string(y.name) + x.suffix, flux ? std::string(x.label) + y.long_name : std::string(y.long_name) + " (" + x.average + " average)", y.units, S, v);
      }
    }
  }

  // ---- boundary-layer depth: heights of the largest gradients -----------
  {
    const auto h = ColumnHeights::of(m);
    const auto r = domain_sums<4>(d, 1, 1, KOKKOS_LAMBDA(int i, int j, int, double* t) {
      const Real z = h.inversion(i, j), x = h.mixed_layer(i, j);
      if (z >= 0.0_r) { t[0] += z; t[1] += 1; }
      if (x >= 0.0_r) { t[2] += x; t[3] += 1; }
    });
    scalar("zinv", "inversion height: z of max d(theta)/dz below the sponge (-1: at its top)", "m", r.v[1] > 0 ? r.v[0] / r.v[1] : -1.0);
    scalar("hmix", "mixed-layer height (mean over columns with one; -1: none)", "m", r.v[3] > 0 ? r.v[2] / r.v[3] : -1.0);
    const int tc = c.testcase;
    const bool zitb = (tc >= 1 && tc <= 7) || tc == 9 || tc == 10 || tc == 15 || tc >= 16;
    if (zitb || tc == 11 || tc == 14) {
      const auto zf = g.zf;
      const FArray2 zi("output_zi", {1, 1}, {d.ni, d.nj});
      const auto t = domain_sums<2>(d, 1, 1, KOKKOS_LAMBDA(int i, int j, int, double* y) {
        Real tmax = 0, qmax = 0, z = 0, zq = 0;   // above 200 m
        for (int k = nk; k >= 2 && zhd(k) >= 200.0_r; --k) {
          const Real dt = (tha(i, j, k)-tha(i, j, k - 1))*rdz*mf(k), dq = (qv(i, j, k)-qv(i, j, k - 1))*rdz*mf(k);
          if (dt >= tmax) { tmax = dt; z = zf(k); }
          if (Kokkos::fabs(dq) >= Kokkos::fabs(qmax)) { qmax = dq; zq = zf(k); }
        }
        zi(i, j) = z;
        y[0] += z; y[1] += zq;
      });
      const double mean = t.v[0] / points;
      const Extremes e = extremes_of(d, 1, 1, KOKKOS_LAMBDA(int i, int j, int) { return zi(i, j); });
      const auto var = domain_sums<1>(d, 1, 1, KOKKOS_LAMBDA(int i, int j, int, double* y) { y[0] += (zi(i, j)-mean)*(zi(i, j)-mean); });
      scalar("zi", "BL depth: domain mean of column z(max dtheta/dz), z>=200 m (moist: theta-theta0)", "m", mean);
      scalar("zimin", "minimum value of zi", "m", e.min);
      scalar("zimax", "maximum value of zi", "m", e.max);
      scalar("zivar", "variance of zi", "m^2", var.v[0] / points);
      scalar("ziq", "BL depth: domain mean of column z(max |dqv/dz|), z>=200 m", "m", t.v[1] / points);
    }
    if (zitb) {
      const auto mfh = g.mf.to_host(), zfh = g.zf.to_host();
      Real tmax = -1.0e30_r, z = 0;
      for (int k = nk; k >= 2; --k) {
        const Real dt = (Real(thvavg[size_t(k - 1)])-Real(thvavg[size_t(k - 2)]))*rdz*mfh(k);
        if (dt >= tmax) { tmax = dt; z = zfh(k); }
      }
      scalar("zitb", "BL depth: max-gradient method on mean theta_rho (thv incl. condensate)", "m", z);
    }
  }

  // ---- moments at w levels ----------------------------------------------
  enum { XUU, XVV, XWW, XUV, XUW, XVW, XWWW, XWUU, XWVV, XTT, NW };
  const auto b = level_sums<NW>(d, 2, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) {
    const double u = 0.25*((ua(i, j, k)-um(k))+(ua(i, j, k - 1)-um(k - 1))+(ua(i + 1, j, k)-um(k))+(ua(i + 1, j, k - 1)-um(k - 1)));
    const double v = 0.25*((va(i, j, k)-vm(k))+(va(i, j, k - 1)-vm(k - 1))+(va(i, j + 1, k)-vm(k))+(va(i, j + 1, k - 1)-vm(k - 1)));
    const double w = wa(i, j, k)-wm(k), th = 0.5*((theta(i, j, k)-thm(k))+(theta(i, j, k - 1)-thm(k - 1)));
    t[XUU] += u*u; t[XVV] += v*v; t[XWW] += w*w; t[XUV] += u*v; t[XUW] += u*w; t[XVW] += v*w; t[XWWW] += w*w*w; t[XWUU] += w*u*u; t[XWVV] += w*v*v;
    t[XTT] += th*th;
  });
  const struct { const char *name, *long_name, *units; int n; } moments_w[] = {
      {"thvarr_zf", "resolved potential temperature variance, at w levels (averaged to them)", "K^2", XTT},
      {"upup_zf", "< u-prime u-prime >, at w levels (u, v averaged to them)", "m^2/s^2", XUU}, {"vpvp_zf", "< v-prime v-prime >, at w levels (u, v averaged to them)", "m^2/s^2", XVV},
      {"wpwp_zf", "< w-prime w-prime >, at w levels", "m^2/s^2", XWW}, {"upvp_zf", "< u-prime v-prime >, at w levels (u, v averaged to them)", "m^2/s^2", XUV},
      {"upwp_zf", "< u-prime w-prime >, at w levels (u, v averaged to them)", "m^2/s^2", XUW}, {"vpwp_zf", "< v-prime w-prime >, at w levels (u, v averaged to them)", "m^2/s^2", XVW},
      {"wpwpwp_zf", "< w-prime w-prime w-prime >, at w levels", "m^3/s^3", XWWW}, {"wpupup_zf", "< w-prime u-prime u-prime >, at w levels (u, v averaged to them)", "m^3/s^3", XWUU},
      {"wpvpvp_zf", "< w-prime v-prime v-prime >, at w levels (u, v averaged to them)", "m^3/s^3", XWVV}};
  for (const auto& x : moments_w) column(x.name, x.long_name, x.units, W, at_w(unpack(b, x.n), x.n == XTT ? double(missing_value) : 0.0), x.n == XWW ? "wpwp_w" : "");

  // ---- vertical fluxes as the advection scheme sees them ----------------
  auto flux_of = [&](const std::string& name, const char* what, const char* units, const FArray3& x, flux::Scheme scheme, double weps, bool skip_zero, int di, int dj,
                     const std::vector<double>& subgrid) {
    const auto r = level_sums<4>(d, 2, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) {
      const Real w = di+dj ? 0.5_r*(wa(i, j, k)+wa(i - di, j - dj, k)) : wa(i, j, k);
      const Real lin = c1(k)*x(i, j, k - 1)+c2(k)*x(i, j, k);
      const auto y = interpolated(scheme, w, x, i, j, k, nk, lin, weps, skip_zero);
      const Real up = y.scheme, mid = y.centred;
      t[0] += up; t[1] += double(w)*mid; t[2] += double(w)*(double(up)-double(mid)); t[3] += w;
    });
    std::vector<double> resolved, diffusion;
    for (const auto& y : r) {
      resolved.push_back((y.v[1] - y.v[0] / points * y.v[3]) / points);
      diffusion.push_back(y.v[2] / points);
    }
    column(name + "r", std::string("vertical flux of ") + what + ", resolved", units, W, at_w(resolved, 0.0));
    if (!subgrid.empty()) column(name + "s", std::string("vertical flux of ") + what + ", subgrid", units, W, subgrid);
    column(name + "d", std::string("vertical flux of ") + what + ", diffusion", units, W, at_w(diffusion, 0.0));
  };
  const bool no_sgs = c.cm1setup == 0, have_kh = f3.count("khv"), have_tau = f3.count("t13") && f3.at("t13").a.ub(2) >= nk + 1;
  const std::vector<double> none(size_t(nk + 1), 0.0);
  auto stress = [&](const char* t13, int di, int dj) -> std::vector<double> {
    if (no_sgs) return none;
    if (!have_tau) return {};
    const auto t = f3.at(t13).a;
    return unpack(level_sums<1>(d, 1, nk + 1, KOKKOS_LAMBDA(int i, int j, int k, double* r) {
      r[0] -= t(i, j, k)/(0.5_r*(rf(i, j, k)+rf(i - di, j - dj, k)));
    }), 0);
  };
  // -khv dx/dz, and the surface flux at level 1
  auto diffusive = [&](const FArray3& x, double surface) -> std::vector<double> {
    if (no_sgs) return none;
    if (!have_kh) return {};
    const auto khv = f3.at("khv").a;
    auto v = at_w(unpack(level_sums<1>(d, 2, nk, KOKKOS_LAMBDA(int i, int j, int k, double* r) {
      r[0] -= khv(i, j, k)*(x(i, j, k)-x(i, j, k - 1))*rdz*mf(k);
    }), 0), 0.0);
    v[0] = surface;
    return v;
  };
  const bool fluxes = f2.count("thflux") && f2.count("qvflux");
  double sfc_th = 0, sfc_q = 0, sfc_thv = 0;
  if (fluxes) {
    const auto fth = f2.at("thflux"), fq = f2.at("qvflux");
    const auto r = domain_sums<3>(d, 1, 1, KOKKOS_LAMBDA(int i, int j, int, double* t) {
      t[0] += fth(i, j); t[1] += fq(i, j);
      t[2] += (1.0_r+K.repsm1*qv(i, j, 1))*fth(i, j)+K.repsm1*theta(i, j, 1)*fq(i, j);
    });
    sfc_th = r.v[0] / points; sfc_q = r.v[1] / points; sfc_thv = r.v[2] / points;
  }
  const double eps18 = phys::epsilon;
  flux_of("uf", "u", "m^2/s^2", ua, scheme_v, 100.0 * eps18, false, 1, 0, stress("t13", 1, 0));
  flux_of("vf", "v", "m^2/s^2", va, scheme_v, 100.0 * eps18, false, 0, 1, stress("t23", 0, 1));
  {
    // derived scalars need a 3-d array (with ghost levels): one at a time
    const FArray3 x("output_scalar", {1, 1, 0}, {d.ni, d.nj, nk + 1});
    auto fill = [&](const auto& f) { fill_levels(d, x, 1, nk, f); };
    fill(KOKKOS_LAMBDA(int i, int j, int k) { return (th0(k)-phys::th0r)+tha(i, j, k); });
    flux_of("thf", "theta", "K m/s", x, scheme_s, 10.0 * eps18, false, 0, 0, diffusive(x, sfc_th));
    fill(theta_v);
    flux_of("thvf", "theta-v", "K m/s", x, scheme_s, 10.0 * eps18, false, 0, 0, diffusive(x, sfc_thv));
    fill(theta_l);
    flux_of("thlf", "theta-l", "K m/s", x, scheme_s, 10.0 * eps18, false, 0, 0, diffusive(x, sfc_th));
    flux_of("qvf", "qv", "kg/kg m/s", qv, scheme_s, 0.01 * eps18, false, 0, 0, diffusive(qv, sfc_q));
    fill(liquid);
    flux_of("qlf", "ql", "kg/kg m/s", x, scheme_s, 0.01 * eps18, true, 0, 0, diffusive(x, 0.0));
    fill(KOKKOS_LAMBDA(int i, int j, int k) { return qv(i, j, k)+liquid(i, j, k); });
    flux_of("qtf", "qv+ql (no ice)", "kg/kg m/s", x, scheme_s, 0.01 * eps18, true, 0, 0, diffusive(x, sfc_q));
  }

  // ---- resolved turbulence energy, extremes by level --------------------
  // At the time of the output, like the variances above.  CM1 uses the mean of
  // the velocities before and after the last step here (udiag(nutk), solve3.F).
  std::vector<double> rs, rw(size_t(nk + 1), double(missing_value));
  {
    const auto uu = unpack(a, UU1), vv = unpack(a, VV1), ww = at_w(unpack(b, XWW), 0.0);
    for (int k = 0; k < nk; ++k) rs.push_back(0.5 * (uu[size_t(k)] + vv[size_t(k)] + 0.5 * (ww[size_t(k)] + ww[size_t(k + 1)])));
    for (int k = 1; k < nk; ++k)
      rw[size_t(k)] = 0.5 * (0.5 * (uu[size_t(k - 1)] + uu[size_t(k)]) + 0.5 * (vv[size_t(k - 1)] + vv[size_t(k)]) + ww[size_t(k)]);
  }
  column("tke_res_zh", "resolved tke, at scalar levels (<w-prime^2> averaged from w levels)", "m^2/s^2", S, rs);
  column("tke_res_zf", "resolved tke, at w levels (<u-prime^2>, <v-prime^2> averaged from scalar levels)", "m^2/s^2", W, rw);
  base("wprof", "large-scale vertical velocity profile", "m/s", fc.wprof, W);
  {
    std::vector<double> wmax, wmin, smax, smin, zmax, zmin;
    auto levels = [&](int k2, const auto& f, std::vector<double>& hi, std::vector<double>& lo) {
      for (const Extremes& e : local_level_extremes(d, 1, k2, f)) { hi.push_back(e.max); lo.push_back(-e.min); }
    };
    const auto speed = KOKKOS_LAMBDA(int i, int j, int k) {
      const Real u = umove+0.5_r*(ua(i, j, k)+ua(i + 1, j, k)), v = vmove+0.5_r*(va(i, j, k)+va(i, j + 1, k));
      return Kokkos::sqrt(u*u+v*v);
    };
    const auto vorticity = KOKKOS_LAMBDA(int i, int j, int k) { return (va(i, j, k)-va(i - 1, j, k))*rdx-(ua(i, j, k)-ua(i, j - 1, k))*rdy; };
    levels(nk + 1, wa, wmax, wmin);
    levels(nk, speed, smax, smin);
    levels(nk, vorticity, zmax, zmin);
    for (auto* v : {&wmax, &wmin, &smax, &smin, &zmax, &zmin}) max_over_ranks(d, v->data(), int(v->size()));
    for (auto* v : {&wmin, &smin, &zmin}) for (double& x : *v) x = 0.0-x;
    column("wmax", "maximum vertical velocity at each level", "m/s", W, wmax);
    column("wmin", "minimum vertical velocity at each level", "m/s", W, wmin);
    const double area = double(c.dx) * c.dy * points;
    auto up = unpack(s, MFU), down = unpack(s, MFD);
    for (double& x : up) x *= area;
    for (double& x : down) x *= area;
    column("tmfu", "upward dry-air mass flux, domain sum at each level", "kg/s", S, up);
    column("tmfd", "downward dry-air mass flux, domain sum at each level", "kg/s", S, down);
    column("wspmax", "maximum ground-relative horizontal wind speed at each level", "m/s", S, smax);
    column("wspmin", "minimum ground-relative horizontal wind speed at each level", "m/s", S, smin);
    column("zetamax", "maximum vertical vorticity", "1/s", S, zmax);
    column("zetamin", "minimum vertical vorticity", "1/s", S, zmin);
  }
  if (c.use_sgs()) {
    const auto rf0 = g.rf0.to_host(), rmf = g.rmf.to_host();
    double is = 0, ir = 0;
    for (int k = 2; k <= nk; ++k) {
      const double mass = double(rf0(k)) * c.dz * rmf(k);
      if (tke) is += mass * stke[size_t(k - 1)];
      ir += mass * rw[size_t(k - 1)];
    }
    if (tke) scalar("int_tke_sgs", "vertically integrated subgrid tke", "kg/s^2", is);
    scalar("int_tke_res", "vertically integrated resolved tke", "kg/s^2", ir);
    if (tke) scalar("int_tke_tot", "vertically integrated total tke", "kg/s^2", is + ir);
  }
  for (const auto& p : m.processes())
    if (const auto* t = dynamic_cast<const TimeVaryingForcing*>(p.get()); t && c.lsnudge_tv) {
      const struct { const char *name, *what, *units; } x[] = {{"th", "th", "K"}, {"qv", "qv", "kg/kg"}, {"u", "u (ground-relative)", "m/s"}, {"v", "v (ground-relative)", "m/s"}};
      const auto put = [&](const std::string& n, const std::string& l, const std::string& unit, const auto& v) { column(n, l, unit, S, std::vector<double>(v.begin(), v.end())); };
      for (int q = 0; q < 4; ++q) put(std::string(x[q].name) + "b_ntv", std::string(x[q].name) + " budget: nudging (lsnudge_tv)", std::string(x[q].units) + "/s", t->tendency(q));
      for (int q = 0; q < 4; ++q) put(std::string("ntv_tgt_") + x[q].name, std::string("nudging target of ") + x[q].what, x[q].units, t->target(q));
      for (int q = 0; q < 4; ++q) put(std::string("ntv_rate_") + x[q].name, std::string("nudging rate w/tau of ") + x[q].name, "1/s", t->rate(q));
    }
  if (auto* b = m.budget()) for (auto& x : b->profiles(m)) out.push_back(std::move(x));
  return out;
}

} // namespace cm1k
