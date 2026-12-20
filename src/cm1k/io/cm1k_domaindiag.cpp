// The variables of cm1out_diag.nc (domaindiag.F): horizontal means, cloud
// statistics, moments and vertical fluxes. Names and definitions are CM1's.
// Sums are in double whatever the precision of the model.

#include "io/cm1k_output.hpp"
#include "io/cm1k_output_impl.hpp"
#include "dynamics/cm1k_flux.hpp"
#include "share/cm1k_saturation.hpp"

namespace cm1k {

namespace {

// Vertical interpolation of a(i,j,:) to w level k (2..nk) as the advection
// scheme does it: `up` upwind (WENO5 or 5th order), returned with its 6th-order
// centred counterpart (interp_routines.F). lin is the linear interpolation.
KOKKOS_INLINE_FUNCTION Real centred6(const FArray3& a, int i, int j, int k, int nk, Real lin) {
  if (k >= 4 && k <= nk - 2)
    return (37.0_r/60.0_r)*(a(i, j, k)+a(i, j, k - 1))+(-8.0_r/60.0_r)*(a(i, j, k + 1)+a(i, j, k - 2))+(1.0_r/60.0_r)*(a(i, j, k + 2)+a(i, j, k - 3));
  if (k == 3 || k == nk - 1) return (7.0_r/12.0_r)*(a(i, j, k)+a(i, j, k - 1))+(-1.0_r/12.0_r)*(a(i, j, k + 1)+a(i, j, k - 2));
  return lin;
}
KOKKOS_INLINE_FUNCTION Real upwind(bool weno, Real w, const FArray3& a, int i, int j, int k, int nk, Real lin, double weps, bool skip_zero) {
  const Real one = w >= 0.0_r ? 1.0_r : -1.0_r;
  const flux::Line l{a, i, j, k - 1, 0, 0, 1};
  return one*(weno ? flux::vface_weno5(one, l, k - 1, 1, nk, one*lin, weps, skip_zero) : flux::vface_flx5(one, l, k - 1, 1, nk, one*lin));
}

// x = f at all points of levels k1..k2
template <typename F> void fill_levels(const Decomp& d, const FArray3& x, int k1, int k2, const F& f) {
  Kokkos::parallel_for("output_scalar", box3(1, d.ni, 1, d.nj, k1, k2), KOKKOS_LAMBDA(int i, int j, int k) { x(i, j, k) = f(i, j, k); });
}

} // namespace

SeriesList domain_diagnostics(Model& m) {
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
  const bool weno_s = c.advwenos >= 1, weno_v = c.advwenov >= 1;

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
  auto mean2 = [&](const FArray2& a) {
    return domain_sums<1>(d, 1, 1, KOKKOS_LAMBDA(int i, int j, int, double* t) { t[0] += a(i, j); }).v[0] / points;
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
  const int nqc = number("qc"), nqr = number("qr"), nqi = number("qi"), nqs = number("qs"), nqg = number("qg");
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
      const Real e = 0.01_r*p*q/(K.eps+q);
      tlcl = 55.0_r+2840.0_r/(3.5_r*Kokkos::log(tk)-Kokkos::log(1.0e-20_r+e)-4.805_r);
    }
    t[THE] += tk*Kokkos::pow(phys::p00/p, 0.2854_r*(1.0_r-0.28_r*q))*Kokkos::exp(((3376.0_r/tlcl)-2.54_r)*q*(1.0_r+0.81_r*q));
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
    qcrit.push_back(Kokkos::fmin(1.0e-5_r, 0.01_r*rslf(p, t*Kokkos::pow(p*phys::rp00, K.rovcp), K.eps)));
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
      {"prate", "prate", "sfc precip. rate, last time step only (ptype=2,4: last fallout species only)", "kg/m^2/s", ""}};
  for (const auto& x : surface) if (f2.count(x.field)) scalar(x.name, x.long_name, x.units, mean2(f2.at(x.field)), x.former);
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
      {"qv", "water vapor mixing ratio"}, {"qc", "cloud water mixing ratio"}, {"qr", "rain water mixing ratio"}, {"qi", "cloud ice mixing ratio"},
      {"qs", "snow mixing ratio"}, {"qg", "graupel/hail mixing ratio"}, {"nci", "cloud ice number concentration"}, {"ncs", "snow number concentration"},
      {"ncr", "rain number concentration"}, {"ncg", "graupel/hail number concentration"}};
  for (int n = 1; n <= c.numq; ++n) {
    const std::string q = c.qname[size_t(n - 1)];
    column(q, names.count(q) ? names.at(q) : q, q[0] == 'n' ? "1/kg" : "kg/kg", S, n == c.nqv ? qvavg : mean3(species(qa, n), 1, nk));
  }
  column("qliq", "liquid water mixing ratio", "kg/kg", S, qlavg);
  column("qice", "ice mixing ratio (all ice species)", "kg/kg", S, qiavg);
  column("qt", "total water mixing ratio", "kg/kg", S, qtavg);
  column("qcrit", "cloud threshold mixing ratio: min(1e-5, 1% of saturation over liquid)", "kg/kg", S, qcrit);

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
    for (int k = 1; k <= nk; ++k) {
      double x = 0;
      Kokkos::parallel_reduce("qcmax", box2(1, d.ni, 1, d.nj), KOKKOS_LAMBDA(int i, int j, double& r) { if (qc(i, j, k) > r) r = qc(i, j, k); }, Kokkos::Max<double>(x));
      qcmax.push_back(std::max(0.0, x));
    }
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
  auto flux_of = [&](const std::string& name, const char* what, const char* units, const FArray3& x, bool weno, double weps, bool skip_zero, int di, int dj,
                     const std::vector<double>& subgrid) {
    const auto r = level_sums<4>(d, 2, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) {
      const Real w = di+dj ? 0.5_r*(wa(i, j, k)+wa(i - di, j - dj, k)) : wa(i, j, k);
      const Real lin = c1(k)*x(i, j, k - 1)+c2(k)*x(i, j, k);
      const Real up = upwind(weno, w, x, i, j, k, nk, lin, weps, skip_zero), mid = centred6(x, i, j, k, nk, lin);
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
  flux_of("uf", "u", "m^2/s^2", ua, weno_v, 100.0 * eps18, false, 1, 0, stress("t13", 1, 0));
  flux_of("vf", "v", "m^2/s^2", va, weno_v, 100.0 * eps18, false, 0, 1, stress("t23", 0, 1));
  {
    // derived scalars need a 3-d array (with ghost levels): one at a time
    const FArray3 x("output_scalar", {1, 1, 0}, {d.ni, d.nj, nk + 1});
    auto fill = [&](const auto& f) { fill_levels(d, x, 1, nk, f); };
    fill(KOKKOS_LAMBDA(int i, int j, int k) { return (th0(k)-phys::th0r)+tha(i, j, k); });
    flux_of("thf", "theta", "K m/s", x, weno_s, 10.0 * eps18, false, 0, 0, diffusive(x, sfc_th));
    fill(theta_v);
    flux_of("thvf", "theta-v", "K m/s", x, weno_s, 10.0 * eps18, false, 0, 0, diffusive(x, sfc_thv));
    fill(theta_l);
    flux_of("thlf", "theta-l", "K m/s", x, weno_s, 10.0 * eps18, false, 0, 0, diffusive(x, sfc_th));
    flux_of("qvf", "qv", "kg/kg m/s", qv, weno_s, 0.01 * eps18, false, 0, 0, diffusive(qv, sfc_q));
    fill(liquid);
    flux_of("qlf", "ql", "kg/kg m/s", x, weno_s, 0.01 * eps18, true, 0, 0, diffusive(x, 0.0));
    fill(KOKKOS_LAMBDA(int i, int j, int k) { return qv(i, j, k)+liquid(i, j, k); });
    flux_of("qtf", "qv+ql (no ice)", "kg/kg m/s", x, weno_s, 0.01 * eps18, true, 0, 0, diffusive(x, sfc_q));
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
    auto level = [&](int k, const auto& f, std::vector<double>& hi, std::vector<double>& lo) {
      const Extremes e = local_extremes(d, k, k, f);
      hi.push_back(e.max); lo.push_back(-e.min);
    };
    const auto speed = KOKKOS_LAMBDA(int i, int j, int k) {
      const Real u = umove+0.5_r*(ua(i, j, k)+ua(i + 1, j, k)), v = vmove+0.5_r*(va(i, j, k)+va(i, j + 1, k));
      return Kokkos::sqrt(u*u+v*v);
    };
    const auto vorticity = KOKKOS_LAMBDA(int i, int j, int k) { return (va(i, j, k)-va(i - 1, j, k))*rdx-(ua(i, j, k)-ua(i, j - 1, k))*rdy; };
    for (int k = 1; k <= nk + 1; ++k) level(k, wa, wmax, wmin);
    for (int k = 1; k <= nk; ++k) { level(k, speed, smax, smin); level(k, vorticity, zmax, zmin); }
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
  if (tke) {
    const auto rf0 = g.rf0.to_host(), rmf = g.rmf.to_host();
    double is = 0, ir = 0;
    for (int k = 2; k <= nk; ++k) {
      const double mass = double(rf0(k)) * c.dz * rmf(k);
      is += mass * stke[size_t(k - 1)];
      ir += mass * rw[size_t(k - 1)];
    }
    scalar("int_tke_sgs", "vertically integrated subgrid tke", "kg/s^2", is);
    scalar("int_tke_res", "vertically integrated resolved tke", "kg/s^2", ir);
    scalar("int_tke_tot", "vertically integrated total tke", "kg/s^2", is + ir);
  }
  return out;
}

} // namespace cm1k
