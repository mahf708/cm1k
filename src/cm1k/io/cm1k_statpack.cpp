// The variables of cm1out_stats.nc (statpack.F and the routines it calls in
// misclibs.F). Sums are in double whatever the precision of the model.

#include "io/cm1k_output.hpp"
#include "io/cm1k_output_impl.hpp"
#include "driver/cm1k_budget.hpp"
#include "share/cm1k_libm.hpp"
#include "share/cm1k_saturation.hpp"

namespace cm1k {

namespace {
std::string species_name(const std::string& q) {
  static const std::map<std::string, std::string> names{
      {"qv", "water vapor mixing ratio"}, {"qc", "cloud water mixing ratio"}, {"ql", "liquid water mixing ratio"}, {"qr", "rain water mixing ratio"}, {"qi", "cloud ice mixing ratio"},
      {"qs", "snow mixing ratio"}, {"qg", "graupel/hail mixing ratio"}, {"nci", "cloud ice number concentration"}, {"ncs", "snow number concentration"},
      {"ncr", "rain number concentration"}, {"ncg", "graupel/hail number concentration"}};
  const auto it = names.find(q);
  return it == names.end() ? q : it->second;
}
} // namespace

SeriesList statistics(Model& m, const Namelist& nl) {
  SeriesList out;
  auto add = [&](const std::string& n, const std::string& l, const std::string& u, double v, const std::string& former = "") {
    out.push_back({n, l, u, Series::Scalar, {v}, former});
  };
  auto on = [&](const char* sw) { return nl.geti(sw, 1) == 1; };
  const Config& c = m.config();
  const Decomp& d = m.decomp();
  const Grid& g = m.grid();
  const State& st = m.state();
  const Constants K = m.constants();
  const auto& f3 = m.fields().f3;
  const auto& f2 = m.fields().f2;
  const int nk = c.nz;
  const bool moist = nl.geti("imoist", 1) == 1, ice = c.nqs2 >= c.nqs1 && c.nqs1 > 0;
  const auto zh = g.zh.to_host(), zf = g.zf.to_host();
  const auto ua = st.ua, va = st.va, wa = st.wa, ppi = st.ppi, tha = st.tha, prs = st.prs, rho = st.rho;
  const auto th0 = g.th0, pi0 = g.pi0, rho0 = g.rho0, mh = g.mh, mf = g.mf, rmh = g.rmh, zhd = g.zh;
  const Real rdx = g.rdx, rdy = g.rdy, rdz = g.rdz, umove = c.umove, vmove = c.vmove;
  const double dt = m.dt();

  // name of the maximum and the minimum, what it is, units, field, levels
  auto both = [&](const std::string& hi, const std::string& lo, const std::string& what, const std::string& units, int k1, int k2, const auto& f,
                  const std::string& former_hi = "", const std::string& former_lo = "") {
    const Extremes e = extremes_of(d, k1, k2, f);
    add(hi, "max " + what, units, e.max, former_hi);
    add(lo, "min " + what, units, e.min, former_lo);
    return e;
  };

  add("mtime", "model time since beginning of simulation", "s", m.mtime());
  // with adaptive time steps, the Fortran writes averages since the last statistics output
  const bool adaptive = m.config().adapt_dt == 1;
  if (adaptive) add("dt", "average timestep dt", "s", m.time().mean_dt());
  if (on("stat_w")) {
    const Extremes e = both("wmax", "wmin", "vertical velocity", "m/s", 1, nk + 1, wa);
    add("zwmax", "z AGL of max vertical velocity", "m", zf(e.kmax));
    add("zwmin", "z AGL of min vertical velocity", "m", zf(e.kmin));
  }
  if (on("stat_u")) {
    both("umax", "umin", "u velocity (grid-relative)", "m/s", 1, nk, ua);
    both("sumax", "sumin", "u at lowest level (grid-relative)", "m/s", 1, 1, ua);
  }
  if (on("stat_v")) {
    both("vmax", "vmin", "v velocity (grid-relative)", "m/s", 1, nk, va);
    both("svmax", "svmin", "v at lowest level (grid-relative)", "m/s", 1, 1, va);
  }
  if (on("stat_pipert")) both("ppimax", "ppimin", "Exner function perturbation", "nondimensional", 1, nk, ppi);
  if (on("stat_prspert")) {
    const Real cpdrd = K.cpdrd;
    both("ppmax", "ppmin", "pressure perturbation", "Pa", 1, nk,
         KOKKOS_LAMBDA(int i, int j, int k) { return prs(i, j, k)-phys::p00*libm::pow(pi0(k), cpdrd); });
  }
  if (on("stat_thpert")) {
    both("thpmax", "thpmin", "potential temperature perturbation", "K", 1, nk, tha);
    both("sthpmax", "sthpmin", "theta perturbation at lowest level", "K", 1, 1, tha);
  }
  if (moist && on("stat_q")) {
    for (int n = 1; n <= c.numq; ++n) {
      const std::string q = c.qname[size_t(n - 1)];
      both("max" + q, "min" + q, species_name(q), q[0] == 'n' ? "1/kg" : "kg/kg", 1, nk, species(st.qa, n));
    }
    if (f2.count("prate")) {
      const Extremes e = extremes_of(d, 1, 1, as_level(f2.at("prate")));
      add("pratemax", "maximum surface precipitation rate", "kg/m^2/s", e.max);
      add("pratemin", "minimum surface precipitation rate", "kg/m^2/s", e.min);
    }
  }
  if (on("stat_tke") && c.use_tke())
    both("tke_sgs_max", "tke_sgs_min", "subgrid turbulence kinetic energy", "m^2/s^2", 1, nk + 1, st.tkea, "tkemax", "tkemin");
  const struct { const char *sw, *field, *what; } km[] = {{"stat_km", "kmh", "horizontal eddy viscosity, momentum"}, {"stat_km", "kmv", "vertical eddy viscosity, momentum"},
      {"stat_kh", "khh", "horizontal eddy diffusivity, scalars"}, {"stat_kh", "khv", "vertical eddy diffusivity, scalars"}};
  for (const auto& x : km)
    if (on(x.sw) && f3.count(x.field)) both(x.field + std::string("max"), x.field + std::string("min"), x.what, "m^2/s", 1, nk + 1, f3.at(x.field).a);
  if (on("stat_div"))
    both("divmax", "divmin", "3-D divergence", "1/s", 1, nk, KOKKOS_LAMBDA(int i, int j, int k) {
      return 0.5_r*((rho0(k)+rho0(k))*ua(i + 1, j, k)-(rho0(k)+rho0(k))*ua(i, j, k))*rdx
            +0.5_r*((rho0(k)+rho0(k))*va(i, j + 1, k)-(rho0(k)+rho0(k))*va(i, j, k))*rdy
            +0.5_r*((rho0(k)+rho0(k + 1))*wa(i, j, k + 1)-(rho0(k)+rho0(k - 1))*wa(i, j, k))*rdz*mh(k);
    });

  const auto qv = species(st.qa, c.nqv);
  const auto temperature = KOKKOS_LAMBDA(int i, int j, int k) { return (th0(k)+tha(i, j, k))*(pi0(k)+ppi(i, j, k)); };
  if (moist) {
    const Real eps = K.eps, reps = K.reps;
    const auto rh = KOKKOS_LAMBDA(int i, int j, int k) {
      const Real qvs = rslf(prs(i, j, k), temperature(i, j, k), eps);
      return qv(i, j, k)*(1.0_r+qvs*reps)/(qvs*(1.0_r+qv(i, j, k)*reps));
    };
    if (on("stat_rh")) both("rhmax", "rhmin", "relative humidity wrt liquid", "nondimensional", 1, nk, rh);
    if (ice && on("stat_rhi"))
      both("rhimax", "rhimin", "relative humidity wrt ice", "nondimensional", 1, nk, KOKKOS_LAMBDA(int i, int j, int k) {
        const Real qvs = rsif(prs(i, j, k), temperature(i, j, k), eps);
        return qv(i, j, k)*(1.0_r+qvs*reps)/(qvs*(1.0_r+qv(i, j, k)*reps));
      });
    if (on("stat_the")) {
      int top = 1;   // below 10 km
      while (top < nk && zh(top + 1) <= 10000.0_r) ++top;
      const auto the = KOKKOS_LAMBDA(int i, int j, int k) {   // Bryan (2008)
        // centred advection can leave vapour a little below 0: a power of it would be NaN
        const Real tx = temperature(i, j, k), q = Kokkos::fmax(0.0_r, qv(i, j, k));
        return tx*libm::pow(phys::p00*(1.0_r+q*K.reps)/prs(i, j, k), K.rd/K.cp)*libm::pow(Kokkos::fmax(0.0_r, rh(i, j, k)), -q*K.rv/K.cp)
                 *libm::exp(2.555e6_r*q/(K.cp*tx));
      };
      const Extremes e = extremes_of(d, 1, top, the), s = extremes_of(d, 1, 1, the);
      add("themax", "max theta-e below 10 km", "K", e.max); add("themin", "min theta-e below 10 km", "K", e.min);
      add("sthemax", "max theta-e at lowest model level", "K", s.max); add("sthemin", "min theta-e at lowest model level", "K", s.min);
    }
    if (on("stat_cloud")) {
      double top = 0, base = 0;
      if (c.nqc > 0) {   // where cloud water + ice reaches 1e-6 (constants.F, clwsat)
        const auto qc = species(st.qa, c.nqc);
        int nqi = 0;
        for (int n = 1; n <= c.numq; ++n) if (c.qname[size_t(n - 1)] == "qi") nqi = n;
        const auto qi = nqi ? species(st.qa, nqi) : qc;
        const int with_ice = nqi > 0, none = nk + 1;
        const Extremes e = extremes_of(d, 1, nk, KOKKOS_LAMBDA(int i, int j, int k) {
          const Real q = 0.0_r+qc(i, j, k)+(with_ice ? qi(i, j, k) : 0.0_r);
          return q >= 1.0e-6_r ? Real(k) : -1.0_r;
        });
        const Extremes b = extremes_of(d, 1, nk, KOKKOS_LAMBDA(int i, int j, int k) {
          const Real q = 0.0_r+qc(i, j, k)+(with_ice ? qi(i, j, k) : 0.0_r);
          return q >= 1.0e-6_r ? Real(k) : Real(none);
        });
        if (e.max >= 1) { top = zh(int(e.max)); base = zh(int(b.min)); }
      }
      add("qctop", "max cloud top height", "m", top);
      add("qcbot", "min cloud base height", "m", base);
    }
  }
  if (on("stat_sfcprs")) {
    both("sprsmax", "sprsmin", "pressure at lowest level", "Pa", 1, 1, prs);
    const Real a = g.cgs1, b = g.cgs2, e = g.cgs3;
    both("psfcmax", "psfcmin", "surface pressure", "Pa", 1, 1, KOKKOS_LAMBDA(int i, int j, int) { return a*prs(i, j, 1)+b*prs(i, j, 2)+e*prs(i, j, 3); });
  }
  if (on("stat_wsp")) {
    const auto wsp = KOKKOS_LAMBDA(int i, int j, int k) {
      const Real u = umove+0.5_r*(ua(i, j, k)+ua(i + 1, j, k)), v = vmove+0.5_r*(va(i, j, k)+va(i, j + 1, k));
      return Kokkos::sqrt(u*u+v*v);
    };
    const Extremes e = both("wspmax", "wspmin", "ground-relative wind speed", "m/s", 1, nk, wsp);
    add("zwspmax", "z AGL of max ground-relative wind speed", "m", zh(e.kmax));
    add("zwspmin", "z AGL of min ground-relative wind speed", "m", zh(e.kmin));
    both("swspmax", "swspmin", "ground-relative wind at lowest level", "m/s", 1, 1, wsp);
    if (c.bbc == 3 && f2.count("u10")) {
      const auto u10 = f2.at("u10"), v10 = f2.at("v10");
      both("wsp10max", "wsp10min", "10 m wind speed (ground-relative)", "m/s", 1, 1,
           KOKKOS_LAMBDA(int i, int j, int) { return Kokkos::sqrt(u10(i, j)*u10(i, j)+v10(i, j)*v10(i, j)); });
    }
  }
  if (c.bbc == 3 && f2.count("hpbl")) both("hpblmax", "hpblmin", "diagnosed PBL depth", "m", 1, 1, as_level(f2.at("hpbl")));
  if (on("stat_cfl")) {
    add("cflmax", "max Courant number", "nondimensional", adaptive ? m.time().mean_cfl() : double(m.dyn().courant(m.dt())));
    if (f3.count("khh")) {
      const double h = dt * std::max(double(rdx) * rdx, double(rdy) * rdy), v = dt * double(rdz) * rdz;
      const auto khv = f3.at("khv").a;
      add("kshmax", "max horizontal K stability factor", "nondimensional", h * extremes_of(d, 2, nk, f3.at("khh").a).max);
      add("ksvmax", "max vertical K stability factor", "nondimensional",
          v * extremes_of(d, 2, nk, KOKKOS_LAMBDA(int i, int j, int k) { return khv(i, j, k)*mf(k)*mf(k); }).max);
    }
  }
  if (on("stat_vort"))
    for (int km1 = 0; km1 <= 5; ++km1) {
      int k = 1;
      while (km1 > 0 && k <= nk && zh(k) < Real(1000 * km1)) ++k;
      const double v = k > nk ? 0.0 : extremes_of(d, k, k, KOKKOS_LAMBDA(int i, int j, int kk) {
        return (va(i, j, kk)-va(i - 1, j, kk))*rdx-(ua(i, j, kk)-ua(i, j - 1, kk))*rdy;
      }).max;
      add(km1 ? "vort" + std::to_string(km1) + "km" : "vortsfc",
          "max vertical vorticity at " + (km1 ? std::to_string(km1) + " km AGL" : std::string("lowest level")), "1/s", v);
    }

  // integrals
  const double vol = double(c.dx) * c.dy * c.dz, area = double(c.dx) * c.dy;
  auto liquid_ice = [&](bool want_ice) {   // the species to add up, as a device list
    const int a = want_ice ? c.nqs1 : c.nql1, b = want_ice ? c.nqs2 : c.nql2;
    return std::pair<int, int>(a > 0 && moist ? a : 1, a > 0 && moist ? b : 0);
  };
  const auto [l1, l2] = liquid_ice(false);
  const auto [s1, s2] = liquid_ice(true);
  const int lq1 = l1, lq2 = l2, sq1 = s1, sq2 = s2, wet = moist;
  const auto qa = st.qa;
  const double cv = K.cv, cvv = K.cvv, grav = K.g, cpl = K.cpl, cpi = K.cpi, lv1 = K.lv1, ls1 = K.ls1;
  const auto s = domain_sums<11>(d, 1, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) {
    const double r = double(rho(i, j, k))*rmh(k);
    double ql = 0, qi = 0;
    for (int n = lq1; n <= lq2; ++n) ql += qa(i, j, k, n);
    for (int n = sq1; n <= sq2; ++n) qi += qa(i, j, k, n);
    const double q = wet ? double(qv(i, j, k)) : 0.0, qt = q+ql+qi;
    auto sq = [](double x) { return x*x; };
    const double T = (double(th0(k))+double(tha(i, j, k)))*(double(pi0(k))+double(ppi(i, j, k)));
    t[0] += r;
    t[1] += r*qt;
    t[2] += r*(1.0+qt)*0.25*(sq(ua(i, j, k))+sq(ua(i + 1, j, k))+sq(va(i, j, k))+sq(va(i, j + 1, k))+sq(wa(i, j, k))+sq(wa(i, j, k + 1)));
    t[3] += r*(cv+cvv*q)*T;
    t[4] += r*(1.0+qt)*grav*zhd(k);
    t[5] += r*ql*(cpl*T-lv1)+r*qi*(cpi*T-ls1);
    t[6] += r*(1.0+qt)*(umove+0.5*(double(ua(i, j, k))+double(ua(i + 1, j, k))));
    t[7] += r*(1.0+qt)*(vmove+0.5*(double(va(i, j, k))+double(va(i, j + 1, k))));
    const double w = 0.5*(double(wa(i, j, k))+double(wa(i, j, k + 1))), mass_flux = rho(i, j, k)*w;
    t[8] += r*(1.0+qt)*w;
    t[9] += mass_flux > 0 ? mass_flux : 0.0;
    t[10] += mass_flux < 0 ? mass_flux : 0.0;
  });
  if (on("stat_tmass")) add("tmass", "total mass of dry air", "kg", s.v[0] * vol);
  if (moist && on("stat_tmois")) add("tmois", "total mass of moisture", "kg", s.v[1] * vol);
  if (moist && on("stat_qmass"))
    for (int n = 1; n <= c.numq; ++n)
      if (n == c.nqv || (n >= c.nql1 && n <= c.nql2) || (n >= c.nqs1 && n <= c.nqs2 && ice)) {
        const auto q = species(st.qa, n);
        const auto x = domain_sums<1>(d, 1, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) { t[0] += double(rho(i, j, k))*q(i, j, k)*rmh(k); });
        add("mass" + c.qname[size_t(n - 1)], "total mass of " + c.qname[size_t(n - 1)], "kg", x.v[0] * vol);
      }
  if (on("stat_tenerg")) {
    add("ek", "total kinetic energy", "kg m^2/s^2", s.v[2] * vol);
    add("ei", "total internal energy", "kg m^2/s^2", s.v[3] * vol);
    add("ep", "total potential energy", "kg m^2/s^2", s.v[4] * vol);
    add("le", "total latent energy", "kg m^2/s^2", s.v[5] * vol);
    add("et", "total energy", "kg m^2/s^2", (s.v[2] + s.v[3] + s.v[4] + s.v[5]) * vol);
  }
  if (on("stat_mo")) {
    add("tmu", "total E-W momentum", "kg m/s", s.v[6] * vol);
    add("tmv", "total N-S momentum", "kg m/s", s.v[7] * vol);
    add("tmw", "total vertical momentum", "kg m/s", s.v[8] * vol);
  }
  if (on("stat_tmf")) {
    add("tmfu", "upward dry-air mass flux, all levels", "kg/s", s.v[9] * area);
    add("tmfd", "downward dry-air mass flux, all levels", "kg/s", s.v[10] * area);
  }
  // not in CM1: the relative change of the dry mass since t = 0, or against the mass that do_ps_tv asks for
  add("dry_mass_error", m.config().ps_tv ? "dry mass over the mass that fits ps_tv.dat, minus 1 (cm1k)" : "dry mass over dry mass at t = 0, minus 1 (cm1k)", "nondimensional", m.dyn().dry_mass() / m.dyn().mass1() - 1.0);
  if (m.config().fix_water_mass) add("water_removed", "water made by the dynamics and taken out of the vapour since t = 0 (cm1k, fix_water_mass)", "kg/m2", m.dyn().water_removed());
  if (m.config().ps_tv) {      // the mass that left, with its vapour and energy, belongs in every budget of the column
    const auto& c = m.config();
    add("dry_mass", "dry mass per area, moved by do_ps_tv (cm1k)", "kg/m2", m.dyn().dry_mass()*double(c.dz)/(double(c.nx)*double(c.ny)));
    add("psfc_mean", "domain mean of the surface pressure (cm1k)", "Pa", m.dyn().mean_surface_pressure());
  }
  if (const auto* b = m.budget()) for (auto& x : b->totals(m)) out.push_back(std::move(x));
  return out;
}

} // namespace cm1k
