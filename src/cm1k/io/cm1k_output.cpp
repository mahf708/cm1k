#include "io/cm1k_output.hpp"
#include "io/cm1k_cape.hpp"
#include "io/cm1k_output_impl.hpp"
#include "dynamics/cm1k_numdiss.hpp"
#include "share/cm1k_saturation.hpp"

#include <cmath>
#include <algorithm>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <functional>
#include <stdexcept>

namespace cm1k {

namespace {

const char* species_long_name(const std::string& q) {
  static const std::map<std::string, const char*> names{
      {"qv", "water vapor mixing ratio"}, {"qc", "cloud water mixing ratio"}, {"ql", "liquid water mixing ratio"}, {"qr", "rain water mixing ratio"},
      {"qi", "cloud ice mixing ratio"}, {"qs", "snow mixing ratio"}, {"qg", "graupel/hail mixing ratio"},
      {"nci", "cloud ice number concentration"}, {"ncs", "snow number concentration"}, {"ncr", "rain number concentration"},
      {"ncg", "graupel/hail number concentration"}};
  const auto it = names.find(q);
  return it == names.end() ? "mixing ratio" : it->second;
}
const char* species_units(const std::string& q) { return q[0] == 'n' ? "1/kg" : "kg/kg"; }

// Surface fields: CM1's output name, the model's name, the switch.
struct Surface2 { const char *name, *field, *sw; int level; const char *long_name, *units, *former, *comment; };
const Surface2 surface_fields[] = {
    {"rain", "rain", "output_rain", 1, "sfc precip. accumulated since model start, all species (liq. equiv.; grid frame)", "cm", "",
     "liquid-water depth (1 cm = 10 kg m-2); mean surface precipitation rate between two outputs = 10*(rain(t2)-rain(t1))/(t2-t1) in kg m-2 s-1"},
    {"rain2", "rain2", "output_rain", 1, "translated accum. surface precip, all species", "cm", "", ""},
    {"prate", "prate", "output_rain", 2, "sfc precip. rate, last time step only (ptype=2,4: last fallout species only)", "kg/m^2/s", "", ""},
    {"sws", "sws", "output_sws", 1, "swath (running max) of lowest-level wind speed (ground-rel.)", "m/s", "", ""},
    {"svs", "svs", "output_svs", 1, "swath (running max) of vertical vorticity at lowest level", "1/s", "", ""},
    {"sps", "sps", "output_sps", 1, "swath (running min) of pressure perturbation at lowest level", "Pa", "", ""},
    {"srs", "srs", "output_srs", 1, "swath (running max) of qr at lowest level", "kg/kg", "", ""},
    {"sgs", "sgs", "output_sgs", 1, "swath (running max) of qg at lowest level", "kg/kg", "", ""},
    {"sus", "sus", "output_sus", 1, "swath (running max) of w at 5 km AGL", "m/s", "", ""},
    {"shs", "shs", "output_shs", 1, "swath (running max) of 2-5 km AGL updraft helicity", "m^2/s^2", "", ""},
    {"sws2", "sws2", "output_sws", 1, "translated max horizontal wspd at lowest level (ground-rel.)", "m/s", "", ""},
    {"svs2", "svs2", "output_svs", 1, "translated max vertical vort at lowest model level", "1/s", "", ""},
    {"sps2", "sps2", "output_sps", 1, "translated min pressure perturbation at lowest level", "Pa", "", ""},
    {"srs2", "srs2", "output_srs", 1, "translated max qr at lowest model level", "kg/kg", "", ""},
    {"sgs2", "sgs2", "output_sgs", 1, "translated max qg at lowest model level", "kg/kg", "", ""},
    {"sus2", "sus2", "output_sus", 1, "translated max w at 5 km AGL", "m/s", "", ""},
    {"shs2", "shs2", "output_shs", 1, "translated max integrated updraft helicity", "m^2/s^2", "", ""},
    {"thflux", "thflux", "output_sfcflx", 1, "surface potential temperature flux", "K m/s", "", ""},
    {"qvflux", "qvflux", "output_sfcflx", 1, "surface water vapor mixing ratio flux", "kg/kg m/s", "", ""},
    {"shf", "hfx", "output_sfcflx", 2, "surface sensible heat flux, rho*cpm*thflux", "W/m^2", "hfx", ""},
    {"lhf", "qfx", "output_sfcflx", 2, "surface latent heat flux, rho*Lv(tsk)*qvflux", "W/m^2", "qfx", ""},
    {"tsk", "tsk", "output_sfcflx", 2, "surface skin temperature (soil/ocean)", "K", "", ""},
    {"cd", "cd", "output_sfcparams", 1, "surface exchange coefficient for momentum at 10 m", "nondimensional", "", ""},
    {"ch", "ch", "output_sfcparams", 1, "surface exchange coefficient for heat at 10 m", "nondimensional", "", ""},
    {"cq", "cq", "output_sfcparams", 1, "surface exchange coefficient for moisture at 10 m", "nondimensional", "", ""},
    {"psfc", "psfc", "output_psfc", 1, "surface pressure", "Pa", "", ""},
    {"cref", "cref", "output_dbz", 1, "composite reflectivity", "dBZ", "", ""},
    {"u10", "u10", "output_sfcdiags", 1, "diagnostic 10 m u wind component (ground-relative)", "m/s", "", ""},
    {"v10", "v10", "output_sfcdiags", 1, "diagnostic 10 m v wind component (ground-relative)", "m/s", "", ""},
    {"s10", "s10", "output_sfcdiags", 2, "diagnostic 10 m wind speed (same frame as u10, v10)", "m/s", "", ""},
    {"t2", "t2", "output_sfcdiags", 1, "diagnostic 2 m temperature", "K", "", ""},
    {"qv2", "q2", "output_sfcdiags", 1, "diagnostic 2 m water vapor mixing ratio", "kg/kg", "q2", ""},
    {"znt", "znt", "output_sfcdiags", 2, "surface roughness length", "m", "", ""},
    {"ust", "ust", "output_sfcdiags", 1, "surface friction velocity (u*)", "m/s", "", ""},
    {"stau", "stau", "output_sfcdiags", 2, "surface kinematic stress magnitude (tau/rho)", "m^2/s^2", "", ""},
    {"hpbl", "hpbl", "output_sfcdiags", 2, "PBL height: z of max d(theta_rho)/dz", "m", "", ""},
    {"zinv", "zinv", "output_sfcdiags", 1, "inversion height: z of max d(theta)/dz below the sponge (-1: at its top)", "m", "", ""},
    {"hmix", "hmix", "output_sfcdiags", 1, "mixed-layer height: theta_v > its mean from 20 m up + 0.2 K (-1: none)", "m", "", ""},
    {"br", "br", "output_sfclayer", 1, "bulk Richardson number in surface layer", "nondimensional", "", ""},
    {"psim", "psim", "output_sfclayer", 1, "integrated stability correction psi_m, lowest level", "nondimensional", "", ""},
    {"psih", "psih", "output_sfclayer", 1, "integrated stability correction psi_h, lowest level", "nondimensional", "", ""},
    {"fm", "fm", "output_sfclayer", 1, "fm (from surface layer: ln(z/z0)-psim)", "nondimensional", "", ""},
    {"fh", "fh", "output_sfclayer", 1, "fh (from surface layer: ln(z/z0t)-psih)", "nondimensional", "", ""},
    {"qvsfc", "qsfc", "output_sfcdiags", 2, "surface water vapor mixing ratio (sfcmodel=7: approximate)", "kg/kg", "qsfc", ""},
    {"wspd", "wspd", "output_sfclayer", 1, "surface-layer wind speed (with gust)", "m/s", "", ""},
    {"lwupt", "lwupt", "output_radten", 1, "longwave flux, upward, top of atmosphere (OLR)", "W/m^2", "", ""},
    {"lwdnt", "lwdnt", "output_radten", 2, "longwave flux, downward, top of atmosphere", "W/m^2", "", ""},
    {"lwupb", "lwupb", "output_radten", 2, "longwave flux, upward, surface", "W/m^2", "", ""},
    {"lwdnb", "lwdnb", "output_radten", 1, "longwave flux, downward, surface", "W/m^2", "", ""},
    {"swupt", "swupt", "output_radten", 1, "shortwave flux, upward, top of atmosphere", "W/m^2", "", ""},
    {"swdnt", "swdnt", "output_radten", 2, "shortwave flux, downward, top of atmosphere", "W/m^2", "", ""},
    {"swupb", "swupb", "output_radten", 2, "shortwave flux, upward, surface", "W/m^2", "", ""},
    {"swdnb", "swdnb", "output_radten", 1, "shortwave flux, downward, surface", "W/m^2", "", ""},
    {"lwcf", "lwcf", "output_radten", 1, "longwave cloud forcing at top of atmosphere", "W/m^2", "", ""},
    {"swcf", "swcf", "output_radten", 2, "shortwave cloud forcing at top of atmosphere", "W/m^2", "", ""},
    {"lwuptc", "lwuptc", "output_radten", 2, "longwave flux, upward, top of atmosphere, clear sky", "W/m^2", "", ""},
    {"lwdntc", "lwdntc", "output_radten", 2, "longwave flux, downward, top of atmosphere, clear sky", "W/m^2", "", ""},
    {"lwupbc", "lwupbc", "output_radten", 2, "longwave flux, upward, surface, clear sky", "W/m^2", "", ""},
    {"lwdnbc", "lwdnbc", "output_radten", 2, "longwave flux, downward, surface, clear sky", "W/m^2", "", ""},
    {"swuptc", "swuptc", "output_radten", 2, "shortwave flux, upward, top of atmosphere, clear sky", "W/m^2", "", ""},
    {"swdntc", "swdntc", "output_radten", 2, "shortwave flux, downward, top of atmosphere, clear sky", "W/m^2", "", ""},
    {"swupbc", "swupbc", "output_radten", 2, "shortwave flux, upward, surface, clear sky", "W/m^2", "", ""},
    {"swdnbc", "swdnbc", "output_radten", 2, "shortwave flux, downward, surface, clear sky", "W/m^2", "", ""}};

// 3-d fields at w levels that other components own.
struct AtW { const char *name, *field, *sw, *long_name, *units, *former; };
const AtW w_fields[] = {{"tke_sgs", "tkea", "output_tke", "subgrid turbulence kinetic energy", "m^2/s^2", "tke"},
                        {"kmh", "kmh", "output_km", "horizontal eddy viscosity for momentum", "m^2/s", ""},
                        {"kmv", "kmv", "output_km", "vertical eddy viscosity for momentum", "m^2/s", ""},
                        {"khh", "khh", "output_kh", "horizontal eddy diffusivity for scalars", "m^2/s", ""},
                        {"khv", "khv", "output_kh", "vertical eddy diffusivity for scalars", "m^2/s", ""},
                        {"dissten", "dissten", "output_dissten", "subgrid tke dissipation rate", "m^2/s^3", ""},
                        {"nm", "nm", "output_nm", "squared Brunt-Vaisala frequency", "1/s^2", ""},
                        {"defv", "defv", "output_def", "part of squared deformation 4(S13^2+S23^2)", "1/s^2", ""},
                        {"defh", "defh", "output_def", "part of squared deformation 2(S11^2+S22^2+S33^2)+4S12^2", "1/s^2", ""},
                        {"epst", "epst", "output_def", "subgrid energy transfer (subgrid stress x strain rate)", "m^2/s^3", ""}};

const char* wind_comment =
    "grid-relative; ground-relative u = u + umove, v = v + vmove (attributes umove, vmove of this file)";

} // namespace

Output::Output(Model& m, const Namelist& nl, const std::string& dir, const OutputOptions& o)
    : m_m(m), m_nl(nl), m_dir(dir), m_o(o), m_band(NcBand::make(m.decomp(), o.files)), m_w(m.decomp(), m_band) {
  if (!NcFile::available()) throw std::runtime_error("cm1k: netCDF output needs a build with PnetCDF");
  m_tapfrq = m.config().tapfrq;
  m_start = m.mtime();
  m_maps_frq = m.config().maps_frq;
  m_maps_done = maps_interval();
#ifdef CM1K_HAVE_MPI
  if (m_o.queue) MPI_Comm_dup(MPI_COMM_SELF, &m_self_io);
#endif
  choose_variables();
  choose_slabs();
}

Output::~Output() {
#ifdef CM1K_HAVE_MPI
  if (std::uncaught_exceptions() > 0) {            // freeing is collective, and the program is about to abort
    if (m_o.queue) m_o.queue->abandon();           // its jobs use this object
    return;
  }
  if (m_o.queue) {                                 // its jobs use this object
    try { m_o.queue->wait(); } catch (const std::exception& e) { std::fprintf(stderr, "cm1k: output in the background failed: %s\n", e.what()); return; }
  }
  if (m_self_io != MPI_COMM_NULL) MPI_Comm_free(&m_self_io);
  if (m_band_io != MPI_COMM_NULL) MPI_Comm_free(&m_band_io);
#endif
  m_band.free();
}

bool Output::at_output_time() const {
  if (!(m_tapfrq > 0)) return m_m.mtime() == 0;
  const double x = m_m.mtime() / m_tapfrq;
  return std::fabs(x - std::round(x)) * m_tapfrq <= 0.1 * m_m.time().last_dt();
}

int Output::snapshot_number() const {
  return 1 + (m_tapfrq > 0 ? int(std::floor((m_m.mtime() + 0.1 * m_m.time().last_dt()) / m_tapfrq)) : 0);
}

int Output::maps_interval() const {
  return m_maps_frq > 0 ? int(std::floor(m_m.mtime() / m_maps_frq + 1.0e-6)) : 0;
}

bool Output::maps_due() const { return m_maps_frq > 0 && maps_interval() > m_maps_done; }

void Output::choose_variables() {
  Model& m = m_m;
  const auto& reg = m.fields();
  auto on = [&](const char* sw, int from = 1) { return m_nl.geti(sw, 0) >= from; };
  auto missing = [&](const std::string& n) { m_missing.push_back(n); };
  const int nk = m.config().nz;
  const bool moist = m_nl.geti("imoist", 1) == 1;

  const bool radiation = m.config().radopt == 2;
  for (const auto& s : surface_fields) {
    const std::string f = s.field, sw = s.sw;
    if (!on(s.sw, s.level) || (!moist && sw == "output_rain") || (!radiation && sw == "output_radten")) continue;
    if (f.back() == '2' && m.config().imove != 1 && (f == "rain2" || f.size() == 4)) continue;      // translated with the ground
    if ((f == "t2" || f == "q2") && m.config().surface.sfcmodel == 5) continue;      // cm1most does not compute them
    if (f == "cref") {
      const auto z = ReflectivityField::of(m);
      if (!z) { missing(s.name); continue; }
      m_vars.push_back({s.name, s.long_name, s.units, Var::D2, [=, this](NcFile& nc, int v) {
        const auto ref = z->melting_levels(m_m.decomp());
        const auto x = *z;
        m_w.put_level(nc, v, 0, KOKKOS_LAMBDA(int i, int j, int) {
          Real most = -1000.0_r;
          for (int k = 1; k <= nk; ++k) most = Kokkos::fmax(most, x(ref, i, j, k));
          return most;
        }, 1);
      }, "", ""});
      continue;
    }
    if (f == "stau" && reg.f3.count("t13")) {   // turb.F, sfcstress
      const auto t13 = reg.f3.at("t13").a, t23 = reg.f3.at("t23").a, rf = m.state().rf;
      m_vars.push_back({s.name, s.long_name, s.units, Var::D2, [=, this](NcFile& nc, int v) {
        m_w.put_level(nc, v, 0, KOKKOS_LAMBDA(int i, int j, int) { return surface_stress(t13, t23, rf, i, j); }, 1);
      }, "", ""});
      continue;
    }
    if ((f == "hfx" || f == "qfx") && SurfaceHeatFluxes::available(reg)) {
      const auto h = SurfaceHeatFluxes::of(m);
      const bool latent = f == "qfx";
      m_vars.push_back({s.name, s.long_name, s.units, Var::D2, [=, this](NcFile& nc, int v) {
        m_w.put_level(nc, v, 0, KOKKOS_LAMBDA(int i, int j, int) { return latent ? h.latent(i, j) : h.sensible(i, j); }, 1);
      }, s.former, ""});
      continue;
    }
    if (f == "zinv" || f == "hmix") {
      const auto h = ColumnHeights::of(m);
      const bool inversion = f == "zinv";
      m_vars.push_back({s.name, s.long_name, s.units, Var::D2, [=, this](NcFile& nc, int v) {
        m_w.put_level(nc, v, 0, KOKKOS_LAMBDA(int i, int j, int) { return inversion ? h.inversion(i, j) : h.mixed_layer(i, j); }, 1);
      }, "", ""});
      continue;
    }
    if (!reg.f2.count(f)) { missing(s.name); continue; }
    const auto a = reg.f2.at(f);
    m_vars.push_back({s.name, s.long_name, s.units, Var::D2, [=, this](NcFile& nc, int v) { m_w.put_level(nc, v, 0, a); }, s.former, s.comment});
  }
  auto scalar = [&](const std::string& name, const std::string& longname, const char* units, auto f, const char* former = "") {
    m_vars.push_back({name, longname, units, Var::S, [=, this](NcFile& nc, int v) { m_w.put(nc, v, 0, f, Stagger::C, 1, nk); }, former, ""});
  };
  const auto& st = m.state();
  const auto& g = m.grid();
  const auto th0 = g.th0, pi0 = g.pi0, rho0 = g.rho0, prs0 = g.prs0, qv0 = g.qv0;
  const auto tha = st.tha, ppi = st.ppi, rho = st.rho, prs = st.prs, ua = st.ua, va = st.va, wa = st.wa;
  if (on("output_th")) scalar("th", "potential temperature", "K", KOKKOS_LAMBDA(int i, int j, int k) { return th0(k)+tha(i, j, k); });
  if (on("output_thpert")) scalar("thpert", "potential temperature perturbation", "K", tha);
  if (on("output_prs")) scalar("prs", "pressure", "Pa", prs);
  if (on("output_prspert")) scalar("prspert", "pressure perturbation", "Pa", KOKKOS_LAMBDA(int i, int j, int k) { return prs(i, j, k)-prs0(k); });
  if (on("output_pi")) scalar("exner", "Exner function (nondimensional pressure)", "nondimensional", KOKKOS_LAMBDA(int i, int j, int k) { return pi0(k)+ppi(i, j, k); });
  if (on("output_pipert")) scalar("exnerpert", "Exner function perturbation", "nondimensional", ppi);
  if (on("output_rho")) scalar("rho", "dry-air density", "kg/m^3", rho);
  if (on("output_rhopert")) scalar("rhopert", "dry-air density perturbation", "kg/m^3", KOKKOS_LAMBDA(int i, int j, int k) { return rho(i, j, k)-rho0(k); });
  if (moist) {
    const auto& c = m.config();
    // column water paths: sums over the species first..last (none if last < first)
    const Real dz = c.dz, eps = m.constants().eps;
    const auto rmh = g.rmh;
    const auto qa = st.qa;
    auto path = [&](const char* name, const char* longname, std::pair<int, int> one, std::pair<int, int> two = {1, 0}) {
      m_vars.push_back({name, longname, "kg/m^2", Var::D2, [=, this](NcFile& nc, int v) {
        m_w.put_level(nc, v, 0, KOKKOS_LAMBDA(int i, int j, int) {
          Real sum = 0;
          for (int k = 1; k <= nk; ++k) {
            Real q = 0;
            for (int n = one.first; n <= one.second; ++n) q = q+qa(i, j, k, n);
            for (int n = two.first; n <= two.second; ++n) q = q+qa(i, j, k, n);
            sum = sum+rho(i, j, k)*q*dz*rmh(k);
          }
          return sum;
        }, 1);
      }, "", ""});
    };
    auto number = [&](const char* q) -> std::pair<int, int> {
      for (int n = 1; n <= c.numq; ++n) if (c.qname[size_t(n - 1)] == q) return {n, n};
      return {1, 0};
    };
    const std::pair<int, int> none{1, 0}, ice = c.nqs1 > 0 ? std::pair<int, int>{c.nqs1, c.nqs2} : none, liquid = c.nql1 > 0 ? std::pair<int, int>{c.nql1, c.nql2} : none;
    const std::pair<int, int> cloud = c.nqc > 0 ? std::pair<int, int>{c.nqc, c.nqc} : none;   // ptype = 6: "ql"
    if (on("output_wpaths")) {
      path("cwp", "cloud water path (qc only)", cloud);
      path("lwp", "liquid water path (qc+qr; differs from CF clwvi)", cloud, number("qr"));
      if (ice.second >= ice.first) path("fwp", "frozen water path (all ice species)", ice);
      if (on("output_wpaths", 2)) path("tcwp", "total condensate water path (all liquid + all ice)", liquid, ice);
      path("pwat", "water vapor path (qv only; CF: prw, precipitable water)", {c.nqv, c.nqv});
      m_vars.push_back({"spwr", "saturated water vapor path wrt liquid (column RH = pwat/spwr)", "kg/m^2", Var::D2, [=, this](NcFile& nc, int v) {
        m_w.put_level(nc, v, 0, KOKKOS_LAMBDA(int i, int j, int) {
          Real sum = 0;
          for (int k = 1; k <= nk; ++k) sum = sum+rho(i, j, k)*rslf(prs(i, j, k), (th0(k)+tha(i, j, k))*(pi0(k)+ppi(i, j, k)), eps)*dz*rmh(k);
          return sum;
        }, 1);
      }, "", ""});
    }
    for (int n = 1; n <= c.numq; ++n) {
      const std::string q = c.qname[size_t(n - 1)];
      // the ice of the Morrison scheme has its own switch
      const bool ice_switch = c.ptype == 5 && ((n >= c.nqs1 && n <= c.nqs2) || q == "nci" || q == "ncs" || q == "ncg");
      if (n == c.nqv ? on("output_qv") : (on("output_q") && (!ice_switch || on("output_q_ice"))) || (n == c.nqc && on("output_qc")))
        scalar(q, species_long_name(q), species_units(q), species(st.qa, n));
      if (n == c.nqv && on("output_qvpert")) {
        const auto qv = species(st.qa, n);
        scalar("qvpert", "water vapor mixing ratio perturbation", "kg/kg", KOKKOS_LAMBDA(int i, int j, int k) { return qv(i, j, k)-qv0(k); });
      }
    }
    if (on("output_dbz", 2)) {
      if (const auto z = ReflectivityField::of(m)) {
        m_vars.push_back({"dbz", "reflectivity", "dBZ", Var::S, [=, this](NcFile& nc, int v) {
          const auto ref = z->melting_levels(m_m.decomp());
          const auto x = *z;
          m_w.put(nc, v, 0, KOKKOS_LAMBDA(int i, int j, int k) { return x(ref, i, j, k); }, Stagger::C, 1, nk);
        }, "", ""});
      } else missing("dbz");
    }
    for (const char* q : {"c", "r", "i", "s", "g"}) {
      const std::string vt = std::string("vt") + q;
      if (!on("output_fallvel")) break;
      if (reg.f3.count(vt)) {      // of the last step; 0 where there is nothing that falls
        const int n = std::string(q) == "c" ? morrison::nqc : std::string(q) == "r" ? morrison::nqr : std::string(q) == "i" ? morrison::nqi : std::string(q) == "s" ? morrison::nqs : morrison::nqg;
        const auto a = reg.f3.at(vt).a, x = species(qa, n);
        scalar(vt, std::string("terminal fall velocity: q") + q, "m/s", KOKKOS_LAMBDA(int i, int j, int k) { return x(i, j, k) > 1.0e-14_r ? a(i, j, k) : 0.0_r; });
      }
      else missing(vt);
    }
  }
  auto map2 = [&](const std::string& name, const std::string& longname, const char* units, auto f) {
    m_vars.push_back({name, longname, units, Var::D2, [=, this](NcFile& nc, int v) { m_w.put_level(nc, v, 0, f, 1); }, "", ""});
  };
  if (const int scheme = m.config().surface.sfcmodel; on("output_sfcdiags") && scheme >= 2) {
    const Real za = g.zh.to_host()(1);
    const auto L = reg.f2.at(scheme == 3 ? "zol" : "mol");       // sfcmodel = 3 keeps theta* in mol
    map2("mol", "Monin-Obukhov length (L)", "m", KOKKOS_LAMBDA(int i, int j, int) {
      if (scheme != 3) return L(i, j);
      const Real rmol = L(i, j)/za;
      return Kokkos::fabs(rmol) <= 1.0e-10_r ? Kokkos::copysign(1.0e10_r, rmol) : 1.0_r/rmol;
    });
  }
  if (const int scheme = m.config().surface.sfcmodel; on("output_sfcdiags", 2) && scheme >= 2) {
    auto stored = [&](const char* name, const char* field, const char* longname, const char* units) {
      if (!reg.f2.count(field)) { missing(name); return; }
      const auto x = reg.f2.at(field);
      map2(name, longname, units, KOKKOS_LAMBDA(int i, int j, int) { return x(i, j); });
    };
    if (scheme != 7) stored("zol", "zol", "z/L (z over Monin-Obukhov length)", "nondimensional");
    if (scheme == 3) stored("tst", "mol", "theta-star (potential temperature scale, similarity theory)", "K");
    if (scheme == 5) missing("tst");
    if (scheme == 3 || scheme == 5) missing("qvst");
    if (scheme == 2 || scheme == 3) { missing("z0t"); missing("z0q"); }
  }
  if (moist && on("output_parcel")) {
    const auto qv = species(st.qa, m.config().nqv);
    const Real s1 = g.cgs1, s2 = g.cgs2, s3 = g.cgs3;
    auto parcel = [&](const char* name, const char* longname, const char* units, int which) {
      map2(name, longname, units, KOKKOS_LAMBDA(int i, int j, int) {
        const auto air = [&](int k, Real& p, Real& t, Real& q) { p = prs(i, j, k); t = (th0(k)+tha(i, j, k))*(pi0(k)+ppi(i, j, k)); q = qv(i, j, k); };
        const auto a = Parcel500::rise(nk + 1, [&](int k, Real& p, Real& t, Real& q) {
          if (k > 1) { air(k - 1, p, t, q); return; }
          Real pp[3], tt[3], qq[3];
          for (int n = 0; n < 3; ++n) air(n + 1, pp[n], tt[n], qq[n]);
          p = s1*pp[0]+s2*pp[1]+s3*pp[2]; t = s1*tt[0]+s2*tt[1]+s3*tt[2]; q = s1*qq[0]+s2*qq[1]+s3*qq[2];
        });
        return which == 0 ? a.cape : which == 1 ? a.cin : which == 2 ? a.lcl : a.lfc;
      });
    };
    if (on("output_parcel", 2)) parcel("cape", "CAPE (500 m mixed-layer parcel)", "J/kg", 0);
    parcel("cin", "CIN (500 m mixed-layer parcel)", "J/kg", 1);
    parcel("lcl", "LCL height AGL (500 m mixed-layer parcel; -1 where none)", "m", 2);
    if (on("output_parcel", 2)) parcel("lfc", "LFC height AGL (500 m mixed-layer parcel; -1 where none)", "m", 3);
  }
  if (on("output_coldpool")) {
    if (moist && m.config().nqc > 0) {
      const auto x = DensityTheta::of(m);
      map2("thv1", "density potential temperature, lowest model level", "K", KOKKOS_LAMBDA(int i, int j, int) { return x.thv(i, j, 1); });
      const auto zf = g.zf;
      m_vars.push_back({"thv_int_cp", "integral of density pot. temperature from the ground to zref_cp", "K m", Var::D2, [=, this](NcFile& nc, int v) {
        const Real zref = Real(m_zref);
        m_w.put_level(nc, v, 0, KOKKOS_LAMBDA(int i, int j, int) {
          Real sum = 0;
          for (int k = 1; k <= nk; ++k) {
            const Real zlo = zf(k)-zf(1), zhi = zf(k + 1)-zf(1);
            if (k > 1 && zlo >= zref) break;
            sum = sum+x.thv(i, j, k)*Kokkos::fmax(0.0_r, Kokkos::fmin(zhi, zref)-zlo);
          }
          return sum;
        }, 1);
      }, "", ""});
    } else { missing("thv1"); missing("thv_int_cp"); }
    if (on("output_coldpool", 2)) { missing("cpc"); missing("cph"); }
  }
  // cm1k's own, not in CM1: maps for pictures and animations, far smaller than the 3-d fields
  if (on("output_maps")) {
    auto map = [&](const std::string& name, const std::string& longname, const char* units, auto f) {
      m_vars.push_back({name, longname, units, Var::D2, [=, this](NcFile& nc, int v) { m_w.put_level(nc, v, 0, f, 1); }, "", ""});
    };
    const auto zh = g.zh, zf = g.zf;
    const int nqv = m.config().nqv;
    map("th1", "potential temperature at the lowest scalar level", "K", KOKKOS_LAMBDA(int i, int j, int) { return th0(1)+tha(i, j, 1); });
    if (moist) {
      const auto qv = species(st.qa, nqv);
      map("qv1", "water vapor mixing ratio at the lowest scalar level", "kg/kg", KOKKOS_LAMBDA(int i, int j, int) { return qv(i, j, 1); });
      const int nqc = m.config().nqc;
      if (nqc > 0) {
        const auto qc = species(st.qa, nqc);
        map("ctop", "top of the highest layer with qc >= 1e-5 kg/kg (0: no cloud)", "m", KOKKOS_LAMBDA(int i, int j, int) {
          for (int k = nk; k >= 1; --k) if (qc(i, j, k) >= 1.0e-5_r) return zf(k + 1)-zf(1);
          return 0.0_r;
        });
        map("cbase", "bottom of the lowest layer with qc >= 1e-5 kg/kg (0: no cloud)", "m", KOKKOS_LAMBDA(int i, int j, int) {
          for (int k = 1; k <= nk; ++k) if (qc(i, j, k) >= 1.0e-5_r) return zf(k)-zf(1);
          return 0.0_r;
        });
      } else { missing("ctop"); missing("cbase"); }
    }
    const auto zfh = g.zf.to_host();
    for (int n = 1; n <= 3; ++n) {
      const std::string key = "map_z" + std::to_string(n);
      const Real z = m_nl.getr(key, 0.0_r);
      if (!(z > 0)) continue;
      int kw = 1;
      for (int k = 2; k <= nk + 1; ++k) if (std::fabs(zfh(k)-zfh(1)-z) < std::fabs(zfh(kw)-zfh(1)-z)) kw = k;
      char where[64];
      std::snprintf(where, sizeof where, "vertical velocity at z = %g m", double(zfh(kw)-zfh(1)));
      map("w_" + key.substr(4), where, "m/s", KOKKOS_LAMBDA(int i, int j, int) { return wa(i, j, kw); });
    }
  }
  if (radiation && on("output_radten")) {
    scalar("swten", "temperature tendency, shortwave radiation", "K/s", reg.f3.at("swten").a);
    scalar("lwten", "temperature tendency, longwave radiation", "K/s", reg.f3.at("lwten").a);
    if (on("output_radten_cldfra")) scalar("cldfra", "cloud fraction from radiation scheme", "nondimensional", reg.f3.at("cldfra").a);
  }
  if (on("output_uinterp"))
    scalar("u_xh", "u interpolated to scalar points (grid-relative)", "m/s",
           KOKKOS_LAMBDA(int i, int j, int k) { return 0.5_r*(ua(i, j, k)+ua(i + 1, j, k)); }, "uinterp");
  if (on("output_vinterp"))
    scalar("v_yh", "v interpolated to scalar points (grid-relative)", "m/s",
           KOKKOS_LAMBDA(int i, int j, int k) { return 0.5_r*(va(i, j, k)+va(i, j + 1, k)); }, "vinterp");
  if (on("output_winterp"))
    scalar("w_zh", "w interpolated to scalar points", "m/s",
           KOKKOS_LAMBDA(int i, int j, int k) { return 0.5_r*(wa(i, j, k)+wa(i, j, k + 1)); }, "winterp");
  if (on("output_u"))
    m_vars.push_back({"u", "u component of velocity (grid-relative)", "m/s", Var::U,
                      [=, this](NcFile& nc, int v) { m_w.put(nc, v, 0, ua, Stagger::U, 1, nk); }, "", wind_comment});
  if (on("output_v"))
    m_vars.push_back({"v", "v component of velocity (grid-relative)", "m/s", Var::V,
                      [=, this](NcFile& nc, int v) { m_w.put(nc, v, 0, va, Stagger::V, 1, nk); }, "", wind_comment});
  auto at_w = [&](const char* name, const char* longname, const char* units, const FArray3& a, const char* former) {
    m_vars.push_back({name, longname, units, Var::W, [=, this](NcFile& nc, int v) { m_w.put(nc, v, 0, a, Stagger::C, 1, nk + 1); }, former, ""});
  };
  if (on("output_w")) at_w("w", "vertical velocity", "m/s", wa, "");
  for (const auto& f : w_fields) {
    if (!on(f.sw)) continue;
    const auto it = reg.f3.find(f.field);
    if (it == reg.f3.end() || it->second.a.ub(2) < nk + 1) missing(f.name);
    else at_w(f.name, f.long_name, f.units, it->second.a, f.former);
  }
  const int tc = m.config().testcase;
  if (on("output_sfcdiags", 2) && ((tc >= 1 && tc <= 7) || tc == 9 || tc >= 16)) {
    // in each column near the height of the largest gradient of the mean theta_v
    const auto qv = species(st.qa, m.config().nqv);
    const auto zf = g.zf, mf = g.mf;
    const Real rdz = g.rdz, repsm1 = m.constants().repsm1;
    m_vars.push_back({"zi", "BL depth: z of max dtheta/dz near height of max mean dthv/dz", "m", Var::D2, [=, this](NcFile& nc, int v) {
      const double points = double(m_m.config().nx) * m_m.config().ny;
      const auto thv = level_sums<1>(m_m.decomp(), 1, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) { t[0] += (th0(k)+tha(i, j, k))*(1.0_r+repsm1*qv(i, j, k)); });
      const auto mfh = mf.to_host(), zfh = zf.to_host();
      Real tmax = -1.0e30_r, zbar = 0;
      for (int k = nk; k >= 2; --k) {
        const Real dt = Real((thv[size_t(k - 1)].v[0]/points-thv[size_t(k - 2)].v[0]/points)*rdz*mfh(k));
        if (dt > tmax) { tmax = dt; zbar = zfh(k); }
      }
      m_w.put_level(nc, v, 0, KOKKOS_LAMBDA(int i, int j, int) {
        Real most = -1.0e30_r, z = 0;
        for (int k = nk; k >= 2; --k) {
          const Real dt = ((th0(k)+tha(i, j, k))-(th0(k - 1)+tha(i, j, k - 1)))*rdz*mf(k);
          if (dt >= most && Kokkos::fabs(zf(k)-zbar) <= 0.5_r*zbar) { most = dt; z = zf(k); }
        }
        return z;
      }, 1);
    }, "", ""});
  }
  if (m.numdiss()) {
    for (int n = on("output_cn2", 2) ? 0 : int(OpticalTurbulence::Cn2Vis); n <= OpticalTurbulence::Cn2Rf; ++n) {
      const auto& name = OpticalTurbulence::names[n];
      m_vars.push_back({name.name, name.long_name, name.units, Var::S, [=, this](NcFile& nc, int v) {
        const auto o = m_m.numdiss()->optical(m_m);
        const bool valid = m_m.numdiss()->valid(m_m);      // not in a file written from a restart without a step
        m_w.put(nc, v, 0, KOKKOS_LAMBDA(int i, int j, int k) { return valid ? o(i, j, k, n) : Real(missing_value); }, Stagger::C, 1, nk);
      }, "", ""});
    }
  }
  if (on("output_numdiss")) missing("all of output_numdiss");
  if (on("output_sfclayer")) missing("psiq");
  for (const char* sw : {"output_zs", "output_zh", "output_basestate", "output_buoyancy", "output_upert", "output_vpert", "output_vort",
                         "output_pv", "output_uh", "output_pblten", "output_thbudget",
                         "output_qvbudget", "output_ubudget", "output_vbudget", "output_wbudget", "output_albedo"})
    if (on(sw)) missing(std::string("all of ") + sw);
}

// Global attributes: the run's configuration, with CM1's names.
void Output::put_config(NcFile& f) const {
  const int G = NcFile::global;
  const Config& c = m_m.config();
  const Constants& k = m_m.constants();
  const Grid& g = m_m.grid();
  f.att(G, "CM1 version", "cm1r21.0");   // whose definitions the variables follow
  f.att(G, "source", "cm1k, a C++/Kokkos port of CM1");
  f.att(G, "Conventions", "CF-1.7");
  f.att(G, "missing_value", missing_value);
  const std::map<std::string, int> ints{{"nx", c.nx}, {"ny", c.ny}, {"nz", c.nz}, {"cm1setup", c.cm1setup}, {"testcase", c.testcase},
      {"sgsmodel", c.sgsmodel}, {"ptype", c.ptype}, {"radopt", c.radopt}, {"bbc", c.bbc}, {"tbc", c.tbc}, {"numq", c.numq}, {"nql1", c.nql1},
      {"nql2", c.nql2}, {"nqs1", c.nqs1}, {"nqs2", c.nqs2}, {"dolsw", int(c.dolsw)}};
  if (c.radopt == 2) f.att(G, "rad_full_sun", int(c.radiation.full_sun));
  if (c.radopt == 2) f.att(G, "fix_rad_heating", int(c.radiation.fix_heating));   // on by default since 29 Dec 2026: always written
  if (c.radopt == 2) f.att(G, "fix_rad_clouds", int(c.radiation.fix_clouds));
  // other settings that CM1 does not have, if on
  const std::pair<const char*, bool> settings[] = {{"rad_index_seeds", c.radiation.index_seeds}, {"budgets", c.budgets}, {"tke_shear", c.tke_shear == 1}, {"smag_wall", c.smag_wall == 1}, {"rain_fall", c.rain_fall == 1}, {"weno_rain", c.weno_rain},
      {"fix_bomex_cooling", c.fix_bomex_cooling}, {"rad_fixed_sza", c.radiation.fixed_sza}, {"rad_rcemip_ozone", c.radiation.rcemip_ozone}, {"rad_no_cfc", c.radiation.no_cfc},
      {"fix_wdiff", c.fix_wdiff},
      {"do_subcloud_homog", c.subcloud_homog}, {"homog_cooling_only", !c.homog_vapour}, {"fix_homog_means", c.fix_homog_means},
      {"do_lsforce_tv", bool(c.lsforce_tv)}, {"do_lsnudge_tv", bool(c.lsnudge_tv)}, {"do_sst_tv", bool(c.sst_tv)}, {"do_ps_tv", bool(c.ps_tv)}, {"do_sun_tv", bool(c.radiation.lat_tv)}, {"do_rad_tv", bool(c.radiation.above_tv)}, {"do_sfcflux_tv", bool(c.shflx_tv)}, {"do_radheat_tv", bool(c.radheat_tv)}, {"snd_thl_qt", !c.sounding.empty() && c.sounding.thetal_qt}};
  for (const auto& [n, on] : settings) if (on) f.att(G, n, 1);
  if (c.rain_fall != 0) { f.att(G, "rain_fall", c.rain_fall); f.att(G, "irain", c.irain); }
  const std::pair<const char*, std::pair<Real, Real>> factors[] = {{"smag_cs", {c.smag_cs, 0.0_r}}, {"drop_fall", {c.drop_fall, 1.0_r}}, {"drop_law", {Real(c.drop_law), 0.0_r}}, {"auto_fac", {c.auto_fac, 1.0_r}},
                                                                   {"auto_nd", {c.auto_nd, 0.0_r}}, {"ft_qt_fac", {c.ft_qt_fac, 1.0_r}}};
  for (const auto& [n, v] : factors) if (v.first != v.second) f.att(G, n, float(v.first));
  if (c.rain_vent != 1) f.att(G, "rain_vent", c.rain_vent);
  if (c.fix_mp_rounding) f.att(G, "fix_mp_rounding", 1);
  if (c.adapt_dt == 1) f.att(G, "cfl_sum", float(c.cfl_sum));   // on by default since cm1-ucla b72a59e: always written
  if (c.adapt_dt == 1) f.att(G, "fix_first_dt", int(c.fix_first_dt));   // likewise since b3d799c
  // likewise since 1915afa
  f.att(G, "fix_free_slip", int(c.fix_free_slip));
  f.att(G, "fix_calm_znt", int(c.fix_calm_znt));
  if (c.testcase == 16) f.att(G, "fix_cloud_start", int(c.fix_cloud_start));   // likewise since f18f4d5
  if (c.ptype == 5) f.att(G, "fix_clip_water", int(c.fix_clip_water));   // likewise since c07c3ce
  if (c.dolsw) f.att(G, "fix_top_subsidence", c.fix_top_subsidence);     // likewise since 95bec57
  for (const char* n : {"nx", "ny", "nz", "imoist", "sgsmodel", "tconfig", "bcturbs", "ptype", "wbc", "ebc", "sbc", "nbc", "bbc", "tbc", "iorigin",
                        "axisymm", "iptra", "npt", "radopt", "eqtset", "isnd", "year", "month", "day", "hour", "minute", "second", "sfcmodel",
                        "oceanmodel", "ipbl", "iice", "numq", "nql1", "nql2", "nqs1", "nqs2", "testcase", "dolsw", "cm1setup", "stretch_z", "imove",
                        "isftcflx", "iz0tlnd", "set_znt", "pertflx"}) {
    const auto it = ints.find(n);
    if (it != ints.end()) f.att(G, n, it->second);
    else if (m_nl.has(n)) f.att(G, n, m_nl.geti(n));
  }
  const std::pair<const char*, Real> reals[] = {{"fcor", c.fcor}, {"dx", c.dx}, {"dy", c.dy}, {"dz", c.dz}, {"umove", c.umove}, {"vmove", c.vmove},
      {"ndcnst", c.ndcnst}, {"c_m", phys::c_m}, {"c_l", phys::c_l}, {"ri_c", phys::ri_c}, {"c_e1", k.c_e1}, {"c_e2", k.c_e2}, {"c_s", k.c_s},
      {"cgs1", g.cgs1}, {"cgs2", g.cgs2}, {"cgs3", g.cgs3}, {"cgt1", g.cgt1}, {"cgt2", g.cgt2}, {"cgt3", g.cgt3}, {"rd", k.rd}, {"rv", k.rv},
      {"cp", k.cp}, {"g", k.g}, {"p00", phys::p00}, {"lv1", k.lv1}, {"lv2", k.lv2}};
  for (const auto& [n, v] : reals) f.att(G, n, float(v));
  for (const char* n : {"ctrlat", "ctrlon", "cnst_znt", "dtrad", "sfc_albedo", "sfc_emiss", "co2_ppm", "ch4_ppm", "n2o_ppm", "sfc_qsat_factor", "sfc_z0h", "sfc_min_wind", "rad_sza_deg", "rad_fixed_solcon"}) if (m_nl.has(n)) f.att(G, n, float(m_nl.getr(n)));
}

#ifdef CM1K_HAVE_MPI
namespace {
// plain memory: jobs in the background must not own Kokkos views
std::vector<Real> levels(const FArray1& a, int n) {
  const auto h = a.to_host();
  std::vector<Real> x;
  for (int k = 1; k <= n; ++k) x.push_back(h(k));
  return x;
}
} // namespace

std::string Output::write_snapshot(bool scheduled) {
  char name[64];
  if (scheduled) std::snprintf(name, sizeof name, "cm1out_%06d", snapshot_number());
  else std::snprintf(name, sizeof name, "cm1out_step_%08d", m_m.nstep());
  std::vector<const Var*> all;
  for (const auto& v : m_vars) all.push_back(&v);
  return write_fields(name, all);
}

std::string Output::write_hifrq() {
  const double every = m_m.config().hifrqfrq;
  char name[64];
  std::snprintf(name, sizeof name, "cm1out_hf_%06d", 1 + (every > 0 ? int(std::floor((m_m.mtime() + 0.1 * m_m.time().last_dt()) / every)) : 0));
  std::vector<const Var*> vars;
  for (const auto& v : m_vars) if (v.dims == Var::D2) vars.push_back(&v);
  for (const auto& v : m_slabs) vars.push_back(&v);
  return write_fields(name, vars, true);
}

std::string Output::write_maps() {
  m_maps_done = maps_interval();
  char name[64];
  std::snprintf(name, sizeof name, "cm1maps_%06d", 1 + m_maps_done);
  std::vector<const Var*> maps;
  for (const auto& v : m_vars) if (v.dims == Var::D2) maps.push_back(&v);
  return write_fields(name, maps);
}

// vars: some of m_vars and m_slabs, which do not change after the constructor.
// hf: coordinates in m, as in CM1's hf file, and dimensions for slabs and planes.
std::string Output::write_fields(std::string file, const std::vector<const Var*>& vars, bool hf) {
  Kokkos::fence();
  Kokkos::Timer timer;
  const Config& c = m_m.config();
  const Decomp& d = m_m.decomp();
  const int nx = c.nx, nz = c.nz, ny = m_band.ny, nyf = ny + m_band.last;
  if (m_o.files > 1) { char name[64]; std::snprintf(name, sizeof name, "_part%04d", m_band.index); file += name; }
  file += ".nc";

  // CDF-2 holds variables below 4 GiB; the rest of the format is the same
  const double largest = 4.0 * (nx + 1.0) * nyf * (nz + 1.0);
  // the files get their names when all are complete
  const std::string path = m_dir + "/" + file, tmp = path + ".new";
  double bytes = 0;
  for (const Var* v : vars)
    bytes += v->dims == Var::XZ ? 4.0 * nx * m_nkv * m_nxz : v->dims == Var::YZ ? 4.0 * c.ny * m_nkv * double(m_columns.size())
           : 4.0 * nx * c.ny * (v->dims == Var::D2 ? 1 : v->dims == Var::Slab ? double(v->levels.size()) : nz);
  m_zref = -1;
  for (const Var* v : vars) if (v->name == "thv_int_cp") m_zref = cold_pool_height();
  const double zref = m_zref;
  const auto hzh = levels(m_m.grid().zh, nz), hzf = levels(m_m.grid().zf, nz + 1);
  const int nstep = m_m.nstep();
  const double mtime = m_m.mtime();
  // about 25 3-d variables, or the maps alone; the rule needs the size only roughly
  const bool only_maps = hf || std::all_of(vars.begin(), vars.end(), [](const Var* v) { return v->dims == Var::D2; });
  const double size = only_maps ? bytes / m_o.files : 25*largest;
  // everything but the fields; `fields` writes those. Uses no Kokkos: it may run in the background.
  const auto write = [=, this](MPI_Comm all, MPI_Comm band, const std::function<void(NcFile&, const std::vector<int>&)>& fields) {
    const int stripes = m_o.stripes > 0 ? m_o.stripes : default_stripes(size, band);
    NcFile f = NcFile::create(band, tmp, largest < 4294967292.0 ? NcFile::Format::Classic : NcFile::Format::Large, stripes, m_o.hints);
    const int time = f.def_dim("time", NcFile::unlimited), one = f.def_dim("one", 1);
    const int xh = f.def_dim("xh", nx), yh = f.def_dim("yh", ny), zh = f.def_dim("zh", nz);
    const int xf = f.def_dim("xf", nx + 1), yf = f.def_dim("yf", nyf), zf = f.def_dim("zf", nz + 1);
    const std::string length = hf ? "m" : "km";
    const double unit = hf ? 1.0 : 0.001;
    auto coord = [&](const std::string& n, int dim, const char* long_name, const std::string& units, const char* axis, NcType t = NcType::Float) {
      const int v = f.def_var(n, t, {dim});
      f.att(v, "long_name", long_name);
      f.att(v, "units", units);
      if (*axis) f.att(v, "axis", axis);
      return v;
    };
    const int v_fcor = coord("f_cor", one, "Coriolis parameter", "1/s", ""), v_ztop = coord("ztop", one, "height at top of model", length, "");
    const int v_time = coord("time", time, "time since beginning of simulation", "seconds", "T", NcType::Double);
    const int v_xh = coord("xh", xh, "west-east location of scalar grid points", length, "X"), v_xf = coord("xf", xf, "west-east location of staggered u grid points", length, "X");
    const int v_yh = coord("yh", yh, "south-north location of scalar grid points", length, "Y"), v_yf = coord("yf", yf, "south-north location of staggered v grid points", length, "Y");
    const int v_zh = coord("zh", zh, "nominal height of scalar grid points", length, "Z"), v_zf = coord("zf", zf, "nominal height of staggered w grid points", length, "Z");
    const std::map<Var::Dims, std::vector<int>> dims{{Var::D2, {time, yh, xh}}, {Var::S, {time, zh, yh, xh}}, {Var::U, {time, zh, yh, xf}},
                                                     {Var::V, {time, zh, yf, xh}}, {Var::W, {time, zf, yh, xh}}};
    auto uses = [&](Var::Dims d) { return std::any_of(vars.begin(), vars.end(), [d](const Var* v) { return v->dims == d; }); };
    const bool xz = uses(Var::XZ) && !m_rows.empty(), yz = uses(Var::YZ);
    int zv = 0, v_zv = 0, nxz = 0, v_y = 0, nyz = 0, v_x = 0;
    if (xz || yz) { zv = f.def_dim("zv", m_nkv); v_zv = coord("zv", zv, "height of the model levels of the vertical slabs", "m", "Z"); }
    if (xz) { nxz = f.def_dim("nxz", std::int64_t(m_rows.size())); v_y = coord("y_xz", nxz, "y of the x-z planes (row of scalar points nearest to hf_vslab_xz_y)", "m", ""); }
    if (yz) { nyz = f.def_dim("nyz", std::int64_t(m_columns.size())); v_x = coord("x_yz", nyz, "x of the y-z planes (column of scalar points nearest to hf_vslab_yz_x)", "m", ""); }
    std::vector<std::pair<int, const std::vector<int>*>> v_levels;
    std::vector<int> id;
    for (const Var* p : vars) {
      const auto& v = *p;
      std::vector<int> shape;
      if (v.dims == Var::Slab) {
        const std::string z = "z_" + v.name;
        const int dim = f.def_dim(z, std::int64_t(v.levels.size()));
        v_levels.push_back({coord(z, dim, "height of the model levels of the horizontal slabs", "m", "Z"), &v.levels});
        shape = {time, dim, yh, xh};
      } else if (v.dims == Var::XZ) {
        if (!xz) { id.push_back(-1); continue; }        // none in this file, one of several of the same time
        shape = {time, nxz, zv, xh};
      } else if (v.dims == Var::YZ) shape = {time, nyz, zv, yh};
      else shape = dims.at(v.dims);
      const int n = f.def_var(v.name, NcType::Float, shape);
      f.att(n, "long_name", v.long_name);
      f.att(n, "units", v.units);
      if (!v.former_name.empty()) f.att(n, "former_name", v.former_name);
      if (!v.comment.empty()) f.att(n, "comment", v.comment);
      id.push_back(n);
    }
    put_config(f);
    f.att(NcFile::global, "nstep", nstep);
    if (zref >= 0) f.att(NcFile::global, "zref_cp", float(zref));
    if (m_o.files > 1) {
      f.att(NcFile::global, "part", m_band.index);
      f.att(NcFile::global, "parts", m_o.files);
      f.att(NcFile::global, "first_row", m_band.j0 + 1);
    }
    f.enddef();

    // coordinates (param.F, xfdp): the first rank of the file writes them
    int rank = 0;
    MPI_Comm_rank(band, &rank);
    const bool root = rank == 0;
    const bool centred = m_nl.geti("iorigin", 2) == 2;
    auto face = [&](int i, Real h, int n) { return double(h) * i - (centred ? 0.5 * double(h) * n : 0.0); };   // i = 0..n
    auto line = [&](int var, const std::vector<double>& x) { f.put(var, {0}, {root ? std::int64_t(x.size()) : 0}, x.data()); };
    std::vector<double> x;
    auto horizontal = [&](int vh, int vf, Real h, int n, int first, int nh, int nf) {
      x.clear();
      for (int i = 0; i < nh; ++i) x.push_back(0.5 * unit * (face(first + i, h, n) + face(first + i + 1, h, n)));
      line(vh, x);
      x.clear();
      for (int i = 0; i < nf; ++i) x.push_back(unit * face(first + i, h, n));
      line(vf, x);
    };
    horizontal(v_xh, v_xf, c.dx, nx, 0, nx, nx + 1);
    horizontal(v_yh, v_yf, c.dy, c.ny, m_band.j0, ny, nyf);
    x.clear();
    for (int k = 1; k <= nz; ++k) x.push_back(unit * hzh[size_t(k - 1)]);
    line(v_zh, x);
    x.clear();
    for (int k = 1; k <= nz + 1; ++k) x.push_back(unit * hzf[size_t(k - 1)]);
    line(v_zf, x);
    line(v_fcor, {double(c.fcor)});
    line(v_ztop, {unit * hzf[size_t(nz)]});
    auto heights = [&](const std::vector<int>& lev) { std::vector<double> z; for (int k : lev) z.push_back(hzh[size_t(k - 1)]); return z; };
    auto centres = [&](const std::vector<int>& at, Real h, int n) { std::vector<double> y; for (int i : at) y.push_back(0.5 * (face(i - 1, h, n) + face(i, h, n))); return y; };
    for (const auto& [v, lev] : v_levels) line(v, heights(*lev));
    if (xz || yz) line(v_zv, std::vector<double>(hzh.begin(), hzh.begin() + m_nkv));
    if (xz) line(v_y, centres(m_rows, c.dy, c.ny));
    if (yz) line(v_x, centres(m_columns, c.dx, nx));
    line(v_time, {mtime});

    fields(f, id);
    f.close();
    MPI_Barrier(all);
    std::error_code error;
    if (root) std::filesystem::rename(tmp, path, error);
    int bad = error ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_MAX, all);
    if (bad) throw std::runtime_error("cm1k: cannot rename " + tmp + (error ? ": " + error.message() : ""));
  };

  m_bytes = bytes;
  if (m_o.queue && m_o.queue->room(bytes / 4 * sizeof(Real))) {
    if (m_band_io == MPI_COMM_NULL) {        // made here, by all ranks, for the jobs only
      m_o.queue->wait();
      MPI_Comm_dup(m_band.comm, &m_band_io);
    }
    auto pieces = std::make_shared<std::vector<FieldWriter::Piece>>();
    m_w.collect(pieces.get());
    NcFile none = NcFile::none();
    for (size_t n = 0; n < vars.size(); ++n) vars[n]->write(none, int(n));
    m_w.collect(nullptr);
    m_o.queue->submit([=, this, all = m_o.queue->comm(), band = m_band_io, done = on_snapshot] {
      const double t0 = MPI_Wtime();
      write(all, band, [&](NcFile& f, const std::vector<int>& id) { FieldWriter::write(f, *pieces, id); });
      if (done) done(file, MPI_Wtime() - t0, true);
    });
    m_seconds = timer.seconds();
    return file;
  }
  if (m_o.queue) m_o.queue->wait();
  write(d.numprocs > 1 ? d.comm : MPI_COMM_SELF, m_band.comm, [&](NcFile& f, const std::vector<int>& id) {
    for (size_t n = 0; n < vars.size(); ++n) vars[n]->write(f, id[n]);
  });
  m_seconds = timer.seconds();
  if (on_snapshot) on_snapshot(file, m_seconds, false);
  return file;
}

// Statistics and profiles are small: the first rank writes them alone. A file
// of an earlier run in the same directory (a restart) is copied up to the time
// of the restart and continued. PnetCDF is not safe for two threads, so with a
// queue this goes through it as well.
void Output::append(const std::string& file, const SeriesList& s) {
  const Decomp& d = m_m.decomp();
  bool first = true;
  for (const auto& n : m_started) first = first && n != file;
  if (first) m_started.push_back(file);
  if (d.myid != 0) return;
  const auto hzh = levels(m_m.grid().zh, m_m.config().nz), hzf = levels(m_m.grid().zf, m_m.config().nz + 1);
  const auto job = [=, this, now = m_m.mtime(), nstep = m_m.nstep(), dt = double(m_m.dt())] { append_record(file, s, first, now, nstep, dt, hzh.data(), hzf.data()); };
  if (m_o.queue) m_o.queue->submit(job);
  else job();
}

void Output::append_record(const std::string& file, const SeriesList& s, bool first, double now, int nstep, double dt, const Real* zh_m, const Real* zf_m) const {
  const std::string path = m_dir + "/" + file;
  const int nk = m_m.config().nz;
#ifdef CM1K_HAVE_MPI
  const MPI_Comm self = m_self_io != MPI_COMM_NULL ? m_self_io : MPI_COMM_SELF;      // the writer thread has its own
#endif
  const bool profiles = std::any_of(s.begin(), s.end(), [](const Series& v) { return v.kind != Series::Scalar; });
  auto count = [&](const Series& v) { return v.kind == Series::Scalar ? 1 : v.kind == Series::AtS ? nk : nk + 1; };
  for (const auto& v : s)
    if (int(v.v.size()) != count(v)) throw std::runtime_error("cm1k: output variable " + v.name + " has the wrong length");
  auto put = [&](NcFile& f, const std::string& name, int record, int n, const double* x) {
    if (!profiles) f.put(f.var(name), {record}, {1}, x);
    else f.put(f.var(name), {record, 0, 0, 0}, {1, n, 1, 1}, x);
  };
  auto scalar_record = [&](const Series& v) { return profiles && v.kind == Series::Scalar; };
  auto put_series = [&](NcFile& f, int record) {
    f.put(f.var("time"), {record}, {1}, &now);
    for (const auto& v : s) {
      if (scalar_record(v)) f.put(f.var(v.name), {record, 0, 0}, {1, 1, 1}, v.v.data());
      else put(f, v.name, record, count(v), v.v.data());
    }
  };
  if (!first) {
    NcFile f = NcFile::open(self, path, true);
    put_series(f, int(f.dim_len("time")));
    f.close();
    return;
  }

  const std::string tmp = path + ".new";
  {
    NcFile f = NcFile::create(self, tmp, NcFile::Format::Classic);
    const int xh = f.def_dim("xh", 1), yh = f.def_dim("yh", 1), zh = f.def_dim("zh", profiles ? nk : 1);
    const int zf = profiles ? f.def_dim("zf", nk + 1) : -1, time = f.def_dim("time", NcFile::unlimited);
    auto coord = [&](const char* n, int dim, const char* long_name, const char* units, const char* axis, NcType t = NcType::Float) {
      const int v = f.def_var(n, t, {dim});
      f.att(v, "long_name", long_name);
      f.att(v, "units", units);
      f.att(v, "axis", axis);
    };
    coord("xh", xh, "west-east location", "degree_east", "X");
    coord("yh", yh, "south-north location", "degree_north", "Y");
    coord("zh", zh, profiles ? "height of scalar levels" : "height", "m", "Z");
    if (profiles) coord("zf", zf, "height of w levels", "m", "Z");
    coord("time", time, "time", "seconds", "T", NcType::Double);
    for (const auto& v : s) {
      const int n = !profiles ? f.def_var(v.name, NcType::Float, {time})
                  : v.kind == Series::Scalar ? f.def_var(v.name, NcType::Float, {time, yh, xh})
                                             : f.def_var(v.name, NcType::Float, {time, v.kind == Series::AtS ? zh : zf, yh, xh});
      f.att(n, "long_name", v.long_name);
      f.att(n, "units", v.units);
      if (!v.former_name.empty()) f.att(n, "former_name", v.former_name);
      f.att(n, "missing_value", missing_value);
    }
    put_config(f);
    f.enddef();
    const double zero = 0;
    f.put(f.var("xh"), {0}, {1}, &zero);
    f.put(f.var("yh"), {0}, {1}, &zero);
    if (profiles) {
      f.put(f.var("zh"), {0}, {nk}, zh_m);
      f.put(f.var("zf"), {0}, {nk + 1}, zf_m);
    } else f.put(f.var("zh"), {0}, {1}, &zero);

    int record = 0;
    if (nstep > 0 && std::filesystem::exists(path)) {
      NcFile old = NcFile::open(self, path);
      std::vector<double> t(size_t(old.dim_len("time")));
      old.get(old.var("time"), {0}, {std::int64_t(t.size())}, t.data());
      const double tol = 0.1 * dt;
      while (record < int(t.size()) && t[size_t(record)] <= m_start + tol && t[size_t(record)] < now - tol) ++record;
      f.put(f.var("time"), {0}, {record}, t.data());
      for (const auto& v : s) {
        auto shape = f.shape(f.var(v.name));
        shape[0] = record;
        size_t n = 1;
        for (auto e : shape) n *= size_t(e);
        std::vector<float> x(n, missing_value);
        const std::vector<std::int64_t> start(shape.size(), 0);
        if (old.has_var(v.name) && n > 0) {
          const auto was = old.shape(old.var(v.name));
          if (!std::equal(was.begin() + 1, was.end(), shape.begin() + 1, shape.end()))
            throw std::runtime_error("cm1k: " + path + " is from a run with another grid; use another output directory");
          old.get(old.var(v.name), start, shape, x.data());
        }
        if (n > 0) f.put(f.var(v.name), start, shape, x.data());
      }
    }
    put_series(f, record);
    f.close();
  }
  std::filesystem::rename(tmp, path);
}

#else
std::string Output::write_snapshot(bool) { throw std::runtime_error("cm1k: netCDF output needs MPI"); }
std::string Output::write_hifrq() { throw std::runtime_error("cm1k: netCDF output needs MPI"); }
std::string Output::write_maps() { throw std::runtime_error("cm1k: netCDF output needs MPI"); }
void Output::append(const std::string&, const SeriesList&) { throw std::runtime_error("cm1k: netCDF output needs MPI"); }
#endif

void Output::write_statistics() { append("cm1out_stats.nc", statistics(m_m, m_nl)); }
void Output::write_profiles() { append("cm1out_diag.nc", domain_diagnostics(m_m, m_nl)); }

} // namespace cm1k
