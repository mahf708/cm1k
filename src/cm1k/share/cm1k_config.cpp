#include "cm1k_config.hpp"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace cm1k {

namespace {
// Limits for the sum of the three Courant numbers: this table is the only place with the values, those of cm1-ucla b72a59e (param.F,
// set_cfl_sum). unstable: linear theory for the third-order Runge-Kutta scheme with fluxes of this order. limit: 0.87 of it, because
// the step follows from the wind of the last step.
struct CflSum { Real unstable, limit; };
CflSum cfl_sum_limits(int order_s, int order_v) {
  const auto of = [](int order) { return order == 4 ? CflSum{1.26_r, 1.10_r} : order == 6 ? CflSum{1.09_r, 0.95_r} : CflSum{1.435_r, 1.25_r}; };
  const CflSum s = of(order_s), v = of(order_v);
  return {std::min(s.unstable, v.unstable), std::min(s.limit, v.limit)};
}

[[noreturn]] void unported(const std::string& what) {
  throw std::runtime_error("cm1k: not ported: " + what);
}

void require(const Namelist& nl, const char* name, int value) {
  if (nl.geti(name) != value)
    unported(std::string(name) + " = " + std::to_string(nl.geti(name)) + " (only " + std::to_string(value) + ")");
}
void require_01(const char* name, int value) {
  if (value != 0 && value != 1) unported(std::string(name) + " = " + std::to_string(value));
}

Config::Sgs read_sgs(const Config& c, const Namelist& nl) {
  Config::Sgs s;
  s.tconfig = nl.geti("tconfig");
  s.ramp_sgs = nl.geti("ramp_sgs");
  s.ramp_time = nl.getr("ramp_time");
  if (s.tconfig != 1 && s.tconfig != 2) unported("tconfig = " + std::to_string(s.tconfig));
  require_01("ramp_sgs", s.ramp_sgs);
  if (s.ramp_sgs == 1 && !(s.ramp_time > 0.0_r)) unported("ramp_sgs = 1 with ramp_time <= 0");
  require(nl, "doimpl", 1);
  require(nl, "bcturbs", 1);
  require(nl, "horizturb", 0);
  if (c.bbc != 1 && c.bbc != 3) unported("bbc = " + std::to_string(c.bbc) + " with sub-grid turbulence");
  if (c.tbc != 1) unported("tbc = " + std::to_string(c.tbc) + " with sub-grid turbulence");
  return s;
}

Config::Surface read_surface(const Config& c, const Namelist& nl) {
  Config::Surface s;
  s.sfcmodel = nl.geti("sfcmodel");
  if (s.sfcmodel != 1 && s.sfcmodel != 3 && s.sfcmodel != 5) unported("sfcmodel = " + std::to_string(s.sfcmodel));
  s.isfcflx = nl.geti("isfcflx"); s.set_znt = nl.geti("set_znt"); s.cnst_znt = nl.getr("cnst_znt");
  s.tsk0 = nl.getr("tsk0");
  require_01("isfcflx", s.isfcflx); require_01("set_znt", s.set_znt);
  // a uniform surface with a prescribed temperature or prescribed fluxes: no slab or ocean model
  require(nl, "initsfc", 1);
  require(nl, "oceanmodel", 1);
  s.lu0 = nl.geti("lu0");
  if (s.lu0 != 16 && !(s.lu0 == 13 && s.sfcmodel == 5)) unported("lu0 = " + std::to_string(s.lu0) + " (only 16, and 13 with sfcmodel = 5)");
  require(nl, "pertflx", 0);
  if (nl.getr("xland0") != 2.0_r) unported("xland0 /= 2 (land)");
  s.qsat_factor = nl.getr("sfc_qsat_factor", 1.0_r);
  if (!(s.qsat_factor > 0.0_r && s.qsat_factor <= 1.0_r)) throw std::runtime_error("cm1k: sfc_qsat_factor must be above 0 and at most 1");
  if (nl.has("sfc_min_wind")) {
    s.min_wind = nl.getr("sfc_min_wind");
    if (s.sfcmodel != 3) throw std::runtime_error("cm1k: sfc_min_wind needs sfcmodel = 3");
    if (!(s.min_wind > 0.0_r && s.min_wind <= 10.0_r)) throw std::runtime_error("cm1k: sfc_min_wind must be above 0 and at most 10 m/s");
  }
  if (s.tsk0 < 100.0_r) throw std::runtime_error("cm1k: tsk0 is less than 100 K");
  if (nl.has("sfc_z0h")) {
    s.z0h = nl.getr("sfc_z0h");
    if (s.sfcmodel != 3) throw std::runtime_error("cm1k: sfc_z0h needs sfcmodel = 3");
    if (!(s.z0h >= 0.0_r && s.z0h <= 0.1_r)) throw std::runtime_error("cm1k: sfc_z0h is a roughness length in m: 0 (that of the scheme) to 0.1");
  }
  if (s.sfcmodel == 1) {
    s.cecd = nl.geti("cecd");
    s.set_flx = nl.geti("set_flx"); s.set_ust = nl.geti("set_ust");
    s.cnstcd = nl.getr("cnstcd"); s.cnstce = nl.getr("cnstce");
    s.cnst_shflx = nl.getr("cnst_shflx"); s.cnst_lhflx = nl.getr("cnst_lhflx"); s.cnst_ust = nl.getr("cnst_ust");
    require_01("set_flx", s.set_flx); require_01("set_ust", s.set_ust);
    if (s.cecd < 1 || s.cecd > 3) unported("cecd = " + std::to_string(s.cecd));
    // param.F: use_avg_sfc, fluxes from domain-mean winds
    for (int t : {1, 2, 9, 11, 14})
      if (c.testcase == t) unported("sfcmodel = 1 with testcase = " + std::to_string(t));
  } else if (s.sfcmodel == 5) {
    if (s.isfcflx != 1) unported("sfcmodel = 5 with isfcflx = 0");
    if (s.lu0 != 16 && c.radopt != 0) unported("radiation with lu0 = 13 (the albedo and emissivity are those of water)");
    if (c.testcase == 20) {
      s.cnst_ust = nl.getr("cnst_ust");
      if (!(s.cnst_ust > 0.0_r)) throw std::runtime_error("cm1k: testcase = 20 needs cnst_ust > 0, the friction velocity");
      s.lba_const = nl.getb("lba_flx_const", false);
      s.lba_shflx = nl.getr("lba_shflx", 161.0_r); s.lba_lhflx = nl.getr("lba_lhflx", 343.0_r);
    } else if (!c.shflx_tv) {
      unported("sfcmodel = 5 without prescribed fluxes (testcase = 20 or do_sfcflux_tv)");
    }
  } else {
    require(nl, "isftcflx", 0);
  }
  if (c.testcase == 20 && s.sfcmodel != 5) throw std::runtime_error("cm1k: testcase = 20 (LBA) needs sfcmodel = 5, as in CM1");
  if (c.shflx_tv && s.isfcflx != 1) throw std::runtime_error("cm1k: do_sfcflux_tv needs isfcflx = 1");
  if (c.shflx_tv && !(s.sfcmodel == 5 || (s.sfcmodel == 1 && s.set_flx == 1))) throw std::runtime_error("cm1k: do_sfcflux_tv needs sfcmodel = 5, or sfcmodel = 1 with set_flx = 1");
  if (c.shflx_tv && c.testcase >= 1 && c.testcase != 17) throw std::runtime_error("cm1k: do_sfcflux_tv needs a testcase without surface fluxes of its own (0 or 17)");
  return s;
}

Config::Radiation read_radiation(const Config& c, const Namelist& nl) {
  Config::Radiation r;
  if (c.radopt != 2) unported("radopt = " + std::to_string(c.radopt) + " (only 0 and 2)");
  if (c.ptype != 5) unported("radopt = 2 without ptype = 5");
  if (c.bbc != 3) unported("radopt = 2 without a surface model (bbc = 3)");
  r.dtrad = nl.getr("dtrad");
  r.ctrlat = nl.getr("ctrlat"); r.ctrlon = nl.getr("ctrlon");
  r.year = nl.geti("year"); r.month = nl.geti("month"); r.day = nl.geti("day");
  r.hour = nl.geti("hour"); r.minute = nl.geti("minute"); r.second = nl.geti("second");
  r.full_sun = nl.geti("rad_full_sun", 1) == 1;     // cm1-ucla e640474 (item A11): on unless 0
  r.fix_heating = nl.geti("fix_rad_heating", 1) != 0;   // on since cm1-ucla 9b2dd8b, and 6bb2236 (29 Dec 2026)
  r.fix_clouds = nl.geti("fix_rad_clouds", 1) != 0;
  r.fix_swddni = nl.geti("fix_swddni", 0) != 0;
  r.index_seeds = nl.geti("rad_index_seeds", 0) != 0;
  r.fixed_sza = nl.getb("rad_fixed_sza", false);
  if (r.fixed_sza) {
    r.sza_deg = nl.getr("rad_sza_deg");
    r.fixed_solcon = nl.getr("rad_fixed_solcon", 0.0_r);
    if (!(r.sza_deg >= 0.0_r && r.sza_deg < 90.0_r)) throw std::runtime_error("cm1k: rad_fixed_sza needs 0 <= rad_sza_deg < 90");
  }
  r.rcemip_ozone = nl.geti("rad_rcemip_ozone", 0) != 0; r.no_cfc = nl.geti("rad_no_cfc", 0) != 0;
  r.keep_cldfra = nl.geti("output_radten", 0) >= 1 && nl.geti("output_radten_cldfra", 0) >= 1;
  r.albedo = nl.getr("sfc_albedo", r.albedo); r.emiss = nl.getr("sfc_emiss", r.emiss);
  if (!(r.albedo >= 0.0_r && r.albedo <= 1.0_r && r.emiss >= 0.0_r && r.emiss <= 1.0_r)) throw std::runtime_error("cm1k: sfc_albedo and sfc_emiss must be 0 to 1");
  const std::pair<const char*, Real*> gases[] = {{"co2_ppm", &r.co2_ppm}, {"ch4_ppm", &r.ch4_ppm}, {"n2o_ppm", &r.n2o_ppm}};   // a named array: for nvcc
  for (const auto& [name, x] : gases) {
    if (!nl.has(name)) continue;
    *x = nl.getr(name);
    if (!(*x >= 0.0_r && *x <= 1.0e4_r)) throw std::runtime_error(std::string("cm1k: ") + name + " must be 0 to 10000 (parts per million by volume)");
  }
  if (nl.getb("do_rad_tv", false)) {
    if (r.rcemip_ozone) throw std::runtime_error("cm1k: do_rad_tv and rad_rcemip_ozone both give the ozone, so only one of them can be set");
    const std::string path = nl.input_path("rad_tv.dat");
    const auto f = std::make_shared<ProfileFile>(ProfileFile::read(path, {"p", "t", "qv", "o3"}, 1));
    for (int n = 0; n < f->nt(); ++n)
      for (int k = 0; k < f->nz(); ++k) {
        const double p = f->profile(0, n)[k], t = f->profile(1, n)[k], q = f->profile(2, n)[k], o3 = f->profile(3, n)[k];
        if (!(p > 0.0 && p < 1.1e5 && (k == 0 || p < f->profile(0, n)[k - 1]))) throw std::runtime_error("cm1k: " + path + ": the pressure must fall with height, between 110000 and 0 Pa");
        if (!(t >= 120.0 && t <= 350.0 && q >= 0.0 && q <= 0.1 && o3 >= 0.0 && o3 <= 1.0e-4)) throw std::runtime_error("cm1k: " + path + ": temperature, vapour or ozone out of range (K, kg/kg)");
      }
    r.above_tv = f;
  }
  if (nl.getb("do_sun_tv", false)) {
    if (r.fixed_sza) throw std::runtime_error("cm1k: do_sun_tv moves the sun and rad_fixed_sza holds it, so only one of them can be set");
    const std::string path = nl.input_path("sun_tv.dat");
    const auto s = SeriesFile::read_columns(path, {"lat", "lon"});
    for (std::size_t n = 0; n < s[0].t.size(); ++n) {
      if (!(std::fabs(s[0].x[n]) <= 90.0 && std::fabs(s[1].x[n]) <= 360.0)) throw std::runtime_error("cm1k: " + path + ": a latitude is outside -90 to 90 or a longitude outside -360 to 360 degrees");
      if (n > 0 && std::fabs(s[1].x[n]-s[1].x[n - 1]) > 180.0) throw std::runtime_error("cm1k: " + path + ": the longitude jumps by more than 180 degrees (go on past 180 or below -180 instead)");
    }
    r.lat_tv = std::make_shared<SeriesFile>(s[0]);
    r.lon_tv = std::make_shared<SeriesFile>(s[1]);
  }
  if (!(r.dtrad > 0.0_r)) throw std::runtime_error("cm1k: dtrad must be positive");
  if (r.month < 1 || r.month > 12) throw std::runtime_error("cm1k: month must be 1 to 12");
  if (const char* e = std::getenv("CM1K_RRTMG_SCRATCH_GIB")) r.scratch_gib = std::atof(e);
  if (!(r.scratch_gib > 0.0 && r.scratch_gib < 1.0e4)) throw std::runtime_error("cm1k: CM1K_RRTMG_SCRATCH_GIB must be a positive number");
  return r;
}

// lsnudge.F: two times (s) in the second line, from the fifth on height (m), theta (K), qv (g/kg), u, v (m/s).
// The profile is extended to the ground and to the model top (when it is used: driver/cm1k_nudging.cpp).
Config::Nudging read_nudging(const Namelist& nl) {
  Config::Nudging n;
  n.on = true;
  n.do_u = nl.getb("do_lsnudge_u", false); n.do_v = nl.getb("do_lsnudge_v", false);
  n.do_th = nl.getb("do_lsnudge_th", false); n.do_qv = nl.getb("do_lsnudge_qv", false);
  if (!(n.do_u || n.do_v || n.do_th || n.do_qv)) throw std::runtime_error("cm1k: do_lsnudge = .true. without a variable to nudge");
  n.tau = nl.getr("lsnudge_tau"); n.start = nl.getr("lsnudge_start"); n.end = nl.getr("lsnudge_end");
  n.ramp = nl.getr("lsnudge_ramp_time"); n.zmin = nl.getr("lsnudge_zmin", 0.0_r);
  if (!(n.tau > 0.0_r)) throw std::runtime_error("cm1k: lsnudge_tau must be positive");
  if (n.ramp > n.end-n.start) throw std::runtime_error("cm1k: lsnudge_ramp_time is longer than the nudging");
  const std::string path = nl.input_path("lsnudge_0001.dat");
  if (std::ifstream(nl.input_path("lsnudge_0002.dat"))) unported("more than one lsnudge file");
  std::ifstream f(path);
  if (!f) throw std::runtime_error("cm1k: cannot open " + path);
  Real time2 = 0;
  int number = 0;
  for (std::string line; std::getline(f, line);) {
    std::istringstream words(line);
    if (++number == 2 && !(words >> n.time1 >> time2)) throw std::runtime_error("cm1k: " + path + ": no two times in the second line");
    if (number < 5) continue;
    Real z, th, qv, u, v;
    if (!(words >> z)) continue;
    if (!(words >> th >> qv >> u >> v)) throw std::runtime_error("cm1k: " + path + ": a line has fewer than 5 numbers: '" + line + "'");
    if (!n.z.empty() && !(z > n.z.back())) throw std::runtime_error("cm1k: " + path + ": the heights do not increase at '" + line + "'");
    n.z.push_back(z); n.th.push_back(th); n.qv.push_back(0.001_r*qv); n.u.push_back(u); n.v.push_back(v);
  }
  if (n.z.size() < 3) throw std::runtime_error("cm1k: " + path + " needs at least three levels");
  if (time2 < n.end) throw std::runtime_error("cm1k: " + path + " ends before lsnudge_end");
  n.checksum = checksum({&n.z, &n.th, &n.qv, &n.u, &n.v});
  return n;
}

Config::Parcels read_parcels(const Config& c, const Namelist& nl) {
  Config::Parcels p;
  p.on = true;
  p.iorigin = nl.geti("iorigin");
  for (const char* k : {"prcl_dxy", "prcl_dz", "prcl_z1", "prcl_z2"})
    if (!nl.has(k)) throw std::runtime_error(std::string("cm1k: iprcl = 1 needs ") + k + " in &cm1k (CM1 sets the first positions in init3d.F)");
  p.start = nl.getr("prcl_start", 0.0_r);
  p.dxy = nl.getr("prcl_dxy"); p.dz = nl.getr("prcl_dz"); p.z1 = nl.getr("prcl_z1"); p.z2 = nl.getr("prcl_z2");
  if (!(p.dxy > 0.0_r && p.dz > 0.0_r && p.z1 > 0.0_r && p.z2 >= p.z1)) throw std::runtime_error("cm1k: prcl_dxy, prcl_dz and prcl_z1 <= prcl_z2 must be positive");
  // positions go out with the snapshots, so that both are from the same step
  if (nl.getd("prclfrq", 0) != c.tapfrq) unported("prclfrq other than tapfrq");
  if (p.iorigin < 1 || p.iorigin > 2) unported("iorigin = " + std::to_string(p.iorigin));
  return p;
}

// &param23: files with forcing profiles, nudging and SST that depend on time. The conditions are those of param.F.
void read_time_varying(Config& c, const Namelist& nl) {
  if (nl.getb("do_lsforce_tv", false)) {
    if (c.lspgrad != 2 || c.icor != 1) throw std::runtime_error("cm1k: do_lsforce_tv needs lspgrad = 2 (geostrophic wind of the file) and icor = 1");
    // the profiles of the file replace those of the testcase
    if (c.testcase != 0 && c.testcase != 17) throw std::runtime_error("cm1k: do_lsforce_tv needs a testcase without large-scale forcing of its own (0 or 17), not " + std::to_string(c.testcase));
    c.lsforce_tv = std::make_shared<ProfileFile>(ProfileFile::read(nl.input_path("lsforce_tv.dat"), {"wls", "thl_adv", "qt_adv", "u_adv", "v_adv", "ug", "vg"}, 2));
  }
  if (nl.getb("do_radheat_tv", false)) {
    if (c.testcase != 0 && c.testcase != 20) throw std::runtime_error("cm1k: do_radheat_tv needs testcase 0 or 20, not " + std::to_string(c.testcase));
    if (c.lsforce_tv) throw std::runtime_error("cm1k: do_radheat_tv with do_lsforce_tv: put the heating into thl_adv of lsforce_tv.dat");
    if (c.radopt != 0) throw std::runtime_error("cm1k: do_radheat_tv needs radopt = 0, or the radiation counts twice");
    const std::string path = nl.input_path("radheat_tv.dat");
    c.radheat_tv = std::make_shared<ProfileFile>(ProfileFile::read(path, {"dtdt"}, 2));
    for (double x : c.radheat_tv->x) if (!(std::fabs(x) <= 0.01)) throw std::runtime_error("cm1k: " + path + ": a heating rate is above 0.01 K/s (it must be in K/s, not K/day)");
  }
  if (nl.getb("do_lsnudge_tv", false)) {
    c.lsnudge_tv = std::make_shared<ProfileFile>(ProfileFile::read(nl.input_path("lsnudge_tv.dat"), {"th", "qv", "u", "v"}, 2));
    const std::string path = nl.input_path("lsnudge_tv_rate.dat");
    c.lsnudge_rate = std::make_shared<ProfileFile>(ProfileFile::read(path, {"rate_th", "rate_qv", "rate_u", "rate_v"}, 1));
    if (c.lsnudge_rate->nt() != 1) throw std::runtime_error("cm1k: " + path + " must hold one block (nt = 1)");
    for (double x : c.lsnudge_rate->x) if (x < 0.0) throw std::runtime_error("cm1k: " + path + " holds a negative nudging rate");
    if (c.irdamp == 1) c.irdamp = 2;      // param.F: the damping must not pull toward the initial state against the nudging
  }
  if (nl.getb("do_sfcflux_tv", false)) {
    if (c.bbc != 3) throw std::runtime_error("cm1k: do_sfcflux_tv needs a surface model (bbc = 3)");
    const std::string path = nl.input_path("sfcflux_tv.dat");
    const auto s = SeriesFile::read_columns(path, {"shflx", "lhflx"});
    for (const auto& f : s) for (double x : f.x) if (!(std::fabs(x) <= 2000.0)) throw std::runtime_error("cm1k: " + path + ": a flux is above 2000 W/m2");
    c.shflx_tv = std::make_shared<SeriesFile>(s[0]);
    c.lhflx_tv = std::make_shared<SeriesFile>(s[1]);
  }
  if (nl.getb("do_ps_tv", false)) {
    if (c.apmasscon != 1) throw std::runtime_error("cm1k: do_ps_tv needs apmasscon = 1, whose dry mass it moves");
    const std::string path = nl.input_path("ps_tv.dat");
    c.ps_tv = std::make_shared<SeriesFile>(SeriesFile::read(path, "ps"));
    for (double x : c.ps_tv->x) if (!(x >= 5.0e4 && x <= 1.1e5)) throw std::runtime_error("cm1k: " + path + ": a pressure is outside 50000 to 110000 Pa");
  }
  if (nl.getb("do_sst_tv", false)) {
    if (c.bbc != 3) throw std::runtime_error("cm1k: do_sst_tv needs a surface model (bbc = 3)");
    for (int t : {1, 2, 9, 11, 14, 16, 20})
      if (c.testcase == t) throw std::runtime_error("cm1k: do_sst_tv cannot be used with testcase = " + std::to_string(t) + ", which sets the surface temperature itself");
    const std::string path = nl.input_path("sst_tv.dat");
    c.sst_tv = std::make_shared<SeriesFile>(SeriesFile::read(path, "tsk"));
    for (double x : c.sst_tv->x) if (!(x >= 250.0 && x <= 320.0)) throw std::runtime_error("cm1k: " + path + ": a temperature is outside 250 to 320 K (it must be in kelvin)");
  }
}
} // namespace

Config Config::from_namelist(const Namelist& nl) {
  Config c;
  c.nx = nl.geti("nx"); c.ny = nl.geti("ny"); c.nz = nl.geti("nz");
  c.nodex = nl.geti("nodex", 0);
  c.dx = nl.getr("dx"); c.dy = nl.getr("dy"); c.dz = nl.getr("dz");
  c.dtl = nl.getr("dtl");
  if (!(c.dx > 0 && c.dy > 0 && c.dz > 0 && c.dtl > 0)) throw std::runtime_error("cm1k: dx, dy, dz and dtl must be positive");
  c.cm1setup = nl.geti("cm1setup");
  c.adapt_dt = nl.geti("adapt_dt");
  require_01("adapt_dt", c.adapt_dt);
  c.tapfrq = nl.getd("tapfrq", 0); c.rstfrq = nl.getd("rstfrq", 0); c.statfrq = nl.getd("statfrq", 0);
  if (nl.getb("dodomaindiag", false)) c.diagfrq = nl.getd("diagfrq", 0);
  if (c.adapt_dt == 1) {
    c.viscosity = nl.getr("viscosity"); c.pr_num = nl.getr("pr_num");
    if (!(c.pr_num > 0.0_r)) throw std::runtime_error("cm1k: pr_num must be positive");
    if (c.nx <= 3 || c.ny <= 3) unported("adapt_dt = 1 with nx or ny <= 3");
    // getnewdt shortens the step for this output too
    if (nl.getb("doazimavg", false)) unported("doazimavg = .true. with adapt_dt = 1");
  }
  c.timax = nl.getr("timax", 0.0_r); c.run_time = nl.getr("run_time", -999.0_r);
  c.hifrqfrq = nl.getd("hifrqfrq", 0);
  if (!(c.hifrqfrq >= 1.0e-6 && c.hifrqfrq <= double(c.run_time > 0 ? c.run_time : c.timax))) c.hifrqfrq = 0;   // param.F, hf2d
  c.testcase = nl.geti("testcase");
  c.sgsmodel = nl.geti("sgsmodel");
  c.ptype = nl.geti("ptype");
  c.radopt = nl.geti("radopt");
  c.apmasscon = nl.geti("apmasscon");
  c.irdamp = nl.geti("irdamp");
  c.icor = nl.geti("icor");
  c.lspgrad = nl.geti("lspgrad");
  c.bbc = nl.geti("bbc"); c.tbc = nl.geti("tbc");
  if (c.cm1setup >= 1 && nl.geti("sfcmodel") >= 1) c.bbc = 3;   // param.F: a surface model has the semi-slip boundary, whatever bbc says
  c.advwenos = nl.geti("advwenos"); c.advwenov = nl.geti("advwenov");
  c.fcor = c.icor == 0 ? 0.0_r : nl.getr("fcor");   // param.F
  c.kdiv = nl.getr("kdiv"); c.alph = nl.getr("alph");
  c.rdalpha = nl.getr("rdalpha"); c.zd = nl.getr("zd");
  c.imove = nl.geti("imove");
  require_01("imove", c.imove);
  c.output_rain = nl.geti("output_rain", 0);
  // base.F: the grid-motion speeds are zero unless imove = 1
  if (c.imove == 1) { c.umove = nl.getr("umove"); c.vmove = nl.getr("vmove"); }

  // options with exactly one ported value
  const std::pair<const char*, int> only[] = {
    {"eqtset", 2}, {"imoist", 1}, {"idiff", 0}, {"hrdamp", 0}, {"axisymm", 0},
    {"wbc", 1}, {"ebc", 1}, {"sbc", 1}, {"nbc", 1}, {"stretch_x", 0}, {"stretch_y", 0}, {"iptra", 0},
    {"rterm", 0},
    {"weno_order", 5}};
  for (const auto& [k, v] : only)
    if (nl.geti(k) != v) unported(std::string(k) + " = " + std::to_string(nl.geti(k)) + " (only " + std::to_string(v) + ")");
  c.psolver = nl.geti("psolver");
  if (c.psolver != 2 && c.psolver != 3) unported("psolver = " + std::to_string(c.psolver) + " (only 2 and 3)");
  if (c.psolver == 2 && nl.geti("stretch_z") != 0) unported("psolver = 2 with stretch_z /= 0");
  c.idiss = nl.geti("idiss");
  require_01("idiss", c.idiss);
  if (c.idiss == 1 && !c.use_sgs()) unported("idiss = 1 without a sub-grid scheme (sgsmodel = 1 or 2)");
  if (nl.getb("terrain_flag")) unported("terrain_flag = .true.");
  if (nl.geti("betaplane", 0) != 0) unported("betaplane = 1");
  for (const char* k : {"do_ib", "do_recycle_w", "do_recycle_s", "do_recycle_e", "do_recycle_n", "do_adapt_move"})
    if (nl.getb(k, false)) unported(std::string(k) + " = .true.");
  if (nl.geti("ipbl", 0) != 0) unported("ipbl /= 0");
  if (nl.geti("iconly", 0) != 0) unported("iconly = " + nl.gets("iconly", ""));
  if (nl.getb("do_lsnudge", false) && (nl.getb("do_lsforce_tv", false) || nl.getb("do_lsnudge_tv", false))) unported("do_lsnudge with do_lsforce_tv or do_lsnudge_tv");
  if (nl.getb("do_lsnudge", false)) c.nudging = read_nudging(nl);
  if (nl.geti("iprcl", 0) != 0) c.parcels = read_parcels(c, nl);
  if (c.cm1setup != 0 && c.cm1setup != 1) unported("cm1setup = " + std::to_string(c.cm1setup));
  if (c.cm1setup == 1 && (c.sgsmodel < 0 || c.sgsmodel > 2)) unported("sgsmodel = " + std::to_string(c.sgsmodel));
  if (c.icor < 0 || c.icor > 1) unported("icor = " + std::to_string(c.icor));
  if (c.irdamp < 0 || c.irdamp > 2) unported("irdamp = " + std::to_string(c.irdamp));
  if (c.lspgrad < 0 || c.lspgrad > 2) unported("lspgrad = " + std::to_string(c.lspgrad));
  if ((c.nudging.do_u || c.nudging.do_v || c.nudging.do_th) && c.irdamp == 1) c.irdamp = 2;   // param.F
  if ((c.nudging.do_u || c.nudging.do_v) && c.lspgrad != 0) unported("do_lsnudge_u or do_lsnudge_v with lspgrad /= 0");   // solve3.F changes ug, vg in time
  if (c.apmasscon < 0 || c.apmasscon > 1) unported("apmasscon = " + std::to_string(c.apmasscon));
  for (int v : {c.advwenos, c.advwenov})
    if (v < 0 || v > 2) unported("advwenos/advwenov = " + std::to_string(v));
  // the Fortran sets the orders to weno_order where WENO is on (wenocheck)
  auto order = [&](const std::string& kind, int weno) {
    const int h = nl.geti("hadvordr" + kind), v = nl.geti("vadvordr" + kind);
    if (h != v || h < 4 || h > 6) unported("hadvordr" + kind + " = " + std::to_string(h) + ", vadvordr" + kind + " = " + std::to_string(v) + " (only both 4, 5 or 6)");
    if (h != 5 && weno != 0) unported("hadvordr" + kind + " = " + std::to_string(h) + " with advweno" + kind + " = " + std::to_string(weno) + " (the Fortran would use order 5)");
    return h;
  };
  c.advords = order("s", c.advwenos);
  c.advordv = order("v", c.advwenov);
  c.weno_rain = nl.geti("weno_rain", 0) != 0;
  if (c.weno_rain && c.ptype != 5) unported("weno_rain without ptype = 5");
  if (c.weno_rain && c.advwenos != 0) throw std::runtime_error("cm1k: weno_rain needs advwenos = 0; with WENO for all scalars rain has it already");
  const auto [unstable, limit] = cfl_sum_limits(c.advords, c.advordv);
  c.cfl_sum_unstable = unstable;
  c.cfl_sum = nl.getr("cfl_sum", c.adapt_dt == 1 ? limit : 0.0_r);
  if (c.cfl_sum != 0.0_r) {
    if (c.adapt_dt != 1) throw std::runtime_error("cm1k: cfl_sum needs adapt_dt = 1");
    if (!(c.cfl_sum > 0.0_r && c.cfl_sum <= unstable))
      throw std::runtime_error("cm1k: cfl_sum must be 0 (the rule of CM1 before cm1-ucla b72a59e) or up to " + std::to_string(unstable) + ", the stability limit of this advection order");
  }
  // testcase_simple_phys.F: 10 nudges theta and qv with domain means, 14 has time-dependent forcing
  if (c.testcase == 10 || c.testcase == 14) unported("testcase = " + std::to_string(c.testcase));
  if (c.irdamp == 0) c.rdalpha = 0.0_r;   // param.F
  for (const char* k : {"do_lsforce", "do_qrfrc", "rad_clearsky"})
    if (nl.getb(k, false)) unported(std::string(k) + " = .true.");
  read_time_varying(c, nl);
  if (c.radopt != 2 && nl.getb("rad_fixed_sza", false)) throw std::runtime_error("cm1k: rad_fixed_sza needs radopt = 2");

  // the drag and the surface fluxes enter through the sub-grid scheme
  if (c.bbc != 1 && !c.use_sgs()) unported("bbc = " + std::to_string(c.bbc) + " without sgsmodel = 1 or 2");
  if (c.tbc != 1 && !c.use_sgs()) unported("tbc = " + std::to_string(c.tbc) + " without sgsmodel = 1 or 2");
  if (c.testcase == 13) unported("testcase = 13 (roughness that varies in x)");
  if (c.use_sgs()) c.sgs = read_sgs(c, nl);
  if (c.testcase == 20 && c.bbc != 3) throw std::runtime_error("cm1k: testcase = 20 (LBA) needs a surface model (sfcmodel = 5)");
  if (c.bbc == 3) c.surface = read_surface(c, nl);

  c.dolsw = (c.testcase >= 3 && c.testcase <= 7) || c.testcase == 16 || c.lsforce_tv;
  // DYCOMS-II RF01 (4) and RF02 (5) have their own radiation (radiation/cm1k_simplerad.hpp)
  if ((c.testcase == 4 || c.testcase == 5) && c.radopt != 0) throw std::runtime_error("cm1k: testcase = 4 and 5 need radopt = 0: they have their own radiation");
  if ((c.testcase == 4 || c.testcase == 5) && c.ptype != 5 && c.ptype != 6) unported("testcase = " + std::to_string(c.testcase) + " with ptype = " + std::to_string(c.ptype) + " (only 5 and 6)");
  // Sandu and Stevens (2011): the subsidence needs the surface pressure of the sounding
  const int isnd = nl.geti("isnd", 0), thl_qt = nl.geti("snd_thl_qt", isnd == 16 ? 1 : 0);
  if (c.testcase == 16 && isnd != 16) unported("testcase = 16 without isnd = 16");
  if (isnd == 16 && c.testcase != 16 && c.testcase != 17) unported("isnd = 16 with testcase = " + std::to_string(c.testcase) + " (only 16 and 17)");
  if (c.testcase == 20 && (isnd != 7 || thl_qt != 0)) unported("testcase = 20 without isnd = 7, or with snd_thl_qt = 1");
  if (isnd == 7 && c.testcase != 0 && c.testcase != 17 && c.testcase != 20) unported("isnd = 7 with testcase = " + std::to_string(c.testcase) + " (only 0, 17 and 20)");
  require_01("snd_thl_qt", thl_qt);
  if (thl_qt == 1 && isnd != 7 && isnd != 16) throw std::runtime_error("cm1k: snd_thl_qt = 1 needs a sounding from input_sounding (isnd = 7 or 16)");
  // (isnd = 16 always means theta_l and total water: param.F sets snd_thl_qt)
  if (isnd == 7 || isnd == 16) c.sounding = InputSounding::read(nl.input_path("input_sounding"), isnd == 16 || thl_qt == 1);
  if (c.sounding.thetal_qt && !c.sounding.empty() && c.ptype < 1) throw std::runtime_error("cm1k: a sounding in theta_l and total water needs ptype >= 1: it can have a cloud");

  const Real m = 1.0e-2_r, n = 1.0e6_r;
  switch (c.ptype) {
    case 0:
      c.numq = 1; c.qname = {"qv"}; c.qmag = {m};
      break;
    case 1:   // Kessler
      c.numq = 3; c.nqc = 2; c.nql1 = 2; c.nql2 = 3;
      c.qname = {"qv", "qc", "qr"}; c.qmag = {m, m, m};
      break;
    case 5:   // Morrison, constant droplet concentration
      c.numq = 10; c.nqc = 2; c.nql1 = 2; c.nql2 = 3; c.nqs1 = 4; c.nqs2 = 6;
      c.qname = {"qv", "qc", "qr", "qi", "qs", "qg", "nci", "ncs", "ncr", "ncg"};
      c.qmag = {m, m, m, m, m, m, n, n, n, n};
      c.ihail = nl.geti("ihail");
      c.irain = nl.geti("irain", 0);
      c.ndcnst = nl.getr("ndcnst");
      if (nl.geti("efall") != 0) unported("efall = 1");
      c.subcloud_homog = nl.getb("do_subcloud_homog", false);
      break;
    case 6:   // saturation adjustment; the liquid does not fall
      c.numq = 2; c.nqc = 2; c.nql1 = 2; c.nql2 = 2;
      c.qname = {"qv", "ql"}; c.qmag = {m, m};
      if (nl.getr("v_t") != 0.0_r) unported("ptype = 6 with v_t /= 0");
      break;
    default:
      unported("ptype = " + std::to_string(c.ptype));
  }
  if (c.ptype == 5) c.fallvel = nl.geti("output_fallvel", 0) >= 1;
  for (const char* n : {"sws", "svs", "sps", "srs", "sgs", "sus", "shs"})
    if (nl.geti(std::string("output_") + n, 0) >= 1) c.swaths.push_back(n);
  c.budgets = nl.geti("budgets", 0) != 0;
  c.tke_shear = nl.geti("tke_shear", 0);
  require_01("tke_shear", c.tke_shear);
  if (c.tke_shear == 1 && c.use_smagorinsky()) unported("tke_shear = 1 with sgsmodel = 2, which has no TKE");
  c.smag_cs = nl.getr("smag_cs", 0.0_r);
  c.smag_wall = nl.geti("smag_wall", 0);
  require_01("smag_wall", c.smag_wall);
  if (c.smag_cs != 0.0_r && !(c.smag_cs >= 0.01_r && c.smag_cs <= 1.0_r)) throw std::runtime_error("cm1k: smag_cs must be 0 (CM1's value) or from 0.01 to 1");
  if ((c.smag_cs != 0.0_r || c.smag_wall == 1) && !c.use_smagorinsky()) throw std::runtime_error("cm1k: smag_cs and smag_wall need sgsmodel = 2");
  c.rain_fall = nl.geti("rain_fall", 0);
  if (c.rain_fall < 0 || c.rain_fall > 2) unported("rain_fall = " + std::to_string(c.rain_fall));
  if (c.rain_fall != 0 && c.ptype != 5) unported("rain_fall without ptype = 5");
  c.rain_vent = nl.geti("rain_vent", 1);
  require_01("rain_vent", c.rain_vent);
  if (c.rain_vent != 1 && c.ptype != 5) unported("rain_vent without ptype = 5");
  c.drop_fall = nl.getr("drop_fall", 1.0_r);
  c.drop_law = nl.geti("drop_law", 0);
  require_01("drop_law", c.drop_law);
  c.auto_fac = nl.getr("auto_fac", 1.0_r);
  c.auto_nd = nl.getr("auto_nd", 0.0_r);
  if (!(c.drop_fall >= 0 && c.auto_fac >= 0 && c.auto_nd >= 0)) throw std::runtime_error("cm1k: drop_fall, auto_fac and auto_nd must not be negative");
  if (c.ptype != 5 && (c.drop_fall != 1 || c.drop_law != 0 || c.auto_fac != 1 || c.auto_nd != 0)) unported("drop_fall, drop_law, auto_fac or auto_nd without ptype = 5");
  if (c.irain != 0 && (c.auto_fac != 1 || c.auto_nd != 0)) unported("auto_fac or auto_nd without irain = 0");
  c.ft_qt_fac = nl.getr("ft_qt_fac", 1.0_r);
  if (!(c.ft_qt_fac >= 0)) throw std::runtime_error("cm1k: ft_qt_fac must not be negative");
  if (c.ft_qt_fac != 1 && isnd != 15) unported("ft_qt_fac without isnd = 15");
  c.fix_first_dt = c.adapt_dt == 1 && nl.geti("fix_first_dt", 1) != 0;   // on since cm1-ucla b3d799c (29 Dec 2026)
  c.fix_wdiff = nl.geti("fix_wdiff", 0) != 0;
  c.fix_free_slip = nl.geti("fix_free_slip", 1) != 0;   // on since cm1-ucla 1915afa (22 Dec 2026)
  c.fix_calm_znt = nl.geti("fix_calm_znt", 1) != 0;
  c.fix_cloud_start = !c.sounding.empty() && c.sounding.thetal_qt && nl.geti("fix_cloud_start", 1) != 0;   // theta_l soundings have a cloud; on since cm1-ucla f18f4d5 (22 Dec 2026)
  c.fix_clip_water = c.ptype == 5 && nl.geti("fix_clip_water", 1) != 0;   // Morrison only; on since cm1-ucla c07c3ce (23 Dec 2026)
  c.fix_mp_rounding = nl.geti("fix_mp_rounding", 0) != 0;
  if (c.fix_mp_rounding && c.ptype != 5 && c.ptype != 6) unported("fix_mp_rounding without ptype = 5 or 6");
  if (c.fix_mp_rounding && c.subcloud_homog) unported("fix_mp_rounding with do_subcloud_homog");
  c.fix_water_mass = nl.geti("fix_water_mass", 0) != 0;
  if (c.fix_water_mass && c.ps_tv) throw std::runtime_error("cm1k: fix_water_mass cannot be used with do_ps_tv, whose air leaves with its vapour");
  c.fix_top_subsidence = nl.geti("fix_top_subsidence", !c.dolsw ? 0 : c.lsnudge_tv ? 2 : 1);   // as cm1-ucla since 95bec57 (25 Dec 2026)
  if (c.fix_top_subsidence < 0 || c.fix_top_subsidence > 2) throw std::runtime_error("cm1k: fix_top_subsidence must be 0, 1 or 2");
  if (c.fix_top_subsidence == 2 && !c.lsnudge_tv) throw std::runtime_error("cm1k: fix_top_subsidence = 2 takes the air above the top from lsnudge_tv.dat: it needs do_lsnudge_tv (the rates may be 0)");
  c.maps_frq = std::max(0.0, nl.getd("maps_frq", 0));
  c.fix_bomex_cooling = nl.geti("fix_bomex_cooling", 0) != 0;
  if (c.fix_bomex_cooling && c.testcase != 3) throw std::runtime_error("cm1k: fix_bomex_cooling needs testcase = 3");
  c.homog_vapour = nl.geti("homog_vapour", 1) != 0;
  c.fix_homog_means = nl.geti("fix_homog_means", 0) != 0 || !c.homog_vapour;   // the cooling alone is always added directly
  if (!c.homog_vapour && !c.subcloud_homog) throw std::runtime_error("cm1k: homog_vapour = 0 needs do_subcloud_homog = .true.");
  // param.F checks rad_full_sun whatever radopt is
  if (const int fs = nl.geti("rad_full_sun", 1); fs != 0 && fs != 1)
    throw std::runtime_error("cm1k: rad_full_sun must be 0 (stock RRTMG) or 1 (corrected), not " + std::to_string(fs));
  if (c.radopt != 0) c.radiation = read_radiation(c, nl);
  else for (const char* k : {"do_sun_tv", "do_rad_tv", "sfc_albedo", "sfc_emiss", "co2_ppm", "ch4_ppm", "n2o_ppm", "rad_rcemip_ozone", "rad_no_cfc"})
    if (std::string(k).rfind("do_", 0) == 0 ? nl.getb(k, false) : nl.has(k)) throw std::runtime_error(std::string("cm1k: ") + k + " needs radopt = 2");
  return c;
}

Bounds Bounds::make(const Decomp& d, int nz) {
  Bounds b;
  b.ni = d.ni; b.nj = d.nj; b.nk = nz;
  b.ib = 1 - b.ngxy; b.ie = b.ni + b.ngxy;
  b.jb = 1 - b.ngxy; b.je = b.nj + b.ngxy;
  b.kb = 1 - b.ngz;  b.ke = b.nk + b.ngz;
  return b;
}

} // namespace cm1k
