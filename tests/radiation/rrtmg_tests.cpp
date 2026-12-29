// RRTMG against the Fortran on a few columns, and its place in the time step.

#include "cm1k_testing.hpp"
#include "rrtmg_replay.hpp"

#include "driver/cm1k_model.hpp"
#include "init/cm1k_init.hpp"
#include "radiation/cm1k_radiation.hpp"
#include "surface/cm1k_surface.hpp"

#include <catch2/catch.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

using namespace cm1k;

namespace {

const std::string kData = CM1K_RRTMG_TEST_DATA_DIR;
const std::vector<std::string> kCases{"supercell", "supercell_young", "rico_day", "rico_night"};
std::string golden(const std::string& name) { return kData + "/" + name + (sizeof(Real) == 4 ? "_sp" : "_dp"); }

Radiation& radiation(Model& m) {
  for (const auto& p : m.processes())
    if (auto* r = dynamic_cast<Radiation*>(p.get())) return *r;
  throw std::runtime_error("no radiation");
}

struct UseData { UseData() { setenv("CM1K_RRTMG_DATA_DIR", kData.c_str(), 1); } } use_data;

} // namespace

TEST_CASE("RRTMG reproduces the Fortran", "[rrtmg]") {
  const auto name = GENERATE(from_range(kCases));
  CAPTURE(name);
  testing::RrtmgCase c(golden(name));
  c.run(c.make(kData));
  const auto diffs = c.compare();
  REQUIRE(diffs.size() == 31);
  // The bits are the same in single precision everywhere, and in double
  // precision on a CPU; a GPU has its own double-precision functions.
  const bool bits = sizeof(Real) == 4 || std::is_same_v<ExeSpace, Kokkos::DefaultHostExecutionSpace>;
  for (const auto& d : diffs) {
    CAPTURE(d.name, d.rel(), d.ndiff);
    if (bits) REQUIRE(d.ndiff == 0);
    else REQUIRE(d.rel() < 1.0e-9);
  }
  const auto olr = std::find_if(diffs.begin(), diffs.end(), [](const auto& d) { return d.name == "olr"; });
  REQUIRE(olr->max_ref > 200.0);
}

TEST_CASE("All the sunlight arrives", "[rrtmg]") {
  // The Fortran loses the light of five bands if the model top is below 191 hPa, as in RICO; full_sun gives it back
  for (const std::string name : {"rico_day", "supercell"}) {
    CAPTURE(name);
    testing::RrtmgCase a(golden(name)), b(golden(name));
    b.opt.full_sun = true;
    a.run(a.make(kData));
    b.run(b.make(kData));
    const bool low = name == "rico_day";
    const auto coszen = a.get2("coszen").to_host();
    const auto toa = a.sw.swdnt.to_host(), toa_full = b.sw.swdnt.to_host(), gsw = a.sw.gsw.to_host(), gsw_full = b.sw.gsw.to_host();
    for (int j = 1; j <= 4; ++j)
      for (int i = 1; i <= 4; ++i) {
        const double sun = double(a.solcon)*double(coszen(i, j));
        REQUIRE(toa_full(i, j) == Approx(sun).epsilon(2.0e-5));
        REQUIRE(toa(i, j) == Approx(low ? (1.0 - 0.07205)*sun : sun).epsilon(2.0e-4));
        if (low) REQUIRE(gsw_full(i, j) > gsw(i, j));
        else REQUIRE(gsw_full(i, j) == gsw(i, j));
      }
  }
}

TEST_CASE("The size of the blocks does not matter", "[rrtmg]") {
  const std::string name = GENERATE("supercell", "rico_day");
  CAPTURE(name);
  testing::RrtmgCase a(golden(name)), b(golden(name));
  a.run(a.make(kData, 16));
  for (const int ncol : {1, 5}) {
    b.run(b.make(kData, ncol));
    const std::vector<std::pair<FArray3, FArray3>> heating{{a.lw.lwten, b.lw.lwten}, {a.sw.swten, b.sw.swten}};
    for (const auto& [x, y] : heating) {
      const auto p = x.to_host(), q = y.to_host();
      int bad = 0;
      for (int k = 1; k <= a.nk; ++k) for (int j = 1; j <= 4; ++j) for (int i = 1; i <= 4; ++i) bad += p(i, j, k) != q(i, j, k);
      REQUIRE(bad == 0);
    }
  }
}

TEST_CASE("Clear-sky heating of each block, and the options of cm1k", "[rrtmg]") {
  testing::RrtmgCase a(golden("rico_day")), b(golden("rico_day"));
  a.run(a.make(kData));
  b.opt.clear_sky = true;
  const FArray3 lw("lw", {1, 1, 1}, {b.opt.ni, b.opt.nj, b.nk}), sw("sw", {1, 1, 1}, {b.opt.ni, b.opt.nj, b.nk});
  b.run(b.make(kData, 5), [&](const rrtmg::Columns& x) {
    Kokkos::parallel_for("keep", Kokkos::RangePolicy<ExeSpace>(0, x.n), KOKKOS_LAMBDA(int c) {
      for (int k = 1; k <= x.nk; ++k) { lw(x.i(c), x.j(c), k) = x.lwtenc(c, k); sw(x.i(c), x.j(c), k) = x.swtenc(c, k); }
    });
  });
  const std::pair<FArray3, FArray3> pairs[] = {{a.lw.lwten, b.lw.lwten}, {a.sw.swten, b.sw.swten}, {a.lw.lwtenc, lw}, {a.sw.swtenc, sw}};
  for (const auto& [x, y] : pairs) {
    const auto p = x.to_host(), q = y.to_host();
    int bad = 0;
    for (int k = 1; k <= b.nk; ++k) for (int j = 1; j <= b.opt.nj; ++j) for (int i = 1; i <= b.opt.ni; ++i) bad += p(i, j, k) != q(i, j, k);
    REQUIRE(bad == 0);
  }
  // the sun at the horizon: swddir has the factor coszen, so the beam on a surface that faces the sun is bounded (cm1-ucla 6)
  for (const Real cosz : {1.0e-6_r, 1.0e-3_r, 0.02_r}) {
    testing::RrtmgCase h(golden("rico_day"));
    h.get2("coszen").fill(cosz);
    h.run(h.make(kData));
    const auto ni = h.sw.swddni.to_host();
    for (int j = 1; j <= h.opt.nj; ++j) for (int i = 1; i <= h.opt.ni; ++i) REQUIRE((ni(i, j) >= 0 && ni(i, j) <= 1500));
  }
  // a layer of stratospheric pressure below tropospheric ones
  testing::RrtmgCase odd(golden("rico_day"));
  const auto p = odd.get3("p3d");
  Kokkos::parallel_for(Kokkos::RangePolicy<ExeSpace>(0, 1), KOKKOS_LAMBDA(int) { p(2, 2, 5) = 9000.0_r; });
  REQUIRE_THROWS_WITH(odd.run(odd.make(kData)), Catch::Contains("96 hPa"));
}

TEST_CASE("Missing and damaged tables are refused on every rank", "[rrtmg]") {
  const Config c = Config::from_namelist(testing::rico_case(18, 16));
  const Decomp d = testing::decomp(c.nx, c.ny);
  testing::RrtmgCase x(golden("rico_night"));
  auto opt = x.opt;
  opt.ni = d.ni; opt.nj = d.nj;
  opt.data_dir = kData + "/nowhere";
  REQUIRE_THROWS_WITH(rrtmg::Rrtmg(opt, d), Catch::Contains("RRTMG_LW_DATA"));
  const std::string dir = "rrtmg_tests_bad_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs);
  if (d.myid == 0) {
    REQUIRE(std::system(("mkdir -p " + dir).c_str()) == 0);
    std::ifstream in(kData + "/RRTMG_LW_DATA", std::ios::binary);
    std::string s((std::istreambuf_iterator<char>(in)), {});
    std::ofstream(dir + "/RRTMG_LW_DATA", std::ios::binary) << s.substr(0, s.size()/2);
  }
#ifdef CM1K_HAVE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  opt.data_dir = dir;
  REQUIRE_THROWS(rrtmg::Rrtmg(opt, d));
  opt.data_dir = kData;
  rrtmg::Rrtmg good(opt, d);
  REQUIRE_THROWS(good.set_background({900, 800}, {280, 270}, {0.01_r}));
  REQUIRE_THROWS(good.set_background({800, 900}, {280, 270}, {0.01_r, 0.01_r}));
#ifdef CM1K_HAVE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  if (d.myid == 0) std::filesystem::remove_all(dir);
}

TEST_CASE("The ozone of RCEMIP", "[rrtmg]") {
  rrtmg::Profiles f;
  f.rcemip_ozone = true;
  auto ppm = [](double p) { return 3.6478*std::pow(p, 0.83209)*std::exp(-p/11.3515); };
  // layer means against a fine sum, as volume mixing ratio, also in the layer that ends at p = 0
  for (const auto& [p1, p2] : std::vector<std::pair<double, double>>{{1000.0, 990.0}, {100.0, 96.0}, {12.0, 8.0}, {8.0, 4.0}, {4.0, 0.0}}) {
    double sum = 0;
    for (int n = 0; n < 2000; ++n) sum += ppm(p2+(n+0.5)/2000*(p1-p2))/2000;
    REQUIRE(double(f.ozone(Real(p1), Real(p2))*rrtmg::kAmdo)*1.0e6 == Approx(sum).epsilon(0.01));
  }
  // it reaches the fluxes: other ozone, other sunlight at the ground
  testing::RrtmgCase a(golden("rico_day")), b(golden("rico_day"));
  b.opt.rcemip_ozone = true;
  a.run(a.make(kData)); b.run(b.make(kData));
  const auto x = a.sw.swdnbc.to_host(), y = b.sw.swdnbc.to_host();
  REQUIRE(x(1, 1) != y(1, 1));
  REQUIRE(double(y(1, 1)) == Approx(double(x(1, 1))).epsilon(0.05));
}

TEST_CASE("Layers above a high model top", "[rrtmg]") {
  REQUIRE(rrtmg::lw_nlayers(74, 1000.0_r) == 74 + 3);   // as the Fortran
  REQUIRE(rrtmg::lw_nlayers(74, 607.0_r) == 74 + 2);    // RCEMIP, 33 km at 300 K: as the Fortran
  REQUIRE(rrtmg::lw_nlayers(74, 560.0_r) == 74 + 2);    // the Fortran would have one and divide by zero
  const Config c = Config::from_namelist(testing::rico_case(18, 16));
  const Decomp d = testing::decomp(c.nx, c.ny);
  rrtmg::Rrtmg::Options o;
  o.ni = d.ni; o.nj = d.nj; o.nk = 74; o.g = 9.81_r; o.data_dir = kData;
  o.p_top = 607.0_r;
  REQUIRE_NOTHROW(rrtmg::Rrtmg(o, d));
  o.p_top = 440.0_r;
  REQUIRE_THROWS_WITH(rrtmg::Rrtmg(o, d), Catch::Contains("4.5 hPa"));
}

TEST_CASE("The sun", "[radiation]") {
  Config::Radiation o = Config::from_namelist(testing::rico_case(18, 16)).radiation;
  // 20 December, 18 N, 61.5 W: the sun is highest (48.6 degrees) at about 16:04 UTC and sets at about 21:37 UTC
  auto cosz = [&](double hour) { return double(sun_at(o, 7, (hour - 16.0)*3600.0, 0.0_r).coszen); };
  REQUIRE(sun_at(o, 7, 0.0, 0.0_r).declin == Approx(-23.4*M_PI/180.0).epsilon(0.01));
  REQUIRE(cosz(16.07) == Approx(std::sin(48.6*M_PI/180.0)).epsilon(0.005));
  REQUIRE(cosz(16.07) > cosz(15.5));
  REQUIRE(cosz(16.07) > cosz(16.6));
  REQUIRE(cosz(21.4) > 0.0);
  REQUIRE(cosz(21.8) < 0.0);
  REQUIRE(cosz(40.0) == Approx(cosz(16.0)).epsilon(0.001));
  REQUIRE(sun_at(o, 7, 0.0, 0.0_r).solcon == Approx(1414.0).epsilon(0.005));    // near perihelion
  // the hour angle is that of the middle of the interval, the date that of its start
  REQUIRE(sun_at(o, 7, 0.0, 600.0_r).coszen == Approx(sun_at(o, 7, 300.0, 0.0_r).coszen).epsilon(2.0e-6));
  REQUIRE(sun_at(o, 7, 0.0, 600.0_r).declin == sun_at(o, 7, 0.0, 0.0_r).declin);
  const Sun fixed = sun_at(o, 8, 12345.0, 60.0_r);
  REQUIRE(fixed.solcon == 650.83_r);
  REQUIRE(fixed.coszen == Approx(std::cos(50.5*M_PI/180.0)));
  // the start minute and second count (cm1-ucla since e640474): a start 30 min 36 s later has the sun of 1836 s later
  Config::Radiation late = o;
  late.minute += 30; late.second += 36;
  REQUIRE(sun_at(late, 7, 0.0, 0.0_r).coszen == Approx(sun_at(o, 7, 1836.0, 0.0_r).coszen).epsilon(1.0e-5));
  REQUIRE(sun_at(late, 7, 0.0, 0.0_r).coszen != sun_at(o, 7, 0.0, 0.0_r).coszen);
  // rad_fixed_sza: the insolation of RCEMIP, 409.6 W/m2, at any time
  Namelist rce = testing::rico_case(18, 16);
  for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"rad_fixed_sza", ".true."}, {"rad_sza_deg", "42.05"}, {"rad_fixed_solcon", "551.58"}}) rce.set(k, v);
  for (const double t : {0.0, 40000.0}) {
    const Sun s = sun_at(Config::from_namelist(rce).radiation, 7, t, 60.0_r);
    REQUIRE(s.solcon == 551.58_r);
    REQUIRE(s.solcon*s.coszen == Approx(409.6).epsilon(1.0e-4));
  }
  rce.set("rad_fixed_solcon", "0.0");                                             // the date's solar flux
  REQUIRE(sun_at(Config::from_namelist(rce).radiation, 7, 0.0, 60.0_r).solcon == sun_at(o, 7, 0.0, 60.0_r).solcon);
  // all the sunlight unless rad_full_sun = 0
  REQUIRE(o.full_sun);
  Namelist stock = testing::rico_case(18, 16);
  stock.set("rad_full_sun", "0");
  REQUIRE_FALSE(Config::from_namelist(stock).radiation.full_sun);
}

TEST_CASE("When radiation is called", "[radiation]") {
  REQUIRE(Radiation::next_call_after(0, 0.0, 3.0_r, 9.0_r) == 9.0);
  REQUIRE(Radiation::next_call_after(2, 6.0, 3.0_r, 9.0_r) == 9.0);
  REQUIRE(Radiation::next_call_after(3, 9.0, 3.0_r, 9.0_r) == 18.0);
  REQUIRE(Radiation::next_call_after(4, 12.0, 3.0_r, 9.0_r) == 18.0);
  REQUIRE(Radiation::next_call_after(7, 7.0, 3.0_r, 2.0_r) == 8.0);              // the time step changed
}

TEST_CASE("Options of the radiation that are not ported are refused", "[radiation]") {
  auto fails = [](std::vector<std::pair<const char*, const char*>> kv) {
    Namelist nl = testing::rico_case(18, 16);
    for (const auto& x : kv) nl.set(x.first, x.second);
    try { Config::from_namelist(nl); } catch (const std::exception&) { return true; }
    return false;
  };
  REQUIRE_FALSE(fails({}));
  REQUIRE(fails({{"radopt", "1"}}));
  REQUIRE(fails({{"dtrad", "0.0"}}));
  REQUIRE(fails({{"rad_fixed_sza", ".true."}, {"rad_sza_deg", "90.0"}}));
  REQUIRE(fails({{"rad_fixed_sza", ".true."}, {"rad_sza_deg", "-1.0"}}));
  REQUIRE(fails({{"rad_fixed_sza", ".true."}, {"rad_sza_deg", "42.05"}, {"do_sun_tv", ".true."}}));
  REQUIRE(fails({{"radopt", "0"}, {"rad_rcemip_ozone", "1"}}));
  REQUIRE(fails({{"rad_clearsky", ".true."}}));
  REQUIRE(fails({{"month", "13"}}));
  REQUIRE(fails({{"bbc", "1"}, {"sfcmodel", "0"}}));
}

TEST_CASE("A model that asks for radiation needs the process", "[radiation]") {
  struct Other : Process {
    explicit Other(std::string r) : r(std::move(r)) {}
    std::string name() const override { return r; }
    std::string role() const override { return r; }
    std::string r;
  };
  const Config c = Config::from_namelist(testing::rico_case(18, 16));
  Model m(c, testing::decomp(c.nx, c.ny));
  for (const char* r : {"sgs", "surface", "microphysics"}) m.add(std::make_unique<Other>(r));
  REQUIRE_THROWS_WITH(m.require_complete(), Catch::Contains("radiation"));
  m.add(std::make_unique<Other>("radiation"));
  REQUIRE_NOTHROW(m.require_complete());
}

TEST_CASE("Radiation in the time step: schedule, heating, any decomposition", "[radiation]") {
  const Namelist nl = testing::rico_case(18, 16);
  const Config c = Config::from_namelist(nl);
  const InitConfig ic = InitConfig::from_namelist(nl, c);
  Model m(c, testing::decomp(c.nx, c.ny)), one(c, Decomp::serial(c.nx, c.ny));
  for (Model* x : {&m, &one}) {
    x->add_default_processes();
    initialize_case(*x, ic);
    REQUIRE(radiation(*x).calls() == 1);
    REQUIRE(radiation(*x).next_call() == 9.0);
    for (int n = 1; n <= 7; ++n) {
      x->step();
      REQUIRE(radiation(*x).calls() == 1 + n/3);
    }
  }
#ifdef CM1K_HAVE_PNETCDF
  REQUIRE(m.restart_checksums() == one.restart_checksums());
#endif
  // a state dump can be written and continued
  {
    const std::string dump = "rrtmg_tests_dump_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(m.decomp().numprocs);
    m.write_dump(dump);
#ifdef CM1K_HAVE_MPI
    MPI_Barrier(MPI_COMM_WORLD);                  // load_dump looks for the files of rank 0
#endif
    Model again(c, testing::decomp(c.nx, c.ny));
    again.add_default_processes();
    again.load_dump(dump, 7);
    REQUIRE(radiation(again).next_call() == radiation(m).next_call());
    for (Model* x : {&m, &again}) for (int n = 0; n < 3; ++n) x->step();
    REQUIRE(radiation(again).calls() == 1);
#ifdef CM1K_HAVE_PNETCDF
    const auto x = m.restart_checksums(), y = again.restart_checksums();
    for (const char* n : {"ua", "va", "wa", "tha", "qa_qv", "lwten", "swten", "olr"}) REQUIRE(x.at(n) == y.at(n));
#endif
#ifdef CM1K_HAVE_MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif
    if (m.decomp().myid == 0) std::filesystem::remove_all(dump);
  }
  // a tropical winter noon under a nearly clear sky
  const auto olr = radiation(m).longwave().olr.to_host(), gsw = radiation(m).shortwave().gsw.to_host();
  const auto sw = radiation(m).shortwave().swten.to_host(), lw = radiation(m).longwave().lwten.to_host();
  const auto& b = m.grid().b;
  for (int j = 1; j <= b.nj; ++j)
    for (int i = 1; i <= b.ni; ++i) {
      REQUIRE((olr(i, j) > 220 && olr(i, j) < 320));
      REQUIRE((gsw(i, j) > 400 && gsw(i, j) < 950));
      for (int k = 1; k <= b.nk; ++k) {
        REQUIRE(sw(i, j, k) > 0);
        REQUIRE(std::fabs(lw(i, j, k))*86400 < 100);
      }
    }
}

TEST_CASE("Heating and cloud paths per mass of dry air", "[radiation]") {
  // the state at the start, with cloud, and each correction alone
  auto start = [](const char* heating, const char* clouds) {
    Namelist nl = testing::rico_case(18, 16);
    nl.set("fix_rad_heating", heating); nl.set("fix_rad_clouds", clouds);
    const Config c = Config::from_namelist(nl);
    auto m = std::make_unique<Model>(c, testing::decomp(c.nx, c.ny));
    m->add_default_processes();
    initialize_case(*m, InitConfig::from_namelist(nl, c));
    const auto qa = m->state().qa, q3d = m->state().q3d;
    const int nqc = c.nqc;
    const auto& b = m->grid().b;
    Kokkos::parallel_for(box3(b.ib, b.ie, b.jb, b.je, 14, 20), KOKKOS_LAMBDA(int i, int j, int k) { q3d(i, j, k, nqc) = qa(i, j, k, nqc) = 1.0e-4_r; });
    radiation(*m).call(*m);
    return m;
  };
  const auto old = start("0", "0"), heat = start("1", "0"), cloud = start("0", "1");
  const auto& b = old->grid().b;
  const auto qa = old->state().qa;
  const int nqv = old->config().nqv;
  const FArray3 vapour("vapour", {1, 1, 1}, {b.ni, b.nj, b.nk});
  Kokkos::parallel_for(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) { vapour(i, j, k) = qa(i, j, k, nqv); });
  const auto qv = vapour.to_host();
  const auto l0 = radiation(*old).longwave().lwten.to_host(), l1 = radiation(*heat).longwave().lwten.to_host();
  const auto s0 = radiation(*old).shortwave().swten.to_host(), s1 = radiation(*heat).shortwave().swten.to_host();
  const auto g0 = radiation(*old).shortwave().gsw.to_host(), g1 = radiation(*heat).shortwave().gsw.to_host(), g2 = radiation(*cloud).shortwave().gsw.to_host();
  // the pressure difference of a thin layer near the surface has few digits in single precision
  const double eps = sizeof(Real) == 4 ? 1.0e-3 : 1.0e-9;
  for (int j = 1; j <= b.nj; ++j)
    for (int i = 1; i <= b.ni; ++i) {
      for (int k = 1; k <= b.nk; ++k) {
        REQUIRE(double(l1(i, j, k)) == Approx(double(l0(i, j, k))*(1.0 + double(qv(i, j, k)))).epsilon(eps));
        REQUIRE(double(s1(i, j, k)) == Approx(double(s0(i, j, k))*(1.0 + double(qv(i, j, k)))).epsilon(eps));
      }
      REQUIRE(g1(i, j) == g0(i, j));             // the fluxes do not change
      REQUIRE(g2(i, j) > g0(i, j));              // about 1.5% less cloud water, more light at the surface
      REQUIRE(double(g2(i, j)) < 1.02*double(g0(i, j)));
    }
}

TEST_CASE("The sounding above the model top", "[radiation][sounding]") {
  const Config c = Config::from_namelist(testing::ss11_case(8, 8));
  const Constants k = Constants::make(c.testcase);
  const InputSounding& s = c.sounding;
  const Real top = 3570.0_r, pitop = std::pow(0.65_r, k.rovcp);
  const Background b = background_above(s, k, top, pitop);
  REQUIRE(b.p.size() == 9);                       // the model top and the 8 levels above it
  REQUIRE(b.saturated == 0);
  REQUIRE(double(b.p[0]) == Approx(650.0));
  for (std::size_t n = 1; n < b.p.size(); ++n) {
    const std::size_t l = s.z.size()-b.p.size()+n;
    REQUIRE(double(b.t[n]) == Approx(double(s.thl[l])*std::pow(double(b.p[n])/1000.0, double(k.rovcp))).epsilon(1e-4));
    REQUIRE(b.q[n] == s.qt[l]);
    const double z1 = n == 1 ? double(top) : double(s.z[l - 1]), h = double(k.rd)*0.5*double(b.t[n]+b.t[n - 1])/double(k.g);
    REQUIRE(std::log(double(b.p[n - 1]/b.p[n])) == Approx((double(s.z[l])-z1)/h).epsilon(0.03));   // hydrostatic
  }
  InputSounding wet = s;
  wet.qt[17] = 0.02_r;                            // far more than the air at 8 km can hold
  const Background w = background_above(wet, k, top, pitop);
  REQUIRE(w.saturated == 1);
  REQUIRE(w.q[6] < 0.75_r*wet.qt[17]);
  REQUIRE(w.t[6] > b.t[6]);
  REQUIRE_THROWS(background_above(s, k, 14000.0_r, 0.6_r));   // nothing above
  wet.qt[17] = 0.2_r;
  REQUIRE_THROWS(background_above(wet, k, top, pitop));
  wet = s;
  wet.thl[17] = 900.0_r;
  REQUIRE_THROWS(background_above(wet, k, top, pitop));
}

#ifdef CM1K_HAVE_PNETCDF
TEST_CASE("The transition case: any decomposition, exact restart, SST and subsidence of the time", "[radiation][ss11][restart]") {
  const Namelist nl = testing::ss11_case(18, 16);
  Config c = Config::from_namelist(nl);
  const InitConfig ic = InitConfig::from_namelist(nl, c);
  const Decomp d = testing::decomp(c.nx, c.ny), s = Decomp::serial(c.nx, c.ny);
  const std::string path = "rrtmg_tests_ss11_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs) + ".nc";
  Model m(c, d), one(c, s);
  for (Model* x : {&m, &one}) { x->add_default_processes(); initialize_case(*x, ic); }
  for (int n = 0; n < 4; ++n) for (Model* x : {&m, &one}) x->step();
  m.write_restart(path);
  for (int n = 0; n < 4; ++n) for (Model* x : {&m, &one}) x->step();
  const auto end = m.restart_checksums();
  REQUIRE(end == one.restart_checksums());
  REQUIRE(m.fields().f2.at("tsk").to_host()(1, 1) == ss11_sst(Real(m.mtime())));
  REQUIRE(m.fields().f2.at("tsk_rad").to_host()(1, 1) < m.fields().f2.at("tsk").to_host()(1, 1));
  for (const Decomp& to : {d, s}) {
    Model again(c, to);
    again.add_default_processes();
    again.load_restart(path);
    for (int n = 0; n < 4; ++n) again.step();
    REQUIRE(again.restart_checksums() == end);
  }
  c.sounding.qt.back() *= 2.0_r;                  // another atmosphere above the model top: refused
  Model other(c, d);
  other.add_default_processes();
  REQUIRE_THROWS(other.load_restart(path));
  MPI_Barrier(MPI_COMM_WORLD);
  if (d.myid == 0) std::remove(path.c_str());
}

// What a production run switches on, together: radiation, Morrison with
// Seifert-Beheng rain, adaptive step, moving grid, sfcmodel = 3, both totals of rain
TEST_CASE("All physics on a moving grid with an adaptive step: restart files on any decomposition", "[radiation][restart]") {
  Namelist nl = testing::rico_case(18, 16);
  const std::pair<const char*, const char*> kv[] = {{"adapt_dt", "1"}, {"dtrad", "2.0"}, {"irain", "1"}, {"sfcmodel", "3"}, {"tconfig", "2"},
    {"imove", "1"}, {"umove", "-6.0"}, {"vmove", "-3.8"}, {"output_rain", "1"}, {"rad_full_sun", "1"}, {"statfrq", "7.0"},
    {"viscosity", "0.0"}, {"pr_num", "1.0"},
    {"budgets", "1"}, {"dodomaindiag", ".true."}, {"diagfrq", "60.0"}, {"output_sws", "1"}, {"output_sps", "1"}, {"output_shs", "1"}, {"output_fallvel", "1"},
    {"output_radten", "1"}, {"output_radten_cldfra", "1"}, {"rad_index_seeds", "1"}};
  for (const auto& x : kv) nl.set(x.first, x.second);
  const Config c = Config::from_namelist(nl);
  const InitConfig ic = InitConfig::from_namelist(nl, c);
  const Decomp d = testing::decomp(c.nx, c.ny), s = Decomp::serial(c.nx, c.ny);
  const std::string path = "rrtmg_tests_restart_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs) + ".nc";
  Model m(c, d);
  m.add_default_processes();
  initialize_case(m, ic);
  for (const char* n : {"rain", "rain2"}) {              // a wet spot to move
    const auto a = m.fields().f2.at(n);
    const int i0 = d.myi1 - 1, j0 = d.myj1 - 1;
    Kokkos::parallel_for(box2(1, d.ni, 1, d.nj), KOKKOS_LAMBDA(int i, int j) { a(i, j) = i0+i == 9 && j0+j == 8 ? 1.0_r : 0.0_r; });
  }
  for (int n = 0; n < 5; ++n) m.step();
  const double last = m.time().last_dt();
  m.write_restart(path);
  for (int n = 0; n < 6; ++n) m.step();
  const auto end = m.restart_checksums();
  REQUIRE(end.count("rain2") == 1);
  REQUIRE(end.at("rain2") != end.at("rain"));
  for (const char* n : {"sws2", "sps", "shs2", "vtr", "cldfra", "column budget_part1", "column swtenc_mean", "column cldfra_mean"}) { INFO(n); REQUIRE(end.count(n) == 1); }
  for (const Decomp& to : {d, s}) {
    Model again(c, to);
    again.add_default_processes();
    again.load_restart(path);
    REQUIRE(again.time().last_dt() == last);
    for (int n = 0; n < 6; ++n) again.step();
    REQUIRE(again.mtime() == m.mtime());
    REQUIRE(radiation(again).next_call() == radiation(m).next_call());
    // sums over the domain differ in the last bits with the number of ranks
    auto sums = again.restart_checksums(), expect = end;
    if (to.numprocs != d.numprocs)
      for (auto* x : {&sums, &expect}) std::erase_if(*x, [](const auto& e) { return e.first.find("budget") != std::string::npos || e.first.find("_mean") != std::string::npos; });
    for (const auto& [n, v] : expect) { INFO(n); REQUIRE(sums[n] == v); }
    REQUIRE(sums.size() == expect.size());
  }
  MPI_Barrier(MPI_COMM_WORLD);
  if (d.myid == 0) std::remove(path.c_str());
}
#endif
