// RRTMG against the Fortran on a few columns, and its place in the time step.

#include "cm1k_testing.hpp"
#include "rrtmg_replay.hpp"

#include "driver/cm1k_model.hpp"
#include "init/cm1k_init.hpp"
#include "radiation/cm1k_radiation.hpp"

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

// RICO on 18 x 16 x 60 points with the surface, turbulence, Morrison and RRTMG every 9 s (3 steps)
Namelist rico(int nx, int ny) {
  Namelist nl = testing::dry_case(nx, ny, 60);
  const std::pair<const char*, const char*> kv[] = {
    {"testcase", "7"}, {"isnd", "20"}, {"iwnd", "11"}, {"iinit", "0"}, {"irandp", "1"}, {"iorigin", "1"}, {"ibalance", "0"},
    {"stretch_z", "0"}, {"icor", "1"}, {"lspgrad", "2"}, {"fcor", "0.449e-4"}, {"dz", "60.0"}, {"ptype", "5"}, {"ihail", "0"},
    {"irain", "0"}, {"iautoc", "0"}, {"ndcnst", "70.0"}, {"efall", "0"}, {"cm1setup", "1"}, {"sgsmodel", "1"}, {"tconfig", "1"}, {"ramp_sgs", "0"},
    {"ramp_time", "1800.0"}, {"doimpl", "1"}, {"bcturbs", "1"}, {"horizturb", "0"}, {"bbc", "3"}, {"sfcmodel", "1"},
    {"isfcflx", "1"}, {"cecd", "3"}, {"set_flx", "0"}, {"set_znt", "0"}, {"set_ust", "0"}, {"cnstcd", "0.001229"},
    {"cnstce", "0.001133"}, {"cnst_shflx", "0.0"}, {"cnst_lhflx", "0.0"}, {"cnst_znt", "0.0"}, {"cnst_ust", "0.0"},
    {"isftcflx", "0"}, {"tsk0", "299.8"}, {"initsfc", "1"}, {"oceanmodel", "1"}, {"lu0", "16"}, {"pertflx", "0"}, {"xland0", "2.0"},
    {"radopt", "2"}, {"dtrad", "9.0"}, {"ctrlat", "18.0"}, {"ctrlon", "-61.5"}, {"year", "2004"}, {"month", "12"}, {"day", "20"},
    {"hour", "16"}, {"minute", "0"}, {"second", "0"}};
  for (const auto& x : kv) nl.set(x.first, x.second);
  return nl;
}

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

TEST_CASE("Missing and damaged tables are refused on every rank", "[rrtmg]") {
  const Config c = Config::from_namelist(rico(18, 16));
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

TEST_CASE("The sun", "[radiation]") {
  Config::Radiation o = Config::from_namelist(rico(18, 16)).radiation;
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
    Namelist nl = rico(18, 16);
    for (const auto& x : kv) nl.set(x.first, x.second);
    try { Config::from_namelist(nl); } catch (const std::exception&) { return true; }
    return false;
  };
  REQUIRE_FALSE(fails({}));
  REQUIRE(fails({{"radopt", "1"}}));
  REQUIRE(fails({{"dtrad", "0.0"}}));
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
  const Config c = Config::from_namelist(rico(18, 16));
  Model m(c, testing::decomp(c.nx, c.ny));
  for (const char* r : {"sgs", "surface", "microphysics"}) m.add(std::make_unique<Other>(r));
  REQUIRE_THROWS_WITH(m.require_complete(), Catch::Contains("radiation"));
  m.add(std::make_unique<Other>("radiation"));
  REQUIRE_NOTHROW(m.require_complete());
}

TEST_CASE("Radiation in the time step: schedule, heating, any decomposition", "[radiation]") {
  const Namelist nl = rico(18, 16);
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

#ifdef CM1K_HAVE_PNETCDF
// What a production run switches on, together: radiation, Morrison with
// Seifert-Beheng rain, adaptive step, moving grid, sfcmodel = 3, both totals of rain
TEST_CASE("All physics on a moving grid with an adaptive step: restart files on any decomposition", "[radiation][restart]") {
  Namelist nl = rico(18, 16);
  const std::pair<const char*, const char*> kv[] = {{"adapt_dt", "1"}, {"dtrad", "2.0"}, {"irain", "1"}, {"sfcmodel", "3"}, {"tconfig", "2"},
    {"imove", "1"}, {"umove", "-6.0"}, {"vmove", "-3.8"}, {"output_rain", "1"}, {"rad_full_sun", "1"}, {"statfrq", "7.0"},
    {"viscosity", "0.0"}, {"pr_num", "1.0"}};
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
  for (const Decomp& to : {d, s}) {
    Model again(c, to);
    again.add_default_processes();
    again.load_restart(path);
    REQUIRE(again.time().last_dt() == last);
    for (int n = 0; n < 6; ++n) again.step();
    REQUIRE(again.mtime() == m.mtime());
    REQUIRE(radiation(again).next_call() == radiation(m).next_call());
    REQUIRE(again.restart_checksums() == end);
  }
  MPI_Barrier(MPI_COMM_WORLD);
  if (d.myid == 0) std::remove(path.c_str());
}
#endif
