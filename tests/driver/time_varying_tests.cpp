// Forcing, nudging and SST from files with profiles at a series of times (&param23), and the start of testcase = 17
// from a sounding in theta and vapour. All profiles are made up (tests/share/tv): linear in height, so that the
// values at the model's levels are known, and with the factors below at the times of each file.

#include <catch2/catch.hpp>

#include "cm1k_testing.hpp"
#include "driver/cm1k_model.hpp"
#include "driver/cm1k_time_varying.hpp"
#include "dynamics/cm1k_means.hpp"
#include "init/cm1k_init.hpp"
#include "radiation/cm1k_radiation.hpp"
#include "share/cm1k_profile_file.hpp"
#include "surface/cm1k_sfclayrev.hpp"
#include "surface/cm1k_surface.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <sstream>

using namespace cm1k;

namespace {
struct UseData { UseData() { setenv("CM1K_RRTMG_DATA_DIR", CM1K_RRTMG_TEST_DATA_DIR, 1); } } use_data;

// tests/share/tv: lsforce_tv.dat, factor of the profiles, linear between times
double forcing_factor(double t) { return t <= 12 ? 1+2*t/12 : t <= 30 ? 3-5*(t-12)/18 : -2+3*(t-30)/570; }
// lsnudge_tv.dat: shift of the targets
double target_shift(double t) { return t <= 15 ? t/15 : 1-2*(t-15)/585; }
double sst(double t) { return t <= 18 ? 299+1.8*t/18 : 300.8-2.8*(t-18)/582; }

std::string message(const std::function<void()>& f) {
  try { f(); } catch (const std::exception& e) { return e.what(); }
  return "";
}
bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }

// A directory for this process with copies of the made-up files, one of them replaced or removed
struct Files {
  std::string dir;
  Files() : dir("time_varying_tests_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(testing::decomp(16, 16).numprocs) + "_" + std::to_string(testing::decomp(16, 16).myid)) {
    std::filesystem::remove_all(dir);
    std::filesystem::copy(CM1K_TEST_SHARE_DIR "/tv", dir);
  }
  ~Files() { std::filesystem::remove_all(dir); }
  void put(const std::string& name, const std::string& text) const { std::ofstream(dir + "/" + name) << text; }
  std::string path(const std::string& name) const { return dir + "/" + name; }
};

struct Run {
  Config c;
  Model m;
  TimeVaryingForcing* tv = nullptr;
  Run(const Namelist& nl, const Decomp& d) : c(Config::from_namelist(nl)), m(c, d) {
    m.add_default_processes();
    initialize_case(m, InitConfig::from_namelist(nl, c));
    for (const auto& p : m.processes()) if (auto* t = dynamic_cast<TimeVaryingForcing*>(p.get())) tv = t;
  }
};
const double tight = sizeof(Real) == 4 ? 2.0e-6 : 1.0e-12;
} // namespace

TEST_CASE("Profile files: values, and errors that name the line but not what it holds", "[files]") {
  const auto p = ProfileFile::read(CM1K_TEST_SHARE_DIR "/tv/lsforce_tv.dat", {"wls", "thl_adv", "qt_adv", "u_adv", "v_adv", "ug", "vg"}, 2);
  REQUIRE(p.z == std::vector<double>{0, 1000, 2000, 4000});
  REQUIRE(p.t == std::vector<double>{0, 12, 30, 600});
  REQUIRE(p.columns == 7);
  REQUIRE(p.profile(0, 1)[3] == -0.024);
  REQUIRE(p.profile(5, 0)[1] == -6.5);
  const auto s = SeriesFile::read(CM1K_TEST_SHARE_DIR "/tv/sst_tv.dat", "tsk");
  REQUIRE(s.t == std::vector<double>{0, 18, 600});
  REQUIRE(s.x == std::vector<double>{299.0, 300.8, 298.0});
  REQUIRE(s.checksum() != p.checksum());

  const Files f;
  auto read = [&](const std::string& text, int times = 1) { f.put("p", text); return ProfileFile::read(f.path("p"), {"a", "b"}, times); };
  const std::string top = "title 777\n2 2\n", names = "z a b\n", one = "0.0\n0 1 2\n10 3 4\n", two = "5.0\n0 1 2\n10 3 4\n";
  const auto good = read(top+names+one+two);
  REQUIRE(good.checksum() == read("another title\n2,2\nz, a, b\n0.0d0\n 0.0, 1.0, 2.0E+0\n1.0e1\t3 4\r\n5\n0 1 2\n10 3 4\n\n").checksum());   // blanks, tabs, commas
  REQUIRE(good.checksum() != read(top+names+one+"5.0\n0 1 2\n10 3 4.5\n").checksum());
  const std::pair<std::string, std::string> bad[] = {
    {"title\n2 2 2\n"+names+one+two, "line 2"},                    // counts
    {"title\n1 2\n"+names+one+two, "line 2"},
    {"title\n2 2.5\n"+names+one+two, "line 2"},
    {top+"z b a\n"+one+two, "line 3"},                              // columns in another order
    {top+"a b\n"+one+two, "line 3"},
    {top+names+one+"0.0\n0 1 2\n10 3 4\n", "line 7"},              // times that do not increase
    {top+names+"0.0\n0 1 2\n0 3 4\n"+two, "line 6"},               // heights that do not increase
    {top+names+one+"5.0\n0 1 2\n11 3 4\n", "line 9"},              // other heights in a later block
    {top+names+"0.0\n0 1 777.25\n10 3\n"+two, "line 6"},            // a number missing
    {top+names+"0.0\n0 1 777.25x\n10 3 4\n"+two, "line 5"},         // not a number
    {top+names+"0.0\n0 1 777.25-5\n10 3 4\n"+two, "line 5"},
    {top+names+"0.0\n0 nan 777.25\n10 3 4\n"+two, "line 5"},
    {top+names+"0.0\n0 1 777.25e99\n10 3 4\n"+two, "line 5"},
    {top+names+"0.0\n0 1,,777.25\n10 3 4\n"+two, "line 5"},
    {top+names+one+two+"777.25\n", "line 10"},                      // more than nt blocks
    {top+names+one+"5.0\n0 1 777.25\n", "after line 8"}};           // fewer
  for (const auto& [text, where] : bad) {
    INFO(text);
    const std::string e = message([&, &t = text] { read(t); });
    INFO(e);
    REQUIRE(contains(e, where));
    REQUIRE(contains(e, f.path("p")));
    REQUIRE_FALSE(contains(e, "777"));
  }
  REQUIRE_THROWS(read("title\n2 1\n"+names+one, 2));
  REQUIRE_NOTHROW(read("title\n2 1\n"+names+one, 1));
  for (const char* text : {"title\n2\nt a\n0 1\n0 2\n", "title\n1\nt a\n0 1\n", "title\n2\nt b\n0 1\n5 2\n", "title\n2\nt a\n0 1\n", "title\n2\nt a\n0 1\n5 2\n6 3\n"}) {
    f.put("s", text);
    INFO(text);
    REQUIRE_THROWS(SeriesFile::read(f.path("s"), "a"));
  }
}

TEST_CASE("A missing private file stops the run with its path and what to do", "[files]") {
  for (const char* name : {"input_sounding", "lsforce_tv.dat", "lsnudge_tv.dat", "lsnudge_tv_rate.dat", "sst_tv.dat"}) {
    const Files f;
    Namelist nl = testing::tv_case(16, 16);
    nl.set("input_dir", f.dir);
    REQUIRE_NOTHROW(Config::from_namelist(nl));
    std::filesystem::remove(f.path(name));
    // also when the file is next to the namelist: input_dir is the only place then
    const std::string e = message([&] { Config::from_namelist(nl); });
    INFO(e);
    REQUIRE(contains(e, f.path(name)));
    REQUIRE(contains(e, "No such file"));
    REQUIRE(contains(e, "--input-dir"));
    REQUIRE(contains(e, "docs/MAGPIE.md"));
    f.put(name, "");
    REQUIRE(contains(message([&] { Config::from_namelist(nl); }), "it is empty"));
  }
}

TEST_CASE("Interpolation in height and time", "[interpolation]") {
  const std::vector<double> z{10, 30, 70}, p{1, 5, -3}, t{0, 6, 20};
  REQUIRE(interpolate_height(z, p.data(), 10) == 1);
  REQUIRE(interpolate_height(z, p.data(), 30) == 5);
  REQUIRE(interpolate_height(z, p.data(), 70) == -3);
  REQUIRE(interpolate_height(z, p.data(), 15) == 2);
  REQUIRE(interpolate_height(z, p.data(), 50) == 1);
  auto is = [&](double time, int n, double a) {
    const auto x = time_interval(t, time, "file");
    INFO(time);
    REQUIRE(x.n == n);
    REQUIRE(x.a == Approx(a).margin(1e-14));
  };
  is(0, 0, 0); is(3, 0, 0.5); is(6, 1, 0); is(13, 1, 0.5); is(20, 1, 1);        // at a time of the file: the interval that starts there
  REQUIRE(time_interval(t, std::nextafter(6.0, 0.0), "file").n == 0);
  REQUIRE(time_interval(t, 6.0, "file").a == 0.0);
  REQUIRE_THROWS(time_interval(t, -0.001, "file"));
  REQUIRE_THROWS(time_interval(t, 20.001, "file"));
  REQUIRE_NOTHROW(require_times(t, 0, 20, "file"));
  REQUIRE_THROWS(require_times(t, 0, 20.5, "file"));
  REQUIRE_THROWS(require_times({1, 20}, 0, 20, "file"));
}

TEST_CASE("Forcing at the model's levels and times, in the frame of the grid", "[forcing]") {
  Run r(testing::tv_case(16, 16), testing::decomp(16, 16));
  REQUIRE(r.tv);
  const auto zh = r.m.grid().zh.to_host(), zf = r.m.grid().zf.to_host();
  const int nk = r.c.nz;
  for (double t : {0.0, 4.5, 12.0, 13.0, 30.0, 315.0, 600.0}) {
    INFO(t);
    r.tv->update_forcing(r.m, t);
    const double s = forcing_factor(t);
    const auto& f = r.m.forcing();
    const auto w = f.wprof.to_host(), th = f.thfrc.to_host(), qv = f.qvfrc.to_host(), u = f.ufrc.to_host(), v = f.vfrc.to_host(), ug = f.ug.to_host(), vg = f.vg.to_host();
    for (int k = 1; k <= nk; ++k) {
      INFO(k);
      const double h = double(zh(k))/1000;
      REQUIRE(double(w(k)) == Approx(k == 1 ? 0.0 : -0.002*double(zf(k))/1000*s).epsilon(tight).margin(1e-12));   // m/s, at the w levels
      REQUIRE(double(th(k)) == Approx(-1e-5*s*(1+h)).epsilon(tight).margin(1e-14));                               // K/s
      REQUIRE(double(qv(k)) == Approx(-1e-8*s*(5-h)).epsilon(tight).margin(1e-17));                               // kg/kg/s
      REQUIRE(double(u(k)) == Approx(1e-5*s).epsilon(tight).margin(1e-14));                                       // m/s2
      REQUIRE(double(v(k)) == Approx(-2e-5*h*s).epsilon(tight).margin(1e-14));
      REQUIRE(double(ug(k)) == Approx(-8+h+0.5*s + 6.0).margin(5*tight));                                         // the file: relative to the ground
      REQUIRE(double(vg(k)) == Approx(-1-0.25*h+s + 1.5).margin(5*tight));
    }
    REQUIRE(w(nk + 1) == 0.0_r);
    REQUIRE(ug(ug.lb(0)) == ug(1));
    REQUIRE(vg(vg.ub(0)) == vg(nk));
  }
  REQUIRE_THROWS(r.tv->update_forcing(r.m, 600.5));
}

TEST_CASE("Nudging pulls the domain means to the targets", "[nudging]") {
  Namelist nl = testing::tv_case(18, 16);
  Run r(nl, testing::decomp(18, 16));
  REQUIRE(r.c.irdamp == 2);                          // from 1: the damping must not pull to the initial state
  Model& m = r.m;
  const auto zh = m.grid().zh.to_host();
  const double dt = m.dt();
  for (int n = 0; n < 6; ++n) {                      // across 15 s, a time of the target file
    const double t = m.mtime();
    m.dyn().begin_tendencies();                      // the means at the start of the step
    const auto mean = m.dyn().means();
    std::array<std::vector<Real>, 4> now{mean.th_host, mean.qv_host, mean.u_host, mean.v_host};
    m.step();
    for (int k = 1; k <= r.c.nz; ++k) {
      INFO("step " << n << " level " << k);
      const double h = double(zh(k))/1000, s = target_shift(t);
      const double target[4] = {298+4*h+s, 0.015-0.003*h+0.0005*s, -8+h+s, -1+0.5*s}, rate[4] = {1e-3*h, 5e-4*h, 2e-3*h, 1e-3}, move[4] = {0, 0, -6.0, -1.5};
      for (int q = 0; q < 4; ++q) {
        INFO("quantity " << q);
        const double scale = q == 1 ? 1.0e-2 : q == 0 ? 300.0 : 10.0;
        REQUIRE(double(r.tv->target(q)[k - 1]) == Approx(target[q]).margin(tight*scale));
        REQUIRE(double(r.tv->tendency(q)[k - 1]) == Approx(-rate[q]*(double(now[q][k - 1])+move[q]-target[q])).margin(rate[q]*4*tight*scale));
      }
    }
  }
  REQUIRE(m.mtime() == 6*dt);
  REQUIRE(m.nonfinite().empty());

  // a rate that would overshoot the target in one step
  const Files f;
  f.put("lsnudge_tv_rate.dat", "made up\n2 1\nz rate_th rate_qv rate_u rate_v\n0.0\n0 0.4 0 0 0\n5000 0.4 0 0 0\n");
  nl.set("input_dir", f.dir);
  Run fast(nl, testing::decomp(18, 16));
  REQUIRE_THROWS(fast.m.step());
}

TEST_CASE("Domain means are exact sums", "[nudging]") {
  Run r(testing::tv_case(18, 16), testing::decomp(18, 16)), one(testing::tv_case(18, 16), Decomp::serial(18, 16));
  DomainMeans a, b;
  a.compute(r.c, r.m.decomp(), r.m.grid(), r.m.state());
  b.compute(one.c, one.m.decomp(), one.m.grid(), one.m.state());
  REQUIRE(a.th_host == b.th_host);
  REQUIRE(a.qv_host == b.qv_host);
  REQUIRE(a.u_host == b.u_host);
  REQUIRE(a.v_host == b.v_host);
  const auto th0 = one.m.grid().th0.to_host();
  const auto tha = one.m.state().tha.to_host();
  double sum = 0;
  for (int j = 1; j <= 16; ++j) for (int i = 1; i <= 18; ++i) sum += double(th0(3)+tha(i, j, 3));
  REQUIRE(double(b.th_host[2]) == Approx(sum/288).epsilon(tight/4));
  const auto x = r.m.state().tha;
  if (r.m.decomp().myid == 0)      // on one rank; all must stop
  Kokkos::parallel_for("nan", Kokkos::RangePolicy<ExeSpace>(0, 1), KOKKOS_LAMBDA(int) { x(1, 1, 5) = Kokkos::Experimental::quiet_NaN_v<Real>; });
  REQUIRE_THROWS(a.compute(r.c, r.m.decomp(), r.m.grid(), r.m.state()));
}

TEST_CASE("Files that do not cover the grid or the run, and options that do not go together", "[config]") {
  const Decomp d = testing::decomp(16, 16);
  const Namelist nl = testing::tv_case(16, 16);
  auto fails = [&](const char* key, const char* value) {
    Namelist x = nl;
    x.set(key, value);
    INFO(key << " = " << value);
    REQUIRE_THROWS(Run(x, d));
  };
  REQUIRE_NOTHROW(Run(nl, d));
  fails("timax", "601.0");                           // the files end at 600 s
  fails("dz", "80.0");                               // levels up to 4760 m, above the files
  fails("testcase", "7"); fails("testcase", "3");    // forcing of their own
  fails("lspgrad", "0"); fails("icor", "0");
  fails("do_qrfrc", ".true."); fails("do_lsforce", ".true."); fails("rad_fixed_sza", ".true."); fails("rad_clearsky", ".true.");
  fails("snd_thl_qt", "2"); fails("pert_ztop", "-1.0");
  {
    Namelist x = nl;
    x.set("do_lsnudge", ".true.");
    REQUIRE(contains(message([&] { Config::from_namelist(x); }), "do_lsnudge with do_lsforce_tv"));
  }
  auto fails_with = [&](const char* name, const std::string& text) {
    const Files f;
    f.put(name, text);
    Namelist x = nl;
    x.set("input_dir", f.dir);
    INFO(name << ": " << text);
    REQUIRE_THROWS(Run(x, d));
  };
  const std::string rate = "z rate_th rate_qv rate_u rate_v\n0.0\n0 0 0 0 0\n";
  fails_with("lsnudge_tv_rate.dat", "a\n2 1\n"+rate+"5000 0 -1e-3 0 0\n");           // negative
  fails_with("lsnudge_tv_rate.dat", "a\n2 1\n"+rate+"3000 0 0 0 0\n");               // too low
  fails_with("lsnudge_tv_rate.dat", "a\n2 2\n"+rate+"5000 0 0 0 0\n1.0\n0 0 0 0 0\n5000 0 0 0 0\n");   // more than one block
  fails_with("sst_tv.dat", "a\n2\nt tsk\n0 26.0\n600 27.0\n");                         // Celsius
  fails_with("sst_tv.dat", "a\n2\nt tsk\n0 299.0\n500 299.0\n");                       // too short
}

TEST_CASE("sun_tv.dat: the sun is seen from a place that moves", "[config]") {
  const auto d = testing::decomp(18, 16);
  const Files f;
  Namelist nl = testing::tv_case(18, 16);
  nl.set("input_dir", f.dir); nl.set("do_sun_tv", ".true.");
  REQUIRE(contains(message([&] { Config::from_namelist(nl); }), "sun_tv.dat"));
  f.put("sun_tv.dat", "made up\n3\nt lat lon\n0 18.0 -61.5\n100 18.0 -61.5\n600 10.0 -46.5\n");
  const Config c = Config::from_namelist(nl);
  const auto& o = c.radiation;
  REQUIRE(at_position(o, 0, 100.0_r).ctrlon == -61.5_r);
  const auto mid = at_position(o, 300, 100.0_r);          // at 350 s, halfway from 100 to 600 s
  REQUIRE(mid.ctrlat == 14.0_r);
  REQUIRE(mid.ctrlon == -54.0_r);
  REQUIRE(at_position(o, 590, 100.0_r).ctrlat == 10.0_r);  // the interval passes the end of the file
  // 15 degrees to the east are an hour of the day
  const double hour = double(sun_at(at_position(o, 600, 0.0_r), 17, 600, 0.0_r).coszen);
  auto fixed = o;
  fixed.lat_tv.reset(); fixed.ctrlat = 10.0_r; fixed.ctrlon = -61.5_r; fixed.hour += 1;
  REQUIRE(double(sun_at(at_position(fixed, 600, 0.0_r), 17, 600, 0.0_r).coszen) == Approx(hour).epsilon(1.0e-3));

  for (const char* text : {"a\n2\nt lat lon\n0 95 0\n600 0 0\n", "a\n2\nt lat lon\n0 0 179\n600 0 -179\n", "a\n2\nt lat\n0 1\n600 1\n", "a\n2\nt lat lon\n0 1\n600 1 2\n"}) {
    f.put("sun_tv.dat", text);
    INFO(text);
    REQUIRE_THROWS(Config::from_namelist(nl));
  }
  f.put("sun_tv.dat", "a\n2\nt lat lon\n0 18 -61\n500 18 -61\n");      // too short
  REQUIRE_THROWS(Run(nl, d));
}

TEST_CASE("Sea surface and trace gases: CM1's values unless set, and each option acts", "[config]") {
  const auto d = testing::decomp(18, 16);
  struct Out { std::uint64_t state; double gsw, swdnb, glw, qfx; };
  auto run = [&](std::initializer_list<std::pair<const char*, const char*>> set, const char* scheme = "3") {
    Namelist nl = testing::tv_case(18, 16);
    nl.set("sfcmodel", scheme);
    for (const auto& [k, v] : set) nl.set(k, v);
    Run r(nl, d);
    auto at = [&](const char* n) { return double(r.m.fields().f2.at(n).to_host()(1, 1)); };
    Out o{0, at("gsw"), at("swdnb"), at("glw"), at("qfx")};
    for (int n = 0; n < 4; ++n) r.m.step();
    o.state = r.m.checksum();
    return o;
  };
  const Out stock = run({});
  REQUIRE(stock.gsw == Approx(0.92*stock.swdnb).epsilon(1.0e-4));
  REQUIRE(run({{"sfc_albedo", "0.08"}, {"sfc_emiss", "0.98"}, {"sfc_qsat_factor", "1.0"}}).state == stock.state);
  const Out dark = run({{"sfc_albedo", "0.06"}});
  REQUIRE(dark.gsw == Approx(0.94*dark.swdnb).epsilon(1.0e-4));
  for (const char* k : {"sfc_emiss", "co2_ppm", "ch4_ppm", "n2o_ppm"}) {
    INFO(k);
    REQUIRE(run({{k, k == std::string("sfc_emiss") ? "0.95" : k == std::string("co2_ppm") ? "1500.0" : "10.0"}}).state != stock.state);
  }
  REQUIRE(run({{"co2_ppm", "1500.0"}}).glw > stock.glw);
  REQUIRE(run({{"sfc_min_wind", "0.1"}, {"rad_no_cfc", "0"}, {"rad_rcemip_ozone", "0"}}).state == stock.state);
  REQUIRE(run({{"rad_no_cfc", "1"}}).glw < stock.glw);
  REQUIRE(run({{"rad_rcemip_ozone", "1"}}).glw != stock.glw);
  REQUIRE(run({{"sfc_min_wind", "9.9"}}).qfx > stock.qfx);
  REQUIRE_THROWS(run({{"sfc_min_wind", "1.0"}}, "1"));      // not in the bulk scheme
  for (const char* scheme : {"1", "3"}) {
    INFO(scheme);
    const double fresh = run({}, scheme).qfx, salt = run({{"sfc_qsat_factor", "0.98"}}, scheme).qfx;
    REQUIRE(salt > 0.8*fresh);
    REQUIRE(salt < 0.98*fresh);                      // the vapour of the air stays the same
  }
  const std::pair<const char*, const char*> bad[] = {{"sfc_albedo", "6.0"}, {"sfc_emiss", "-0.1"}, {"sfc_qsat_factor", "98.0"}, {"co2_ppm", "-1.0"}};
  for (const auto& [k, v] : bad) {
    INFO(k);
    REQUIRE_THROWS(run({{k, v}}));
  }
  REQUIRE_THROWS(run({{"radopt", "0"}, {"co2_ppm", "414.0"}}));   // it would do nothing
  // the factor acts on the specific humidity r/(1+r), not on the mixing ratio r: 0.024451 is not 0.98*0.025 = 0.0245
  REQUIRE(sfclayrev::salty(0.025_r, 1.0_r) == 0.025_r);
  const double salt = double(sfclayrev::salty(0.025_r, 0.98_r)), q = 0.98*0.025/1.025;
  REQUIRE(salt == Approx(q/(1-q)).epsilon(10*tight));
  REQUIRE(salt < 0.02449);
}

TEST_CASE("rad_tv.dat: the air above the model top and the ozone", "[config]") {
  const auto d = testing::decomp(18, 16);
  const Files f;
  // 7 K/km to 16 km, 200 K above; vapour falls with height; ozone in a layer around 24 km. One block for each warming
  auto file = [&](const std::vector<double>& warmer, const std::vector<double>& ozone, double lowest = 0) {
    std::ostringstream s;
    s.precision(9);
    s << "made up\n61 " << warmer.size() << "\nz p t qv o3\n";
    for (std::size_t n = 0; n < warmer.size(); ++n) {
      s << 600.0*double(n) << "\n";
      double p = 101500.0;
      for (int k = 0; k <= 60; ++k) {
        const double z = lowest+1000.0*k, t = std::max(300.0-0.007*z, 200.0);
        if (k > 0) p *= std::exp(-9.81*1000.0/(287.0*std::max(300.0-0.007*(z-500.0), 200.0)));
        s << z << " " << p << " " << t+warmer[n] << " " << std::max(0.015*std::exp(-z/2500.0), 3.0e-6) << " " << ozone[n]*(4.0e-8+1.0e-5*std::exp(-std::pow((z-26000.0)/8000.0, 2))) << "\n";
      }
    }
    return s.str();
  };
  struct Out { std::uint64_t state; double gsw, glw; };
  auto run = [&](const std::string& text, double until = 0) {
    f.put("rad_tv.dat", text);
    Namelist nl = testing::tv_case(18, 16);
    nl.set("input_dir", f.dir);
    if (!text.empty()) nl.set("do_rad_tv", ".true.");
    nl.set("dtrad", "60.0");
    Run r(nl, d);
    while (r.m.mtime() < until) r.m.step();
    auto at = [&](const char* n) { return double(r.m.fields().f2.at(n).to_host()(1, 1)); };
    return Out{r.m.checksum(), at("gsw"), at("glw")};
  };
  const Out sounding = run(""), base = run(file({0}, {1}));
  INFO(sounding.glw << " " << base.glw << " " << sounding.gsw << " " << base.gsw);
  REQUIRE(base.glw == Approx(sounding.glw).epsilon(0.05));       // the sounding ends at 4 km, RRTMG's mean atmosphere follows
  REQUIRE(base.gsw == Approx(sounding.gsw).epsilon(0.05));
  const Out warm = run(file({5}, {1})), ozone = run(file({0}, {2}));
  REQUIRE(warm.glw > base.glw+0.1);                              // little, below a moist 3.6 km
  REQUIRE(ozone.gsw < 0.995*base.gsw);
  // one block is constant in time; between two, linear: at the start only the first counts, later both
  REQUIRE(run(file({0, 0}, {1, 1}), 70).state == run(file({0}, {1}), 70).state);
  const Out first = run(file({0, 5}, {1, 2}));
  REQUIRE(first.glw == base.glw);
  REQUIRE(first.gsw == base.gsw);
  REQUIRE(run(file({0, 5}, {1, 2}), 70).state != run(file({0}, {1}), 70).state);

  REQUIRE_THROWS(run(file({200}, {1})));                          // too warm
  REQUIRE_THROWS(run(file({0}, {100})));                          // ozone in other units
  REQUIRE_THROWS(run(file({0}, {1}, 4000.0)));                    // starts above the model top
  REQUIRE_THROWS(run("a\n2 1\nz p t qv o3\n0\n0 100000 300 0.01 0\n9000 100000 250 0.01 0\n"));    // the pressure does not fall
  REQUIRE_THROWS(run("a\n2 1\nz p t qv o3\n0\n0 100000 300 0.01 0\n1000 90000 290 0.01 0\n"));     // too low
  Namelist nl = testing::tv_case(18, 16);
  nl.set("input_dir", f.dir); nl.set("do_rad_tv", ".true."); nl.set("radopt", "0");
  REQUIRE_THROWS(Config::from_namelist(nl));                       // it would do nothing
}

TEST_CASE("fix_top_subsidence = 2: the air that comes in at the top is that of lsnudge_tv.dat, now", "[nudging]") {
  const auto d = testing::decomp(18, 16);
  const Files f;
  f.put("lsnudge_tv_rate.dat", "made up\n2 1\nz rate_th rate_qv rate_u rate_v\n0.0\n0 0 0 0 0\n5000 0 0 0 0\n");
  // the start profile, and shifts at 0 and 600 s
  auto targets = [](double at0, double at600) {
    std::ostringstream s;
    s << "made up\n2 2\nz th qv u v\n";
    for (const double x : {at0, at600})
      s << (s.str().size() < 40 ? 0 : 600) << "\n0 " << 298+5*x << " " << 0.015+0.001*x << " " << -8+2*x << " " << -1-x
        << "\n4000 " << 314+5*x << " " << 0.003+0.001*x << " " << -4+2*x << " " << -1-x << "\n";
    return s.str();
  };
  auto top = [&](const char* fix, double at0, double at600) {     // the means of the top level after 4 steps of 3 s
    f.put("lsnudge_tv.dat", targets(at0, at600));
    Namelist nl = testing::tv_case(18, 16);
    nl.set("input_dir", f.dir); nl.set("fix_top_subsidence", fix); nl.set("radopt", "0");
    Run r(nl, d);
    for (int n = 0; n < 4; ++n) r.m.step();
    REQUIRE(r.m.mtime() == 12.0);
    r.m.dyn().begin_tendencies();
    const auto& m = r.m.dyn().means();
    const std::size_t k = std::size_t(r.c.nz - 1);
    return std::array<double, 4>{double(m.th_host[k]), double(m.qv_host[k]), double(m.u_host[k]), double(m.v_host[k])};
  };
  const Config c = Config::from_namelist(testing::tv_case(18, 16));
  const double dz = double(c.dz), zf = dz*(c.nz - 1);
  const double unit[4] = {5, 1.0e-3, 2, -1}, noise[4] = {1.0e-4, 1.0e-8, 1.0e-5, 1.0e-5};
  const auto start = top("1", 0, 0), same = top("2", 0, 0), shifted = top("2", 1, 1), later = top("2", 0, 1), off = top("1", 1, 1);
  double moved = 0, moved_later = 0;                              // subsidence, m, and the same times the shift at that time
  for (double t : {0.0, 3.0, 6.0, 9.0}) {
    const double w = 0.002*zf/1000*forcing_factor(t)*3.0;
    moved += w; moved_later += w*t/600;
  }
  REQUIRE(off == start);                                           // 1 does not look at the targets
  for (int q = 0; q < 4; ++q) {
    INFO("quantity " << q);
    REQUIRE(same[q] == Approx(start[q]).margin(q == 1 ? 1.0e-6 : noise[q]));   // the start interpolates relative humidity
    REQUIRE(shifted[q]-same[q] == Approx(unit[q]*moved/dz).epsilon(0.1).margin(noise[q]));
    if (q == 2 || q == 3) REQUIRE(later[q]-same[q] == Approx(unit[q]*moved_later/dz).margin(noise[q]));
  }
  Namelist nl = testing::tv_case(18, 16);
  nl.set("fix_top_subsidence", "2");
  REQUIRE_NOTHROW(Run(nl, d));
  nl.set("do_lsnudge_tv", ".false.");
  REQUIRE_THROWS(Config::from_namelist(nl));
  nl.set("fix_top_subsidence", "3");
  REQUIRE_THROWS(Config::from_namelist(nl));
}

TEST_CASE("ps_tv.dat: the mean surface pressure follows it, theta and the balance do not change", "[config]") {
  const auto d = testing::decomp(18, 16);
  const Files f;
  Namelist nl = testing::tv_case(18, 16);
  nl.set("input_dir", f.dir); nl.set("radopt", "0"); nl.set("isfcflx", "0"); nl.set("do_lsforce_tv", ".false."); nl.set("do_lsnudge_tv", ".false.");
  nl.set("icor", "0"); nl.set("lspgrad", "0");
  struct Out { double ps, th, w, dp_top, mass, p_top; };
  auto run = [&](const char* on) {
    nl.set("do_ps_tv", on);
    Run r(nl, d);
    const int nk = r.c.nz;
    const double p_top = double(r.m.state().prs.to_host()(1, 1, nk));
    while (r.m.mtime() < 599.0) r.m.step();
    DomainMeans mean;
    mean.compute(r.c, r.m.decomp(), r.m.grid(), r.m.state());
    const auto w = r.m.state().w3d.to_host();
    double top = 0;
    for (int k = 2; k <= nk; ++k) top = std::max(top, std::fabs(double(w(5, 5, k))));
    REQUIRE(r.m.dyn().dry_mass()/r.m.dyn().mass1() == Approx(1.0).margin(1.0e-6));
    return Out{r.m.dyn().mean_surface_pressure(), double(mean.th_host[std::size_t(nk/2)]), top, double(r.m.state().prs.to_host()(1, 1, nk))-p_top, r.m.dyn().mass1(), p_top};
  };
  const Out off = run(".false.");
  // from the pressure of the start to 5 hPa less within 5 minutes, then constant
  f.put("ps_tv.dat", "made up\n3\nt ps\n0 101500\n300 101000\n600 101000\n");
  const Out on = run(".true.");
  INFO(off.ps << " " << on.ps << " " << off.w << " " << on.w << " " << on.dp_top-off.dp_top);
  REQUIRE(on.ps < 101500-0.4*500);                       // e-folding 600 s: most of the way lies ahead at 600 s
  REQUIRE(on.ps > 101000);
  const double dp = on.ps-off.ps;
  REQUIRE(on.th == Approx(off.th).margin(0.01));
  REQUIRE(on.w < 2*off.w+0.01);
  // uniform in the Exner function: dp/p^(cv/cp) is the same at the ground and the top
  REQUIRE((on.dp_top-off.dp_top)/dp == Approx(std::pow(off.p_top/101500.0, 0.714)).epsilon(0.05));
  REQUIRE(on.mass < off.mass);

  f.put("ps_tv.dat", "made up\n2\nt ps\n0 1015\n600 1010\n");     // hPa
  REQUIRE_THROWS(Config::from_namelist(nl));
  f.put("ps_tv.dat", "made up\n2\nt ps\n0 101500\n500 101000\n");  // too short
  REQUIRE_THROWS(Run(nl, d));
  f.put("ps_tv.dat", "made up\n2\nt ps\n0 101500\n600 101000\n");
  REQUIRE_NOTHROW(Run(nl, d));
  nl.set("apmasscon", "0");
  REQUIRE_THROWS(Config::from_namelist(nl));
}

TEST_CASE("testcase = 0 runs the files with radiation", "[config]") {
  Namelist nl = testing::tv_case(18, 16);
  nl.set("testcase", "0");
  Run r(nl, testing::decomp(18, 16));
  REQUIRE(r.tv);
  for (int n = 0; n < 4; ++n) r.m.step();
  REQUIRE(r.m.nonfinite().empty());
  nl.set("snd_thl_qt", "1");
  REQUIRE_NOTHROW(Run(nl, testing::decomp(18, 16)));
}

TEST_CASE("The end of the run and of the SST file", "[config]") {
  SeriesFile s;
  s.t = {0, 10}; s.x = {300, 301};
  REQUIRE(sst_at(s, 10, 10, 3) == 301.0_r);
  REQUIRE(sst_at(s, 12, 10, 3) == 301.0_r);          // the last step passes the end
  REQUIRE_THROWS(sst_at(s, 15, 10, 3));              // a step after it
  REQUIRE_THROWS(sst_at(s, 12, 20, 3));              // the run goes on
  Namelist nl = testing::tv_case(16, 16);
  nl.set("run_time", "12.0");
  const Config c = Config::from_namelist(nl);
  REQUIRE(c.end_time(86400.1) == 86400.1+12.0);      // not rounded to working precision
  REQUIRE(c.end_time(0) == 12.0);
}

TEST_CASE("Damping to the domain mean leaves a mean profile alone", "[nudging]") {
  Namelist nl = testing::tv_case(18, 16);
  nl.set("zd", "2000.0"); nl.set("do_lsforce_tv", ".false."); nl.set("icor", "0"); nl.set("lspgrad", "0");
  Run r(nl, testing::decomp(18, 16));
  REQUIRE(r.c.irdamp == 2);
  const int nk = r.c.nz;
  const auto u = r.m.state().ua, th = r.m.state().tha;
  const auto shift = [&](Real du) {      // u: +du and -du in turn (even number of columns), so the mean stays; theta: +1 K everywhere
    const int i0 = r.m.decomp().myi1;
    Kokkos::parallel_for("u", box3(1, r.m.grid().b.ni, 1, r.m.grid().b.nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) { u(i, j, k) = u(i, j, k)+((i+i0)%2 == 0 ? du : -du); th(i, j, k) = th(i, j, k)+1.0_r; });
  };
  shift(0.5_r);
  r.m.dyn().begin_tendencies();
  const auto uten = r.m.ten().uten1.to_host(), thten = r.m.ten().thten1.to_host();
  const auto zh = r.m.grid().zh.to_host();
  const auto uh = r.m.state().ua.to_host();
  const auto& mean = r.m.dyn().means().u_host;
  for (int k = 1; k <= nk; ++k) {
    INFO(k);
    if (zh(k) < 2000.0_r) { REQUIRE(uten(2, 2, k) == 0.0_r); continue; }
    REQUIRE(double(thten(2, 2, k)) == Approx(0).margin(1e-6));            // a change of the mean is not damped; above the perturbations
    const double x = double(uten(2, 2, k)), y = double(uh(2, 2, k)-mean[std::size_t(k - 1)]);
    REQUIRE(std::fabs(y) == Approx(0.5).epsilon(1e-3));
    REQUIRE(x*y <= 0.0);
  }
  REQUIRE(std::fabs(double(uten(2, 2, nk))) == Approx(0.5*0.0033).epsilon(0.05));
}

TEST_CASE("testcase = 0 takes its forcing from the files", "[config]") {
  Namelist nl = testing::tv_case(16, 16);
  nl.set("testcase", "0"); nl.set("radopt", "0");
  Run r(nl, testing::decomp(16, 16));
  r.m.step();
  REQUIRE(double(r.m.forcing().wprof.to_host()(10)) < 0.0);
  REQUIRE(r.m.nonfinite().empty());
  nl.set("do_lsforce_tv", ".false.");
  REQUIRE_THROWS(Run(nl, testing::decomp(16, 16)));
}

TEST_CASE("The start of testcase 17 from theta and vapour", "[init]") {
  Namelist nl = testing::tv_case(18, 16);
  Run r(nl, testing::decomp(18, 16)), one(nl, Decomp::serial(18, 16));
  REQUIRE(r.m.checksum() == one.m.checksum());
  const auto& g = one.m.grid();
  const auto zh = g.zh.to_host(), th0 = g.th0.to_host(), qv0 = g.qv0.to_host(), qc0 = g.qc0.to_host(), u0 = g.u0.to_host(), v0 = g.v0.to_host();
  const auto tha = one.m.state().tha.to_host();
  const auto qv = one.m.fields().f3.at("qa_qv").a.to_host(), qc = one.m.fields().f3.at("qa_qc").a.to_host();
  double th_max = 0, qv_max = 0;
  for (int k = 1; k <= one.c.nz; ++k) {
    INFO(k);
    const double h = double(zh(k))/1000;
    REQUIRE(double(th0(k)) == Approx(298+4*h).margin(4*tight*300));
    REQUIRE(double(u0(k)) == Approx(-8+h+6.0).margin(4*tight*10));
    REQUIRE(double(v0(k)) == Approx(-1+1.5).margin(4*tight));
    REQUIRE(qc0(k) == 0.0_r);
    REQUIRE(qc(1, 1, k) == 0.0_r);
    // CM1 interpolates relative humidity, not vapour: close to linear between the levels of the file
    REQUIRE(double(qv0(k)) == Approx(0.015-0.003*h).epsilon(0.05));
    for (int j = 1; j <= 16; ++j) for (int i = 1; i <= 18; ++i) {
      const double dth = std::fabs(double(tha(i, j, k))), dq = std::fabs(double(qv(i, j, k)-qv0(k)));
      if (h >= 1.0) { REQUIRE(dth == 0.0); REQUIRE(dq == 0.0); }
      th_max = std::max(th_max, dth); qv_max = std::max(qv_max, dq);
    }
  }
  REQUIRE(th_max == Approx(0.10).epsilon(0.02));
  REQUIRE(qv_max == Approx(2.5e-5).epsilon(0.02));
  // the amplitudes and the height from the namelist
  nl.set("pert_ztop", "500.0"); nl.set("pert_th_amp", "0.4"); nl.set("pert_qv_amp", "0.0");
  Run p(nl, Decomp::serial(18, 16));
  const auto a = p.m.state().tha.to_host();
  const auto q = p.m.fields().f3.at("qa_qv").a.to_host();
  double most = 0;
  for (int k = 1; k <= p.c.nz; ++k) for (int j = 1; j <= 16; ++j) for (int i = 1; i <= 18; ++i) {
    if (zh(k) >= 500.0_r) REQUIRE(a(i, j, k) == 0.0_r);
    REQUIRE(q(i, j, k) == qv0(k));
    most = std::max(most, std::fabs(double(a(i, j, k))));
  }
  REQUIRE(most == Approx(0.4).epsilon(0.02));
}

#ifdef CM1K_HAVE_PNETCDF
TEST_CASE("Any decomposition, and exact restart across the times of the files", "[restart]") {
  const Namelist nl = testing::tv_case(18, 16);
  const Decomp d = testing::decomp(18, 16), s = Decomp::serial(18, 16);
  Run m(nl, d), one(nl, s);
  REQUIRE(m.m.fields().f2.at("tsk").to_host()(1, 1) == Real(sst(0)));
  const std::string path = "time_varying_tests_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs) + ".nc";
  // dt 3 s. Written at 9 s: before the next time of every file (12, 15 and 18 s); 12 steps later all three are past
  for (int n = 0; n < 3; ++n) { m.m.step(); one.m.step(); }
  m.m.write_restart(path);
  for (int n = 0; n < 8; ++n) { m.m.step(); one.m.step(); }
  const auto end = m.m.restart_checksums();
  REQUIRE(end == one.m.restart_checksums());
  REQUIRE(m.m.mtime() == 33.0);
  REQUIRE(double(m.m.fields().f2.at("tsk").to_host()(1, 1)) == Approx(sst(33)).epsilon(1e-6));
  for (const Decomp& to : {d, s}) {
    Model again(m.c, to);
    again.add_default_processes();
    again.load_restart(path);
    for (int n = 0; n < 8; ++n) again.step();
    REQUIRE(again.restart_checksums() == end);
  }
  // other files: the restart says so
  const Files f;
  std::ifstream in(f.path("sst_tv.dat"));
  std::string text((std::istreambuf_iterator<char>(in)), {});
  text.replace(text.find("298.0"), 5, "297.0");
  f.put("sst_tv.dat", text);
  Namelist other = nl;
  other.set("input_dir", f.dir);
  const Config oc = Config::from_namelist(other);
  Model changed(oc, d);
  changed.add_default_processes();
  const auto stats = changed.load_restart(path);
  bool named = false;
  for (const auto& c : stats.changed) named = named || contains(c, "sst_tv");
  REQUIRE(named);
  Namelist off = nl;
  off.set("do_lsforce_tv", ".false.");
  Model without(Config::from_namelist(off), d);
  without.add_default_processes();
  REQUIRE(contains(message([&] { without.load_restart(path); }), "cannot be switched off"));
  MPI_Barrier(MPI_COMM_WORLD);
  if (d.myid == 0) std::remove(path.c_str());
}

TEST_CASE("Exact restart with the sun, the air above and the inflow at the top from files", "[restart]") {
  const Files f;
  f.put("sun_tv.dat", "made up\n2\nt lat lon\n0 18.0 -61.5\n600 10.0 -46.5\n");
  f.put("rad_tv.dat", "made up\n4 2\nz p t qv o3\n0\n0 101500 300 0.015 4e-8\n5000 55000 268 0.003 5e-8\n16000 10000 200 3e-6 2e-7\n30000 1200 225 3e-6 1e-5\n"
                      "600\n0 101400 303 0.016 5e-8\n5000 55100 273 0.005 7e-8\n16000 10100 205 4e-6 4e-7\n30000 1210 230 3e-6 1.2e-5\n");
  Namelist nl = testing::tv_case(18, 16);
  nl.set("input_dir", f.dir); nl.set("dtrad", "12.0");
  f.put("ps_tv.dat", "made up\n2\nt ps\n0 101500\n600 101000\n");
  for (const char* k : {"do_sun_tv", "do_rad_tv", "do_ps_tv"}) nl.set(k, ".true.");
  nl.set("fix_top_subsidence", "2"); nl.set("sfc_qsat_factor", "0.98");
  const Decomp d = testing::decomp(18, 16), s = Decomp::serial(18, 16);
  Run m(nl, d), one(nl, s);
  const std::string path = "time_varying_files_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs) + ".nc";
  for (int n = 0; n < 6; ++n) { m.m.step(); one.m.step(); }      // between two calls of the radiation
  m.m.write_restart(path);
  for (int n = 0; n < 8; ++n) { m.m.step(); one.m.step(); }
  const auto end = m.m.restart_checksums();
  REQUIRE(end == one.m.restart_checksums());
  for (const Decomp& to : {d, s}) {
    Model again(m.c, to);
    again.add_default_processes();
    REQUIRE(again.load_restart(path).changed.empty());
    for (int n = 0; n < 8; ++n) again.step();
    REQUIRE(again.restart_checksums() == end);
  }
  Namelist other = nl;                                             // another file: the restart says so
  f.put("rad_tv.dat", "made up\n2 1\nz p t qv o3\n0\n0 101500 300 0.015 4e-8\n30000 1200 225 3e-6 1e-5\n");
  Model changed(Config::from_namelist(other), d);
  changed.add_default_processes();
  bool named = false;
  for (const auto& c : changed.load_restart(path).changed) named = named || contains(c, "rad_tv");
  REQUIRE(named);
  MPI_Barrier(MPI_COMM_WORLD);
  if (d.myid == 0) std::remove(path.c_str());
}
#endif
