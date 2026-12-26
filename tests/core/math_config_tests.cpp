#include <catch2/catch.hpp>

#include "cm1k_testing.hpp"
#include "dynamics/cm1k_flux.hpp"
#include "share/cm1k_config.hpp"
#include "share/cm1k_math.hpp"

#include <cmath>

using namespace cm1k;

TEST_CASE("pow_pos: same bits on the host and the device, and as the C library", "[math]") {
  // 0.4 = rd/cv and 3.5 = cp/rd, the exponents of the equation of state
  for (const Real y : {Real(287.04_r/(1005.7_r-287.04_r)), Real(1005.7_r/287.04_r)}) {
    const int n = 100000;
    FArray1 a("a", {1}, {n});
    Kokkos::parallel_for(n, KOKKOS_LAMBDA(int i) { a(i + 1) = pow_pos(0.1_r+Real(i)*1.3e-5_r, y); });
    const auto h = a.to_host();
    int bad = 0;
    for (int i = 0; i < n; ++i) {
      const Real x = 0.1_r+Real(i)*1.3e-5_r, ref = std::pow(x, y);
      const bool same = sizeof(Real) == 4 ? h(i + 1) == pow_pos(x, y) && std::fabs(ref-h(i + 1)) <= 1.2e-7_r*ref
                                          : std::fabs(h(i + 1)-ref) <= 1.0e-15*ref;
      bad += !same;
    }
    REQUIRE(bad == 0);
  }
  REQUIRE(std::isnan(pow_pos(-1.0f, 0.4f)));
}

// Double precision, the algorithms of glibc: the device and the host must agree
// in every bit, and with the C library if it can use fused multiply-add.
TEST_CASE("exp, log and pow in double precision: the same bits everywhere", "[math]") {
  const int n = 200000;
  const Kokkos::View<double*[4], Device> r("r", n);
  const auto args = KOKKOS_LAMBDA(int i, double& x, double& y, double& z, double& p) {
    const double u = (i*0.6180339887498949)-Kokkos::floor(i*0.6180339887498949), v = (i*0.7548776662466927)-Kokkos::floor(i*0.7548776662466927);
    x = (u-0.5)*(i%4 ? 60.0 : 1400.0);                                  // exp: up to +-700
    y = (1.0+v)*(i%3 ? 1.0e-6 : i%2 ? 1.0e5 : 1.0e-30);                 // log, pow
    z = 0.9+0.2*u;                                                      // log near 1
    p = i%5 ? 8.0*(v-0.4) : 0.4002;
  };
  Kokkos::parallel_for(n, KOKKOS_LAMBDA(int i) {
    double x, y, z, p;
    args(i, x, y, z, p);
    r(i, 0) = libm::exp(x); r(i, 1) = libm::log(y); r(i, 2) = libm::log(z); r(i, 3) = libm::pow(y, p);
  });
  const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), r);
  int device = 0, library = 0;
  for (int i = 0; i < n; ++i) {
    double x, y, z, p;
    args(i, x, y, z, p);
    const double own[4] = {libm::impl::exp_fma(x), libm::impl::log_fma(y), libm::impl::log_fma(z), libm::impl::pow_fma(y, p)};
    const double ref[4] = {std::exp(x), std::log(y), std::log(z), std::pow(y, p)};
    for (int k = 0; k < 4; ++k) { device += !(h(i, k) == own[k]); library += !(own[k] == ref[k]); }
  }
#if defined(__x86_64__) && defined(__GLIBC__)
  const bool fma = __builtin_cpu_supports("fma");
#else
  const bool fma = false;
#endif
  CAPTURE(device, library, fma);
  REQUIRE(device == 0);
  if (fma) REQUIRE(library == 0);
  else WARN("no fused multiply-add: the C library was not compared");
}

TEST_CASE("Face interpolation", "[flux]") {
  using namespace cm1k::flux;
  // every scheme keeps a constant; the linear ones are exact for cell means of x
  REQUIRE(flx5(2, 2, 2, 2, 2) == Approx(2));
  REQUIRE(flx3(2, 2, 2) == Approx(2));
  REQUIRE(flx4(2, 2, 2, 2) == Approx(2));
  REQUIRE(flx6(2, 2, 2, 2, 2, 2) == Approx(2));
  REQUIRE(weno5(2, 2, 2, 2, 2, 1.0e-18) == Approx(2));
  REQUIRE(upstrpd(2, 2, 2, 1.0e-18_r) == Approx(2));
  REQUIRE(flx5(1, 2, 3, 4, 5) == Approx(3.5));
  REQUIRE(flx3(2, 3, 4) == Approx(3.5));
  REQUIRE(flx4(2, 3, 4, 5) == Approx(3.5));
  REQUIRE(flx6(1, 2, 3, 4, 5, 6) == Approx(3.5));
  REQUIRE(weno5(1, 2, 3, 4, 5, 1.0e-18) == Approx(3.5));
  // WENO does not overshoot at a jump, the linear scheme does
  REQUIRE(flx5(0, 0, 1, 1, 1) > 1.01_r);
  REQUIRE(weno5(0, 0, 1, 1, 1, 1.0e-18) <= 1.001_r);
  REQUIRE(weno5(0, 0, 0, 1, 1, 1.0e-18) >= -0.001_r);
  // the centred ones are exact for the cell means of x^3 and x^5, here at the face x = 1
  auto mean = [](int p, int n) { return Real((std::pow(n + 1.0, p + 1) - std::pow(double(n), p + 1))/(p + 1)); };   // cell n..n+1
  REQUIRE(flx4(mean(3, -1), mean(3, 0), mean(3, 1), mean(3, 2)) == Approx(1));
  REQUIRE(flx6(mean(5, -2), mean(5, -1), mean(5, 0), mean(5, 1), mean(5, 2), mean(5, 3)) == Approx(1).epsilon(1.0e-4));
  // centred: the same from both sides; the order of the face values goes down to 4 and 2 next to the bottom and the top
  REQUIRE(flx4(3, 1, 4, 2) == Approx(flx4(2, 4, 1, 3)));
  REQUIRE(flx6(3, 1, 4, 2, 7, 5) == Approx(flx6(5, 7, 2, 4, 1, 3)));
  const Real a[8] = {5, 3, 8, 1, 9, 2, 6, 4};       // levels 1 to 8
  for (int lev = 1; lev < 8; ++lev) {
    const Pencil p(a + lev - 1, 1, lev, 1, 8);
    const After l{p};
    const Real lin = -1, four = lev == 1 || lev == 7 ? lin : 2*flx4(a[lev - 2], a[lev - 1], a[lev], a[lev + 1]);
    const Real six = lev < 3 || lev > 5 ? four : 2*flx6(a[lev - 3], a[lev - 2], a[lev - 1], a[lev], a[lev + 1], a[lev + 2]);
    REQUIRE(vface<Scheme::Centred4>(2, l, lev, 1, 8, lin, 0.0) == four);
    REQUIRE(vface<Scheme::Centred6>(2, l, lev, 1, 8, lin, 0.0) == six);
  }
  // the limited scheme stays between its neighbours
  REQUIRE(upstrpd(0, 1, 0, 1.0e-18_r) == Approx(1));
  REQUIRE(upstrpd(0, 0.1_r, 1, 1.0e-18_r) <= 0.2_r + 1.0e-6_r);
}

TEST_CASE("Options that are not ported throw", "[config]") {
  Namelist nl = testing::dry_case(16, 16, 12);
  const Config c = Config::from_namelist(nl);
  REQUIRE(c.nx == 16);
  REQUIRE(c.numq == 1);
  const std::pair<const char*, const char*> bad[] = {
    {"psolver", "4"}, {"wbc", "2"}, {"terrain_flag", ".true."}, {"adapt_dt", "2"}, {"ptype", "3"}, {"hadvordrs", "6"},
    {"idiss", "1"}, {"rterm", "1"}, {"testcase", "14"}, {"do_lsnudge", ".true."}, {"stretch_x", "1"},
    {"imove", "2"}, {"iconly", "1"}, {"iprcl", "1"}, {"bbc", "2"}, {"bbc", "3"}, {"tbc", "2"}, {"rad_full_sun", "2"}, {"snd_thl_qt", "1"}};
  for (const auto& [k, v] : bad) {
    Namelist m = nl;
    m.set(k, v);
    INFO(k << " = " << v);
    REQUIRE_THROWS(Config::from_namelist(m));
  }
  {   // centred advection: the same order in the horizontal and vertical, and no WENO
    Namelist m = nl;
    for (const char* k : {"hadvordrs", "vadvordrs", "hadvordrv", "vadvordrv"}) m.set(k, "4");
    for (const char* k : {"advwenos", "advwenov"}) m.set(k, "0");
    const Config centred = Config::from_namelist(m);
    REQUIRE((centred.advords == 4 && centred.advordv == 4 && c.advords == 5 && c.advordv == 5));
    m.set("vadvordrs", "6");
    REQUIRE_THROWS(Config::from_namelist(m));
    m.set("hadvordrs", "6");
    REQUIRE(Config::from_namelist(m).advords == 6);
    m.set("advwenos", "2");
    REQUIRE_THROWS(Config::from_namelist(m));
  }
  REQUIRE_THROWS(Namelist::from_string("&param2\n psolvr = 3,\n/\n").check_cm1_names());
  REQUIRE_NOTHROW(Namelist::from_string("&param11\n rad_full_sun = 0,\n/\n").check_cm1_names());   // cm1-ucla since e640474
  REQUIRE(c.radiation.full_sun);   // on unless rad_full_sun = 0
  REQUIRE(Namelist::known("rad_full_sun"));
  REQUIRE_NOTHROW(Namelist::from_string("&param2\n snd_thl_qt = 0,\n/\n").check_cm1_names());   // cm1-ucla since f18f4d5
  REQUIRE(Namelist::known("fix_cloud_start"));
  REQUIRE_FALSE(c.fix_cloud_start);   // only isnd = 16 has a cloud in its sounding
  REQUIRE((c.fix_free_slip && c.fix_calm_znt));   // cm1-ucla since 1915afa
  {
    Namelist m = nl;
    m.set("fix_free_slip", "0");
    m.set("fix_calm_znt", "0");
    const Config off = Config::from_namelist(m);
    REQUIRE_FALSE((off.fix_free_slip || off.fix_calm_znt));
  }
  {   // cm1k's own options are off unless asked for
    REQUIRE_FALSE((c.budgets || c.tke_shear || c.rain_fall || c.fix_wdiff || c.fix_water_mass || c.fix_mp_rounding || c.fallvel || !c.swaths.empty()));
    Namelist m = nl;
    for (const char* k : {"budgets", "tke_shear", "fix_wdiff", "fix_free_slip", "fix_calm_znt", "fix_clip_water", "fix_water_mass", "fix_top_subsidence", "output_sws", "output_shs"}) { REQUIRE(Namelist::known(k)); m.set(k, "1"); }
    const Config on = Config::from_namelist(m);
    REQUIRE((on.budgets && on.tke_shear == 1 && on.fix_wdiff && on.fix_free_slip && on.fix_calm_znt && on.fix_water_mass && on.fix_top_subsidence));
    REQUIRE(on.swaths == std::vector<std::string>{"sws", "shs"});
  }
  {   // rain: ventilation and advection of its own
    REQUIRE((c.rain_vent == 1 && !c.weno_rain));
    Namelist m = testing::rico_case(16, 16);
    REQUIRE((Config::from_namelist(m).rain_vent == 1 && !Config::from_namelist(m).weno_rain));
    m.set("weno_rain", "1"); m.set("rain_vent", "0");
    REQUIRE_THROWS_WITH(Config::from_namelist(m), Catch::Contains("weno_rain needs advwenos = 0"));
    m.set("advwenos", "0"); m.set("hadvordrs", "4"); m.set("vadvordrs", "4");
    REQUIRE((Config::from_namelist(m).rain_vent == 0 && Config::from_namelist(m).weno_rain && Config::from_namelist(m).advords == 4));
    for (const char* k : {"weno_rain", "rain_vent"}) {
      Namelist dry = nl;
      dry.set("advwenos", "0"); dry.set(k, k == std::string("weno_rain") ? "1" : "0");
      REQUIRE_THROWS_WITH(Config::from_namelist(dry), Catch::Contains("without ptype = 5"));
    }
  }
  {   // for Morrison only, there on by default (cm1-ucla since c07c3ce)
    REQUIRE_FALSE(c.fix_clip_water);
    Namelist m = testing::rico_case(16, 16);
    REQUIRE(Config::from_namelist(m).fix_clip_water);
    REQUIRE_FALSE(Config::from_namelist(m).fix_mp_rounding);
    m.set("fix_mp_rounding", "1");
    REQUIRE(Config::from_namelist(m).fix_mp_rounding);
    // it stops where it could not act
    const auto stops = [&](const char* key, const char* value, const std::string& why) {
      Namelist x = m;
      x.set(key, value);
      REQUIRE_THROWS_WITH(Config::from_namelist(x), Catch::Contains(why));
    };
    stops("do_subcloud_homog", ".true.", "fix_mp_rounding with do_subcloud_homog");
    stops("ptype", "0", "fix_mp_rounding without ptype");
    stops("eqtset", "1", "eqtset = 1");
    m.set("fix_clip_water", "0");
    REQUIRE_FALSE(Config::from_namelist(m).fix_clip_water);
  }
  {   // on where there is subsidence (cm1-ucla since 95bec57), with the air of the nudging targets if there are any
    Namelist m = testing::rico_case(16, 16);
    REQUIRE(Config::from_namelist(m).fix_top_subsidence == 1);
    m.set("fix_top_subsidence", "0");
    REQUIRE(Config::from_namelist(m).fix_top_subsidence == 0);
    m = testing::rico_case(16, 16);
    m.set("testcase", "0");
    REQUIRE(Config::from_namelist(m).fix_top_subsidence == 0);
    REQUIRE(Config::from_namelist(testing::tv_case(16, 16)).fix_top_subsidence == 2);
  }
  REQUIRE(Namelist::known("imove"));
  REQUIRE_FALSE(Namelist::known("rad_ful_sun"));
}
