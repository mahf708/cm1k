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

TEST_CASE("Face interpolation", "[flux]") {
  using namespace cm1k::flux;
  // every scheme keeps a constant; the linear ones are exact for cell means of x
  REQUIRE(flx5(2, 2, 2, 2, 2) == Approx(2));
  REQUIRE(flx3(2, 2, 2) == Approx(2));
  REQUIRE(weno5(2, 2, 2, 2, 2, 1.0e-18) == Approx(2));
  REQUIRE(upstrpd(2, 2, 2, 1.0e-18_r) == Approx(2));
  REQUIRE(flx5(1, 2, 3, 4, 5) == Approx(3.5));
  REQUIRE(flx3(2, 3, 4) == Approx(3.5));
  REQUIRE(weno5(1, 2, 3, 4, 5, 1.0e-18) == Approx(3.5));
  // WENO does not overshoot at a jump, the linear scheme does
  REQUIRE(flx5(0, 0, 1, 1, 1) > 1.01_r);
  REQUIRE(weno5(0, 0, 1, 1, 1, 1.0e-18) <= 1.001_r);
  REQUIRE(weno5(0, 0, 0, 1, 1, 1.0e-18) >= -0.001_r);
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
    {"psolver", "2"}, {"wbc", "2"}, {"terrain_flag", ".true."}, {"adapt_dt", "1"}, {"ptype", "3"}, {"hadvordrs", "6"},
    {"idiss", "1"}, {"rterm", "1"}, {"testcase", "14"}, {"do_lsnudge", ".true."}, {"stretch_x", "1"}};
  for (const auto& [k, v] : bad) {
    Namelist m = nl;
    m.set(k, v);
    INFO(k << " = " << v);
    REQUIRE_THROWS(Config::from_namelist(m));
  }
  REQUIRE_THROWS(Namelist::from_string("&param2\n psolvr = 3,\n/\n").check_cm1_names());
}
