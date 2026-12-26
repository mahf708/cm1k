// Properties of the dynamics that need no reference data. Agreement with the
// Fortran is checked on Perlmutter with tests/validation/cm1k_validate.

#include <catch2/catch.hpp>

#include "cm1k_isentropic.hpp"
#include "driver/cm1k_model.hpp"

using namespace cm1k;
using testing::isentropic;
using testing::maxabs;

namespace {

const double eps = sizeof(Real) == 4 ? 1.2e-7 : 2.3e-16;

} // namespace

TEST_CASE("Uniform flow stays uniform", "[dyncore]") {
  const Config c = Config::from_namelist(testing::dry_case(16, 16, 12));
  Model m(c, testing::decomp(c.nx, c.ny));
  isentropic(m, 7.0, -3.0, 0.0);
  for (int n = 0; n < 10; ++n) m.step();
  REQUIRE(maxabs(m, m.state().ua, 7.0) < 1.0e4*eps);
  REQUIRE(maxabs(m, m.state().va, -3.0) < 1.0e4*eps);
  REQUIRE(maxabs(m, m.state().wa, 0.0) < 1.0e4*eps);
  REQUIRE(maxabs(m, m.state().tha, 0.0) < 1.0e4*eps);
}

TEST_CASE("cfl_sum limits the sum of the three Courant numbers", "[dyncore][cfl_sum]") {
  Namelist nl = testing::dry_case(16, 18, 16);
  auto courant = [&](Real u, Real v, const char* s, Real w = 0.0_r) {
    nl.set("cfl_sum", s);
    const Config c = Config::from_namelist(nl);
    Model m(c, testing::decomp(c.nx, c.ny));
    isentropic(m, u, v, 0.0);
    Kokkos::deep_copy(m.state().wa.view(), w);
    return m.dyn().courant(m.dt())/double(m.dt()*m.grid().rdx);   // m/s, dx = dy
  };
  nl.set("adapt_dt", "1"); nl.set("viscosity", "1.5e-5"); nl.set("pr_num", "0.72");
  for (const char* n : {"dx", "dy"}) nl.set(n, "100.0");
  REQUIRE(courant(-6.0_r, 6.0_r, "0.0") == Approx(6*std::sqrt(2.0)).epsilon(1e-5));    // diagonal wind: the sum is 1.41 times the root
  REQUIRE(courant(-6.0_r, 6.0_r, "1.25") == Approx(12/1.25).epsilon(1e-5));
  REQUIRE(courant(-6.0_r, 1.0_r, "1.25") == Approx(std::sqrt(37.0)).epsilon(1e-5));    // along x CM1's rule is the stricter one

  const double mh = 100.0/nl.getd("dz", 0);                                            // dx / dz
  REQUIRE(courant(3.0_r, -4.0_r, "0.0", -2.5_r) == Approx(std::sqrt(9+16+2.5*2.5*mh*mh)).epsilon(1e-5));
  REQUIRE(courant(3.0_r, -4.0_r, "1.25", -2.5_r) == Approx((3+4+2.5*mh)/1.25).epsilon(1e-5));

  // a run at the limit: the step follows the sum, and without the option it is longer
  double dt[2];
  for (const bool on : {false, true}) {
    nl.set("cfl_sum", on ? "1.25" : "0.0");
    nl.set("dtl", "12.0");
    const Config c = Config::from_namelist(nl);
    Model m(c, testing::decomp(c.nx, c.ny));
    isentropic(m, -6.0, 6.0, 1.0);
    if (on) REQUIRE(m.dt() <= 1.0001*1.25*100.0/12.0);            // the first step, too
    for (int n = 0; n < 12; ++n) m.step();
    const double limit = m.dyn().courant(m.dt());                // of the present state with the next step
    REQUIRE(limit == Approx(1.0).epsilon(0.02));
    dt[on] = m.dt();
  }
  REQUIRE(dt[1] < 1.25/std::sqrt(2.0)*dt[0]);                    // the vertical motions add to the sum

  const auto fresh = [&](const char* order) {                     // without the name: by the order of the advection
    Namelist d = testing::dry_case(16, 18, 16);
    d.set("adapt_dt", "1"); d.set("viscosity", "1.5e-5"); d.set("pr_num", "0.72");
    for (const char* n : {"hadvordrs", "vadvordrs", "hadvordrv", "vadvordrv"}) d.set(n, order);
    if (std::string(order) != "5") { d.set("advwenos", "0"); d.set("advwenov", "0"); }
    return d;
  };
  REQUIRE(Config::from_namelist(fresh("4")).cfl_sum == 1.10_r);
  REQUIRE(Config::from_namelist(fresh("5")).cfl_sum == 1.25_r);
  REQUIRE(Config::from_namelist(fresh("6")).cfl_sum == 0.95_r);
  Namelist mixed = fresh("5");
  mixed.set("advwenos", "0"); mixed.set("hadvordrs", "4"); mixed.set("vadvordrs", "4");
  REQUIRE(Config::from_namelist(mixed).cfl_sum == 1.10_r);        // the smaller of the two
  mixed.set("adapt_dt", "0");
  REQUIRE(Config::from_namelist(mixed).cfl_sum == 0.0_r);         // a fixed step: only a warning
  REQUIRE(Config::from_namelist(mixed).cfl_sum_unstable == 1.26_r);
  {
    const Config c = Config::from_namelist(testing::dry_case(16, 18, 16));
    Model m(c, testing::decomp(c.nx, c.ny));
    isentropic(m, 3.0, -4.0, 0.0);
    REQUIRE(m.dyn().courant_sum(1.0_r) == Approx(double(3*m.grid().rdx+4*m.grid().rdy)).epsilon(1e-5));
  }

  for (const char* bad : {"-1.0", "1.5"}) { nl.set("cfl_sum", bad); REQUIRE_THROWS(Config::from_namelist(nl)); }
  nl.set("cfl_sum", "1.25"); nl.set("adapt_dt", "0");
  REQUIRE_THROWS(Config::from_namelist(nl));
}

TEST_CASE("Warm bubble: rises, keeps its mass, and does not depend on ranks", "[dyncore]") {
  const Config c = Config::from_namelist(testing::dry_case(16, 18, 16));
  const Decomp d = testing::decomp(c.nx, c.ny);
  Model m(c, d);
  isentropic(m, 5.0, 2.0, 1.0);
  for (int n = 0; n < 20; ++n) m.step();
  REQUIRE(m.nstep() == 20);
  const double w = maxabs(m, m.state().wa, 0.0);
  REQUIRE(w > 0.2);
  REQUIRE(w < 5.0);
  REQUIRE(m.dyn().dry_mass()/m.dyn().mass1() == Approx(1.0).epsilon(1.0e-6));
  const double cfl = m.dyn().courant(m.dt());
  REQUIRE(cfl > 0.1);
  REQUIRE(cfl < 1.0);

  // the same run on this rank alone, over the whole domain
  Model one(c, Decomp::serial(c.nx, c.ny));
  isentropic(one, 5.0, 2.0, 1.0);
  for (int n = 0; n < 20; ++n) one.step();
  REQUIRE(one.dyn().mass1() == m.dyn().mass1());
  const int io = d.myi1 - 1, jo = d.myj1 - 1;
  const auto& b = m.grid().b;
  for (const char* name : {"ua", "va", "wa", "ppi", "tha", "rho", "prs", "qa_qv"}) {
    const auto x = m.fields().f3.at(name).a, y = one.fields().f3.at(name).a;
    long bad = 0;
    Kokkos::parallel_reduce(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k, long& n) {
      n += x(i, j, k) != y(i + io, j + jo, k);
    }, bad);
    INFO(name);
    REQUIRE(bad == 0);
  }
}

TEST_CASE("A model without the physics its options ask for does not step", "[dyncore]") {
  Namelist nl = testing::dry_case(16, 16, 12);
  Model unset(Config::from_namelist(nl), testing::decomp(16, 16));
  REQUIRE_THROWS(unset.step());
  const std::vector<std::pair<const char*, const char*>> morrison{{"ptype", "5"}, {"ihail", "0"}, {"irain", "0"}, {"iautoc", "0"}, {"ndcnst", "70.0"}, {"efall", "0"}};
  for (const auto& kv : morrison) nl.set(kv.first, kv.second);
  Model m(Config::from_namelist(nl), testing::decomp(16, 16));
  REQUIRE_THROWS_WITH(m.require_complete(), Catch::Contains("microphysics"));
  m.add_default_processes();
  REQUIRE_NOTHROW(m.require_complete());
}
