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
