// Properties of the dynamics that need no reference data. Agreement with the
// Fortran is checked on Perlmutter with tests/validation/cm1k_validate.

#include <catch2/catch.hpp>

#include "cm1k_testing.hpp"
#include "driver/cm1k_model.hpp"
#include "share/cm1k_math.hpp"

#include <cmath>

using namespace cm1k;

namespace {

// Dry atmosphere of constant potential temperature (300 K) at rest or in
// uniform flow, hydrostatic in the model's discrete sense, plus a warm bubble.
void isentropic(Model& m, double u, double v, double bubble) {
  const auto& c = m.config();
  const auto& k = m.constants();
  const auto& g = m.grid();
  const auto& b = g.b;
  auto set = [&](const FArray1& a, auto f) {
    auto h = a.to_host();
    for (int n = h.lb(0); n <= h.ub(0); ++n) h(n) = Real(f(n));
    Kokkos::deep_copy(a.view(), h.view());
  };
  const double th = 300.0, dz = c.dz;
  auto pi = [&](double z) { return 1.0 - double(k.g)*z/(double(k.cp)*th); };
  auto rho = [&](double z) { return 1.0e5*std::pow(pi(z), double(k.cpdrd))/(double(k.rd)*th*pi(z)); };
  auto zs = [&](int n) { return (n - 0.5)*dz; };
  for (const auto& a : {g.mh, g.rmh, g.mf, g.rmf}) set(a, [](int) { return 1.0; });
  for (const auto& a : {g.c1, g.c2}) set(a, [](int) { return 0.5; });
  set(g.zh, zs);
  set(g.zf, [&](int n) { return (n - 1)*dz; });
  set(g.pi0, [&](int n) { return pi(zs(n)); });
  for (const auto& a : {g.th0, g.thv0}) set(a, [&](int) { return th; });
  set(g.rth0, [&](int) { return 1.0/th; });
  set(g.rho0, [&](int n) { return rho(zs(n)); });
  set(g.rr0, [&](int n) { return 1.0/rho(zs(n)); });
  set(g.rf0, [&](int n) { return 0.5*(rho(zs(n - 1)) + rho(zs(n))); });
  set(g.rrf0, [&](int n) { return 2.0/(rho(zs(n - 1)) + rho(zs(n))); });
  set(g.prs0, [&](int n) { return 1.0e5*std::pow(pi(zs(n)), double(k.cpdrd)); });
  set(g.u0, [&](int) { return u; });
  set(g.v0, [&](int) { return v; });

  const auto& s = m.state();
  const auto& d = m.decomp();
  s.ua.fill(Real(u)); s.va.fill(Real(v)); s.wa.fill(0.0_r); s.ppi.fill(0.0_r); s.ppx.fill(0.0_r);
  Kokkos::deep_copy(s.qa.view(), 0.0_r);
  const auto tha = s.tha, rh = s.rho, prs = s.prs;
  const auto pi0 = g.pi0;
  const int io = d.myi1 - 1, jo = d.myj1 - 1;
  const Real cx = 0.5_r*Real(d.nx + 1), cy = 0.5_r*Real(d.ny + 1), cz = 0.4_r*Real(b.nk), amp = Real(bubble);
  const Constants kc = k;
  Kokkos::parallel_for(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int kk) {
    const Real x = (Real(i + io)-cx)/4.0_r, y = (Real(j + jo)-cy)/4.0_r, z = (Real(kk)-cz)/3.0_r;
    const Real r2 = x*x+y*y+z*z;
    tha(i, j, kk) = r2 < 1.0_r ? amp*(1.0_r-r2) : 0.0_r;
    prs(i, j, kk) = 1.0e5_r*pow_pos(pi0(kk), kc.cpdrd);
    rh(i, j, kk) = prs(i, j, kk)/(kc.rd*(300.0_r+tha(i, j, kk))*pi0(kk));
  });
  m.start();
  m.add_default_processes();
}

double maxabs(const Model& m, const FArray3& a, double ref) {
  const auto& b = m.grid().b;
  double x = 0;
  Kokkos::parallel_reduce(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k, double& mx) {
    const double v = Kokkos::fabs(double(a(i, j, k)) - ref);
    if (!(v <= mx)) mx = v;
  }, Kokkos::Max<double>(x));
  return allreduce_max(m.decomp(), x);
}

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
  nl.set("cm1setup", "1");
  nl.set("sgsmodel", "1");
  Model m(Config::from_namelist(nl), testing::decomp(16, 16));
  isentropic(m, 0.0, 0.0, 0.0);
  REQUIRE_THROWS(m.step());
}
