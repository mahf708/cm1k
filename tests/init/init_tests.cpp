#include "cm1k_testing.hpp"

#include "driver/cm1k_diag.hpp"
#include "init/cm1k_init.hpp"
#include "init/cm1k_random.hpp"

#include <catch2/catch.hpp>

#include <cmath>
#include <filesystem>
#include <utility>
#include <vector>

using namespace cm1k;

namespace {
// BOMEX sounding and forcing, dynamics only, warm bubble and random numbers.
Namelist bomex(int nx, int ny, int nz) {
  Namelist nl = testing::dry_case(nx, ny, nz);
  for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"testcase", "3"}, {"isnd", "19"}, {"iwnd", "9"}, {"iinit", "1"},
                             {"irandp", "1"}, {"iorigin", "2"}, {"ibalance", "0"}, {"stretch_z", "0"}, {"icor", "1"}, {"lspgrad", "2"}, {"fcor", "0.376e-4"}})
    nl.set(k, v);
  return nl;
}
} // namespace

TEST_CASE("Random numbers are gfortran's", "[init]") {
  // bits printed by gfortran 14.3: real(4) random_number after init3d.F's seed
  // (the first draw, 3F1EEAFE, is made by init3d.F itself)
#ifndef CM1K_DOUBLE_PRECISION
  FortranRandom r;
  for (std::uint32_t bits : {0x3F3585EDu, 0x3F28FBEFu, 0x3CE494E0u, 0x3E44B9DCu})
    REQUIRE(Kokkos::bit_cast<std::uint32_t>(r.next()) == bits);
#endif
  // skipping is the same as drawing
  FortranRandom a, b;
  const FortranRandom::Jump j(1237);
  for (int n = 0; n < 2 * 1237; ++n) a.next_bits();
  b.skip(j);
  b.skip(1237);
  REQUIRE(a.position() == b.position());
  REQUIRE(a.next_bits() == b.next_bits());
}

TEST_CASE("Stretched grid reaches its top and checks its options", "[init]") {
  Namelist nl = bomex(8, 8, 56);
  for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"stretch_z", "1"}, {"ztop", "2980.0"}, {"str_bot", "1000.0"}, {"str_top", "2500.0"},
                             {"dz_bot", "40.0"}, {"dz_top", "80.0"}})
    nl.set(k, v);
  const Config c = Config::from_namelist(nl);
  Grid g;
  g.allocate(Bounds::make(Decomp::serial(8, 8), c.nz));
  g.set_spacing(c.dx, c.dy, c.dz);
  init_vertical_grid(InitConfig::from_namelist(nl, c), g);
  const auto zf = g.zf.to_host();
  REQUIRE(zf(1) == 0.0_r);
  REQUIRE(double(zf(2)) == Approx(40.0));
  REQUIRE(double(zf(57)) == Approx(2980.0));
  nl.set("str_top", "2400.0");
  REQUIRE_THROWS(init_vertical_grid(InitConfig::from_namelist(nl, c), g));
  nl.set("isnd", "7");
  REQUIRE_THROWS(InitConfig::from_namelist(nl, c));
}

TEST_CASE("BOMEX dynamics: initial state and run do not depend on ranks; restart is exact", "[init]") {
  const Namelist nl = bomex(18, 16, 60);
  const Config c = Config::from_namelist(nl);
  const InitConfig ic = InitConfig::from_namelist(nl, c);
  const Decomp d = testing::decomp(c.nx, c.ny);
  Model m(c, d), one(c, Decomp::serial(c.nx, c.ny));
  for (Model* x : {&m, &one}) { initialize_case(*x, ic); x->add_default_processes(); }
  REQUIRE(m.checksum() == one.checksum());
  const Stats s0 = domain_stats(m);
  REQUIRE(s0.thpmax > 1.0);
  REQUIRE(s0.thpmax < 1.1);
  REQUIRE(s0.umin == Approx(-8.75));

  const std::string dir = "init_tests_dump_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs);
  for (int n = 1; n <= 6; ++n) {
    m.step(); one.step();
    if (n == 3) m.write_dump(dir);
  }
  REQUIRE(m.checksum() == one.checksum());
  const Profiles p = horizontal_profiles(m), q = horizontal_profiles(one);
  for (int k = 0; k < c.nz; ++k) {
    REQUIRE(p.th[k] == Approx(q.th[k]).epsilon(1.0e-12));
    REQUIRE(p.wpwp_zf[k] == Approx(q.wpwp_zf[k]).epsilon(1.0e-6).margin(1.0e-12));
  }
  REQUIRE(p.th[0] == Approx(298.7).margin(0.5));

#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) MPI_Barrier(d.comm);
#endif
  Model again(c, d);
  again.add_default_processes();
  again.load_dump(dir, 3);
  REQUIRE(again.mtime() == Approx(9.0));
  REQUIRE(again.dyn().mass1() == m.dyn().mass1());
  if (d.numprocs > 1) REQUIRE_THROWS(one.load_dump(dir, 3));   // another decomposition
  for (int n = 4; n <= 6; ++n) again.step();
  REQUIRE(again.checksum() == m.checksum());
#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) MPI_Barrier(d.comm);
#endif
  if (d.myid == 0) std::filesystem::remove_all(dir);
}
