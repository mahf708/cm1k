// Refinement: the state of a coarse run's restart file on a finer grid.

#include "cm1k_testing.hpp"

#include "driver/cm1k_model.hpp"
#include "init/cm1k_refine.hpp"

#include <catch2/catch.hpp>

#include <cmath>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

using namespace cm1k;

namespace {

testing::ThreadedMpi threaded_mpi;

// BOMEX sounding, r times finer than 100 m by 100 m
Namelist bomex(int nx, int ny, int nz, int r) {
  Namelist nl = testing::dry_case(nx*r, ny*r, nz);
  for (const auto& kv : std::vector<std::pair<const char*, const char*>>{{"testcase", "3"}, {"isnd", "19"}, {"iwnd", "9"}, {"iinit", "1"},
                             {"irandp", "1"}, {"iorigin", "2"}, {"ibalance", "0"}, {"stretch_z", "0"}, {"icor", "1"}, {"lspgrad", "2"}, {"fcor", "0.376e-4"}})
    nl.set(kv.first, kv.second);
  nl.set("dx", std::to_string(100.0/r)); nl.set("dy", std::to_string(100.0/r)); nl.set("dz", std::to_string(3000.0/nz));
  nl.set("ztop", "3000.0"); nl.set("dtl", std::to_string(1.0/r));
  return nl;
}

std::string file_name(const std::string& what, const Decomp& d) {
  return "refine_tests_" + what + "_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs) + ".nc";
}
void barrier() { MPI_Barrier(MPI_COMM_WORLD); }

double sum(const refine::Stencil& s) { return s.w[0] + s.w[1] + s.w[2] + s.w[3]; }

} // namespace

TEST_CASE("Stencils reproduce cubic and linear functions", "[refine]") {
  auto cubic = [](double x) { return 2 - x + 0.5*x*x + 0.25*x*x*x; };
  for (const int r : {1, 2, 3, 8})
    for (const bool face : {false, true})
      for (int i = -2*r; i < 4*r; ++i) {
        const auto s = refine::horizontal(i, r, face);
        const double x = face ? double(i)/r : (i + 0.5)/r - 0.5;      // in coarse points
        CAPTURE(r, face, i);
        REQUIRE(s.first + 1 <= x + 1e-12);
        REQUIRE(s.first + 2 > x - 1e-12);
        double v = 0;
        for (int a = 0; a < 4; ++a) v += s.w[a]*cubic(s.first + a);
        REQUIRE(v == Approx(cubic(x)).margin(1e-11));
        if (r == 1) REQUIRE((s.w[1] == 1 && s.first + 1 == i));
      }
  const std::vector<double> z{10, 30, 60, 100, 150, 220};
  for (const double x : {0.0, 10.0, 17.0, 30.0, 59.9, 60.0, 80.0, 140.0, 151.0, 220.0, 230.0}) {
    CAPTURE(x);
    const auto s = refine::vertical(x, z);
    REQUIRE(sum(s) == Approx(1));
    const bool inner = x >= 30 && x < 150;
    double v = 0;
    for (int a = 0; a < 4; ++a) {
      const int k = s.first + a;
      if (k < 0 || k > 5) { REQUIRE(s.w[a] == 0); continue; }
      v += s.w[a]*(inner ? cubic(z[std::size_t(k)]) : z[std::size_t(k)]);
    }
    REQUIRE(v == Approx(inner ? cubic(x) : std::min(220.0, std::max(10.0, x))));
  }
}

TEST_CASE("A refined run starts from the coarse state", "[refine]") {
  const int files = GENERATE(1, 2);
  const Config c = Config::from_namelist(bomex(18, 16, 30, 1));
  const Decomp d = testing::rows_of(testing::decomp(c.nx, c.ny));
  if (files > d.nodey) return;
  const std::string path = file_name("coarse", d);
  Model coarse(c, d);
  coarse.add_default_processes();
  initialize_case(coarse, InitConfig::from_namelist(bomex(18, 16, 30, 1), c));
  for (int n = 1; n <= 20; ++n) coarse.step();
  RestartOptions o;
  o.files = files;
  coarse.write_restart(path, o);
  barrier();

  // the same grid: the same state, but for the rounding of vapour minus its base state
  {
    Model same(c, d);
    same.add_default_processes();
    const auto st = refine_case(same, InitConfig::from_namelist(bomex(18, 16, 30, 1), c), path);
    REQUIRE(st.rx == 1);
    REQUIRE(st.mtime == coarse.mtime());
    REQUIRE(same.mtime() == 0);
    for (const std::string name : {"ua", "va", "wa", "tha", "ppi", "rho", "qa_qv"}) {
      CAPTURE(name);
      const auto a = coarse.fields().f3.at(name).a.to_host(), b = same.fields().f3.at(name).a.to_host();
      double worst = 0;
      for (int k = 1; k <= c.nz; ++k) for (int j = 1; j <= d.nj; ++j) for (int i = 1; i <= d.ni; ++i) worst = std::max(worst, std::fabs(double(a(i, j, k)) - double(b(i, j, k))));
      REQUIRE(worst <= (name == "qa_qv" ? 1e-8 : name == "rho" ? 1e-6 : 0.0));
    }
  }

  // three times finer, with other levels, on many ranks and on one
  const Namelist fine = bomex(18, 16, 75, 3);
  const Config cf = Config::from_namelist(fine);
  const Decomp many = testing::decomp(cf.nx, cf.ny), one = Decomp::serial(cf.nx, cf.ny);
  std::vector<std::uint64_t> sums;
  for (const Decomp& to : {many, one}) {
    if (to.numprocs == 1 && many.numprocs > 1 && files > 1) continue;
    Model m(cf, to);
    m.add_default_processes();
    const auto st = refine_case(m, InitConfig::from_namelist(fine, cf), path);
    REQUIRE((st.rx == 3 && st.ry == 3 && st.nz == 30));
    for (const auto& f : st.fields) {
      CAPTURE(f.name, f.coarse_mean, f.mean, f.coarse_max, f.max);
      if (f.name == "tha" || f.name == "ppi") REQUIRE(f.max <= f.coarse_max);
      if (f.name == "qa_qv") REQUIRE(f.mean == Approx(f.coarse_mean).epsilon(2e-3));
      if (f.name == "ua" || f.name == "va" || f.name == "wa") REQUIRE(f.max <= 1.1*f.coarse_max);
      if (f.name == "ua") REQUIRE(f.mean == Approx(f.coarse_mean).epsilon(1e-2));
    }
    sums.push_back(m.checksum());
    const double w0 = std::max(0.05, st.fields[2].coarse_max);
    for (int n = 1; n <= 30; ++n) m.step();
    REQUIRE(m.nonfinite().empty());
    const auto w = m.state().wa.to_host();
    double most = 0;
    for (int k = 1; k <= cf.nz; ++k) for (int j = 1; j <= to.nj; ++j) for (int i = 1; i <= to.ni; ++i) most = std::max(most, std::fabs(double(w(i, j, k))));
    REQUIRE(most < 2*w0);                          // no burst after the start
    sums.push_back(m.checksum());
  }
  for (std::size_t n = 2; n < sums.size(); ++n) REQUIRE(sums[n] == sums[n - 2]);

  // what does not fit is refused
  auto fails = [&](const Namelist& nl) {
    const Config x = Config::from_namelist(nl);
    Model m(x, testing::decomp(x.nx, x.ny));
    m.add_default_processes();
    try { refine_case(m, InitConfig::from_namelist(nl, x), path); } catch (const std::exception&) { return true; }
    return false;
  };
  REQUIRE(fails(bomex(17, 16, 30, 1)));            // not a multiple
  Namelist other = bomex(18, 16, 30, 2);
  other.set("dx", "40.0");
  REQUIRE(fails(other));                           // another domain
  other = bomex(18, 16, 30, 2);
  other.set("imove", "1"); other.set("umove", "3.0"); other.set("vmove", "0.0");
  REQUIRE(fails(other));                           // another moving frame
  barrier();
  if (d.myid == 0) { std::remove(path.c_str()); for (int p = 0; p < files; ++p) std::remove(restart_part(path, p).c_str()); }
  barrier();
}
