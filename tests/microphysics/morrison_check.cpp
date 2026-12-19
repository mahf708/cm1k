// morrison_check [-v] <step dir>...
//   Runs the port on each per-routine Morrison dump and compares it with the
//   Fortran's output. Exit status 0 only if every owned point of every field
//   has the same bits.
// morrison_check --time <step dir> [tile [repeats [columns per block]]]
//   Times the port on the dump's columns repeated tile x tile times.
#include "morrison_replay.hpp"

#include <cstdlib>
#include <iostream>

using namespace cm1k;
using testing::MorrisonCase;

static int check(const std::string& dir, bool verbose) {
  MorrisonCase c(dir);
  c.run();
  size_t nbad = 0, n = 0;
  const auto diffs = c.compare();
  for (const auto& d : diffs) {
    nbad += d.ndiff;
    n += d.n;
    if (verbose || d.ndiff)
      std::printf("  %-7s differ %9zu of %9zu  changed %9zu  max|d| %.3e  max|ref| %.3e  rms(d)/rms(change) %.2e\n",
                  d.name.c_str(), d.ndiff, d.n, d.nchanged, d.max_abs, d.max_ref, d.rel_incr());
  }
  std::printf("%s: %d x %d x %d, ihail %d irain %d eqtset %d, %zu fields: %s\n", dir.c_str(), c.ni, c.nj, c.nk, c.opt.ihail,
              c.opt.irain, c.opt.eqtset, diffs.size(), nbad ? "DIFFER" : "BIT-IDENTICAL");
  return nbad != 0;
}

static void time(const std::string& dir, int tile, int repeats, int block) {
  MorrisonCase c(dir);
  const int ni = c.ni * tile, nj = c.nj * tile, nk = c.nk, ni0 = c.ni, nj0 = c.nj;
  const std::array<int, 3> lb{1, 1, 0}, ub{ni, nj, nk + 1};
  FArray3 rho("rho", lb, ub), prs("prs", lb, ub), t("t", lb, ub);
  FArray4 q("q", {1, 1, 0, 1}, {ni, nj, nk + 1, 10});
  morrison::Output out;
  out.rain = FArray2("rain", {1, 1}, {ni, nj});
  out.prate = FArray2("prate", {1, 1}, {ni, nj});
  const auto rho0 = c.rho, prs0 = c.prs, t0 = c.t;
  const auto q0 = c.q;
  const morrison::Morrison m(c.opt, ni, nj, nk, block);
  double best = 1e30;
  for (int r = 0; r < repeats; ++r) {
    Kokkos::parallel_for(box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      const int i0 = (i - 1) % ni0 + 1, j0 = (j - 1) % nj0 + 1;
      rho(i, j, k) = rho0(i0, j0, k); prs(i, j, k) = prs0(i0, j0, k); t(i, j, k) = t0(i0, j0, k);
      for (int n = 1; n <= 10; ++n) q(i, j, k, n) = q0(i0, j0, k, n);
    });
    Kokkos::fence();
    Kokkos::Timer tm;
    m.mp_graupel(c.dt, c.dzq, rho, prs, t, q, out);
    Kokkos::fence();
    best = std::min(best, tm.seconds());
  }
  std::printf("%d x %d x %d: %.5f s, %.1f million points/s, work space %.0f MB\n", ni, nj, nk, best,
              1.0e-6 * ni * nj * nk / best, 1.0e-6 * double(m.work_bytes()));
}

int main(int argc, char** argv) {
  Kokkos::ScopeGuard kokkos(argc, argv);
  int bad = 0;
  try {
    const std::vector<std::string> a(argv + 1, argv + argc);
    if (a.size() >= 2 && a[0] == "--time") {
      time(a[1], a.size() > 2 ? std::stoi(a[2]) : 1, a.size() > 3 ? std::stoi(a[3]) : 5, a.size() > 4 ? std::stoi(a[4]) : 0);
      return 0;
    }
    bool verbose = false;
    for (const auto& d : a) {
      if (d == "-v") verbose = true;
      else bad += check(d, verbose);
    }
  } catch (const std::exception& e) {
    std::cerr << "morrison_check: " << e.what() << "\n";
    return 2;
  }
  return bad ? 1 : 0;
}
