// Compares the RRTMG port with per-routine dumps of the Fortran and times it.
//
//   rrtmg_check [options] <case dir>/rrtmg/step_NNNNNN ...
//     --data DIR    where RRTMG_LW_DATA and RRTMG_SW_DATA are
//     --ncol N      columns in a block (default: what fits in 1 GiB, or one per
//                   thread on a CPU)
//     --repeat N    time N more calls
//     --seeds N      random seeds from the column's index and step N (rad_index_seeds)
//     --save F       write lwten, swten, olr, gsw to F (the model's reals, i fastest)
//     --tol X       largest allowed difference relative to the field's maximum
// Exit status 1 if any difference exceeds the tolerance (default 0: same bits).
#include "rrtmg_replay.hpp"

#include <cstdlib>
#include <fstream>

using namespace cm1k;
using namespace cm1k::testing;

int main(int argc, char** argv) {
  Kokkos::ScopeGuard guard(argc, argv);
  std::string data, save;
  rrtmg::Rrtmg::Seeds seeds;
  int ncol = 0, repeat = 0, bad = 0;
  double tol = 0;
  std::vector<std::string> dirs;
  for (int a = 1; a < argc; ++a) {
    const std::string s = argv[a];
    if (s == "--data") data = argv[++a];
    else if (s == "--ncol") ncol = std::atoi(argv[++a]);
    else if (s == "--repeat") repeat = std::atoi(argv[++a]);
    else if (s == "--seeds") { seeds.by_index = true; seeds.step = std::atoi(argv[++a]); }
    else if (s == "--save") save = argv[++a];
    else if (s == "--tol") tol = std::atof(argv[++a]);
    else dirs.push_back(s);
  }
  for (const auto& dir : dirs) {
    RrtmgCase c(dir);
    const auto r = c.make(data, ncol);
    seeds.nx = c.opt.ni;
    c.run(r, {}, seeds);
    if (!save.empty()) {
      std::ofstream f(save, std::ios::binary);
      auto put = [&](auto&& h, int nk) {
        for (int k = 1; k <= nk; ++k) for (int j = 1; j <= c.opt.nj; ++j) for (int i = 1; i <= c.opt.ni; ++i) { const Real x = h(i, j, k); f.write(reinterpret_cast<const char*>(&x), sizeof x); }
      };
      put(c.lw.lwten.to_host(), c.nk);
      put(c.sw.swten.to_host(), c.nk);
      const auto olr = c.lw.olr.to_host(), gsw = c.sw.gsw.to_host();
      put([&](int i, int j, int) { return olr(i, j); }, 1);
      put([&](int i, int j, int) { return gsw(i, j); }, 1);
    }
    const int n = r.block_columns();
    std::printf("%s: %d x %d columns, %d levels, %d longwave layers, blocks of %d columns (%.1f kB each)\n", dir.c_str(),
                c.opt.ni, c.opt.nj, c.nk, r.nlayers(), n, double(r.scratch_bytes(n))/n/1024.0);
    for (const auto& d : c.compare()) {
      const bool fail = !(d.rel() <= tol);
      bad += fail;
      std::printf("  %-8s max|ref| %10.3e  max|diff| %10.3e  rel %8.1e  rms rel %8.1e  mean diff %10.2e  differ %zu of %zu%s\n",
                  d.name.c_str(), d.max_ref, d.max_abs, d.rel(), d.rel_rms(), d.mean, d.ndiff, d.n,
                  d.ndiff == 0 ? "  identical" : fail ? "  <-- FAIL" : "");
    }
    if (repeat > 0) {
      Kokkos::Timer t;
      for (int i = 0; i < repeat; ++i) c.run(r);
      const double s = t.seconds()/repeat;
      std::printf("  time per call %.4f s, %.2f microseconds per column\n", s, 1.0e6*s/(c.opt.ni*c.opt.nj));
    }
  }
  std::printf("%s\n", bad ? "FAIL" : "PASS");
  return bad ? 1 : 0;
}
