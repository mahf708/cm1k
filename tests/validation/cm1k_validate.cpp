// Compares the dynamics with dumps of the Fortran oracle.
//
//   cm1k_validate <case dir> stages N...   one step at a time
//   cm1k_validate <case dir> run N...      free run from step 0 to each N
//   cm1k_validate <case dir> time N        N steps from step 0, timing only
// options (after the numbers): --tol X     largest allowed difference relative
//                                          to the field's maximum; 0: same bits
//                              --tile X Y  repeat the case's periodic domain
//                                          X by Y times (needs a one-rank dump)
//                              --write D   write the state at each N to D
//
// <case dir> holds namelist.input and dump/ (cm1dump format). `stages` needs
// the dumps step_N.s1, .s2, .mp (after solve1, solve2 and the microphysics),
// which the oracle writes with CM1_DUMP_STAGES. It checks each part from the
// Fortran's own input:
//   solve1   step_N.s1 (time n fields)  -> tendencies   vs step_N.s1
//            (only without sub-grid turbulence, whose tendencies are included)
//   solve2   step_N.s1                  -> RK3 stages    vs step_N.s2
//   pdefq    step_N.s2                  -> positive qv   vs step_N.mp (ptype = 0)
//   morrison step_N.s2                  -> microphysics  vs step_N.mp (ptype = 5)
//   solve3   step_N.mp                  -> end of step   vs step_N
// Differences are over owned points. Exit status 1 if any exceeds the tolerance.

#include "driver/cm1k_model.hpp"
#include "microphysics/cm1k_morrison_process.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <vector>

using namespace cm1k;

namespace {

int g_rank = 0;
int g_bad = 0;
double g_tol = 0;

struct Cmp {
  double maxdiff = 0, refmax = 0;
  double ndiff = 0;
};

// Checksum of the owned prognostic fields that depends on every bit and every
// point's global position, but not on the decomposition or the execution space:
// equal checksums mean equal states.
std::uint64_t checksum(Model& m) {
  std::vector<std::string> names{"ua", "va", "wa", "ppi", "tha", "rho", "prs"};
  for (const auto& q : m.config().qname) names.push_back("qa_" + q);
  if (m.config().use_tke()) names.push_back("tkea");
  const auto& b = m.grid().b;
  const auto& d = m.decomp();
  std::uint64_t total = 0, seed = 0;
  for (const auto& n : names) {
    const auto a = m.fields().f3.at(n).a;
    const int i0 = d.myi1 - 1, j0 = d.myj1 - 1;
    const std::uint64_t nx = d.nx, ny = d.ny, s0 = ++seed << 40;
    std::uint64_t h = 0;
    Kokkos::parallel_reduce("checksum", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k, std::uint64_t& sum) {
      std::uint64_t x = Kokkos::bit_cast<std::uint64_t>(double(a(i, j, k)));
      x ^= (s0 + std::uint64_t(i0 + i) + nx * (std::uint64_t(j0 + j) + ny * std::uint64_t(k))) * 0x9E3779B97F4A7C15ull;
      x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;   // splitmix64
      x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
      sum += x ^ (x >> 31);
    }, h);
    total += h;
  }
#ifdef CM1K_HAVE_MPI
  MPI_Allreduce(MPI_IN_PLACE, &total, 1, MPI_UINT64_T, MPI_SUM, d.comm);
#endif
  return total;
}

void compare(Model& m, const std::string& field, const DumpReader& r, const std::string& ref_name, const char* label) {
  if (!r.has(ref_name)) return;
  const auto& e = m.fields().f3.at(field);
  const auto& b = m.grid().b;
  FArray3 ref("ref", {e.a.lb(0), e.a.lb(1), e.a.lb(2)}, {e.a.ub(0), e.a.ub(1), e.a.ub(2)});
  m.read_field(r, ref_name, ref, e.stag);
  const auto a = e.a;
  const int i2 = b.ni + (e.stag == Stagger::U), j2 = b.nj + (e.stag == Stagger::V);
  const bool rf = (field == "rf");
  const bool wten = (field == "wten1" || field == "tketen");
  const int k1 = wten ? 2 : 1, k2 = (e.stag == Stagger::W && !wten) || rf ? b.nk + 1 : b.nk;
  Cmp c;
  Kokkos::parallel_reduce("compare", box3(1, i2, 1, j2, k1, k2),
    KOKKOS_LAMBDA(int i, int j, int k, double& d, double& rm, double& n) {
      const double x = a(i, j, k), y = ref(i, j, k);
      double ad = Kokkos::fabs(x - y);
      if (ad != ad) ad = 1.0e300;
      if (ad > d) d = ad;
      if (Kokkos::fabs(y) > rm) rm = Kokkos::fabs(y);
      if (ad != 0.0) n += 1.0;
    }, Kokkos::Max<double>(c.maxdiff), Kokkos::Max<double>(c.refmax), Kokkos::Sum<double>(c.ndiff));
  c.maxdiff = allreduce_max(m.decomp(), c.maxdiff);
  c.refmax = allreduce_max(m.decomp(), c.refmax);
#ifdef CM1K_HAVE_MPI
  MPI_Allreduce(MPI_IN_PLACE, &c.ndiff, 1, MPI_DOUBLE, MPI_SUM, m.decomp().comm);
#endif
  const double rel = c.refmax > 0 ? c.maxdiff / c.refmax : c.maxdiff;
  // Exner perturbations are differences of numbers near 1, so their error is
  // round-off of 1, however small the perturbation itself is.
  const bool exner = field == "ppi" || field == "pp3d" || field == "ppx";
  const double eps = std::numeric_limits<Real>::epsilon();
  const double floor = g_tol == 0 ? 0.0 : exner ? 4 * eps : field == "ppten" ? 4 * eps / m.dt() : 0.0;
  const bool bad = !(rel <= g_tol || c.maxdiff <= floor);
  g_bad += bad;
  if (g_rank == 0)
    std::printf("  %-10s %-12s max|ref| %10.3e  max|diff| %10.3e  rel %9.2e  points %9.0f%s\n", label, field.c_str(),
                c.refmax, c.maxdiff, rel, c.ndiff, c.maxdiff == 0 ? "  identical" : bad ? "  <-- FAIL" : "");
}

// Set the time-n state from a stage dump.
void set_state(Model& m, const DumpReader& r) {
  auto& f = m.fields().f3;
  for (const char* n : {"ua", "va", "wa", "ppi", "tha", "rho", "prs", "ppx"}) m.read_field(r, n, f.at(n).a, f.at(n).stag);
  for (const auto& q : m.config().qname) m.read_field(r, "qa_" + q, f.at("qa_" + q).a, Stagger::C);
  if (m.config().use_tke()) m.read_field(r, "tkea", f.at("tkea").a, Stagger::W);
  if (m.config().ptype >= 1)
    for (const char* n : {"qpten", "qtten", "qvten", "qcten"}) m.read_field(r, n, f.at(n).a, Stagger::C);
  m.dyn().initialize(false);
  m.dyn().set_mass1(r.mass1());
}
std::vector<std::string> new_fields(const Model& m, bool diabatic) {
  std::vector<std::string> v{"u3d", "v3d", "w3d", "pp3d", "th3d", "rho", "prs", "ppx"};
  for (const auto& q : m.config().qname) v.push_back("q3d_" + q);
  if (m.config().use_tke()) v.push_back("tke3d");
  if (diabatic && m.config().ptype >= 1) for (const char* n : {"qpten", "qtten", "qvten", "qcten"}) v.push_back(n);
  return v;
}

void check_stages(Model& m, MorrisonProcess& morrison, const std::string& root, int step) {
  const DumpReader s1(m.dump_dir(root, step, "s1")), s2(m.dump_dir(root, step, "s2")), mp(m.dump_dir(root, step, "mp")),
      end(m.dump_dir(root, step));
  auto& f = m.fields().f3;
  const auto& cfg = m.config();
  if (g_rank == 0) std::printf("step %d\n", step);
  std::vector<std::string> ten{"uten1", "vten1", "wten1", "thten1", "ppten"};
  for (const auto& q : cfg.qname) ten.push_back("qten_" + q);

  if (!cfg.use_tke()) {
    set_state(m, s1);
    m.dyn().begin_tendencies();
    LargeScaleForcing lsf;
    if (cfg.testcase >= 1) lsf.add_tendencies(m);
    m.dyn().end_tendencies(m.dt());
    for (const auto& n : ten) compare(m, n, s1, n, "solve1");
  }

  set_state(m, s1);
  for (const auto& n : ten) m.read_field(s1, n, f.at(n).a, f.at(n).stag);
  if (cfg.use_tke()) m.read_field(s1, "tketen", f.at("tketen").a, Stagger::W);
  m.dyn().advance(m.dt(), m.nsound());
  for (const auto& n : new_fields(m, true)) compare(m, n, s2, n, "solve2");
  if (g_rank == 0) std::printf("  %-10s %-12s %.17g  ref %.17g\n", "solve2", "mass2", m.dyn().mass2(), s2.mass2());

  if (cfg.ptype == 0) {
    for (const auto& n : new_fields(m, true)) m.read_field(s2, n, f.at(n).a, f.at(n).stag);
    PositiveVapor().adjust(m);
    compare(m, "q3d_qv", mp, "q3d_qv", "pdefq");
  }
  if (cfg.ptype == 5) {
    for (const auto& n : new_fields(m, true)) m.read_field(s2, n, f.at(n).a, f.at(n).stag);
    morrison.initialize(m);   // acts once
    morrison.adjust(m);
    for (const char* n : {"th3d", "pp3d", "rho", "prs"}) compare(m, n, mp, n, "morrison");
    for (const auto& q : cfg.qname) compare(m, "q3d_" + q, mp, "q3d_" + q, "morrison");
  }

  for (const auto& n : new_fields(m, true)) m.read_field(mp, n, f.at(n).a, f.at(n).stag);
  m.dyn().finish(m.dt());
  for (const char* n : {"ua", "va", "wa", "ppi", "tha", "rho", "prs"}) compare(m, n, end, n, "solve3");
  for (const auto& q : cfg.qname) compare(m, "qa_" + q, end, "qa_" + q, "solve3");
  if (cfg.use_tke()) compare(m, "tkea", end, "tkea", "solve3");
  // ppx, rr, rf and the diabatic tendencies are next dumped by the next step's s1
  const std::string next = m.dump_dir(root, step + 1, "s1");
  if (FILE* t = std::fopen((next + "/index.txt").c_str(), "r")) {
    std::fclose(t);
    const DumpReader n1(next);
    for (const char* n : {"ppx", "rr", "rf"}) compare(m, n, n1, n, "solve3");
    if (cfg.ptype >= 1) for (const char* n : {"qpten", "qtten", "qvten", "qcten"}) compare(m, n, n1, n, "solve3");
  }
}

void write_state(Model& m, const std::string& dir) {
  DumpWriter w(DumpReader::step_dir(dir, m.nstep()), m.nstep(), m.mtime());
  for (const char* n : {"ua", "va", "wa", "ppi", "tha", "rho", "prs"}) w.write<3>(n, m.fields().f3.at(n).a);
  for (const auto& q : m.config().qname) w.write<3>("qa_" + q, m.fields().f3.at("qa_" + q).a);
}

int run(int argc, char** argv) {
  if (argc < 4) { std::fprintf(stderr, "usage: cm1k_validate <case dir> stages|run|time N... [--tol X] [--tile X Y] [--write D]\n"); return 2; }
  const std::string dir = argv[1], mode = argv[2];
  std::vector<int> steps;
  std::string write_dir;
  int tx = 1, ty = 1;
  // default: round-off accumulated over one step (stages)
  g_tol = sizeof(Real) == 4 ? 2.0e-4 : 2.0e-10;
  for (int n = 3; n < argc; ++n) {
    if (!std::strcmp(argv[n], "--tol") && n + 1 < argc) g_tol = std::atof(argv[++n]);
    else if (!std::strcmp(argv[n], "--tile") && n + 2 < argc) { tx = std::atoi(argv[++n]); ty = std::atoi(argv[++n]); }
    else if (!std::strcmp(argv[n], "--write") && n + 1 < argc) write_dir = argv[++n];
    else steps.push_back(std::atoi(argv[n]));
  }
  Config cfg = Config::from_namelist(Namelist::from_file(dir + "/namelist.input"));
  cfg.nx *= tx;
  cfg.ny *= ty;
#ifdef CM1K_HAVE_MPI
  const Decomp d = Decomp::make(MPI_COMM_WORLD, cfg.nx, cfg.ny);
#else
  const Decomp d = Decomp::serial(cfg.nx, cfg.ny);
#endif
  g_rank = d.myid;
  const std::string root = dir + "/dump";
  Model m(cfg, d);
  m.load_dump(root, 0);
  const DumpReader r0(m.dump_dir(root, 0));
  if (g_rank == 0)
    std::printf("%s: %d x %d x %d on %d x %d ranks, Real %d bytes, %s, nsound %d\n", dir.c_str(), cfg.nx, cfg.ny, cfg.nz,
                d.nodex, d.nodey, int(sizeof(Real)), ExeSpace::name(), m.nsound());
  if (g_rank == 0)
    std::printf("  mass1 %.17g  ref %.17g  diff %.2e\n", m.dyn().mass1(), r0.mass1(), m.dyn().mass1() / r0.mass1() - 1.0);

  if (mode == "stages") {
    MorrisonProcess morrison;
    for (int n : steps) check_stages(m, morrison, root, n);
  } else if (mode == "run" || mode == "time") {
    m.add_default_processes();
    m.require_complete();
    for (int n : steps) {
      Kokkos::fence();
      Kokkos::Timer t;
      const int n0 = m.nstep();
      while (m.nstep() < n) m.step();
      Kokkos::fence();
      const double sec = t.seconds();
      // collective, so not inside the rank-0 print
      const double cour = m.dyn().courant(m.dt());
      const double dmass = m.dyn().dry_mass() / m.dyn().mass1() - 1.0;
      if (g_rank == 0)
        std::printf("step %d: %.4f s per step, %.3e point-steps/s, courant %.3f, dry mass/initial - 1 = %.2e\n", n,
                    sec / (n - n0), double(cfg.nx) * cfg.ny * cfg.nz * (n - n0) / sec, cour, dmass);
      const std::uint64_t sum = checksum(m);
      if (g_rank == 0) std::printf("  state checksum %016llx\n", (unsigned long long)sum);
      if (mode == "run") {
        const DumpReader r(m.dump_dir(root, n));
        for (const char* v : {"ua", "va", "wa", "ppi", "tha", "rho", "prs"}) compare(m, v, r, v, "run");
        for (const auto& q : cfg.qname) compare(m, "qa_" + q, r, "qa_" + q, "run");
      }
      if (!write_dir.empty()) {
        char sub[32];
        std::snprintf(sub, sizeof sub, "/rank_%04d", d.myid);
        write_state(m, d.numprocs > 1 ? write_dir + sub : write_dir);
      }
    }
  } else {
    std::fprintf(stderr, "unknown mode %s\n", mode.c_str());
    return 2;
  }
  if (g_rank == 0) std::printf("%s: %d comparison(s) above tolerance %.1e\n", g_bad ? "FAIL" : "PASS", g_bad, g_tol);
  return g_bad ? 1 : 0;
}

} // namespace

int main(int argc, char** argv) {
#ifdef CM1K_HAVE_MPI
  MPI_Init(&argc, &argv);
#endif
  int rc = 1;
  {
    Kokkos::ScopeGuard guard(argc, argv);
    try {
      rc = run(argc, argv);
    } catch (const std::exception& e) {
      std::fprintf(stderr, "cm1k_validate: %s\n", e.what());
#ifdef CM1K_HAVE_MPI
      MPI_Abort(MPI_COMM_WORLD, 1);
#endif
    }
  }
#ifdef CM1K_HAVE_MPI
  MPI_Finalize();
#endif
  return rc;
}
