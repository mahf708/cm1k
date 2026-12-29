// Compares the dynamics with dumps of the Fortran oracle.
//
//   cm1k_validate <case dir> stages N...   one step at a time
//   cm1k_validate <case dir> turb N...     only the last check of `stages`
//   cm1k_validate <case dir> rad N...      radiation at the end of step N, from
//                                          the state dump of step N and the
//                                          radii in rrtmg/step_N (one rank)
//   cm1k_validate <case dir> run N...      free run from step 0 to each N
//   cm1k_validate <case dir> time N        N steps from step 0, timing only
//   cm1k_validate <case dir> init          cm1k's own initial state vs step 0:
//                                          grid, base state, forcing, fields
//   cm1k_validate <case dir> halos N...    halo points after an exchange vs the
//                                          halos in the dump of the same
//                                          decomposition
// options (after the numbers): --tol X     largest allowed difference relative
//                                          to the field's maximum; 0: same bits
//                              --from N    run: start from the dump of step N
//                              --tile X Y  repeat the case's periodic domain
//                                          X by Y times (needs a one-rank dump)
//                              --write D   write the state at each N to D
//                              --init      run/time: start from cm1k's own
//                                          initial state instead of the dump
//
// <case dir> holds namelist.input and dump/ (cm1dump format). `stages` needs
// the dumps step_N.s1, .s2, .mp (after solve1, solve2 and the microphysics),
// which the oracle writes with CM1_DUMP_STAGES. It checks each part from the
// Fortran's own input:
//   solve1   step_N.s1 (time n fields)  -> tendencies   vs step_N.s1
//            (with sub-grid turbulence: from the state dump step_N-1, if there
//            is one, so this also checks a restart)
//   solve2   step_N.s1                  -> RK3 stages    vs step_N.s2
//   pdefq    step_N.s2                  -> positive qv   vs step_N.mp (ptype = 0)
//   morrison step_N.s2                  -> microphysics  vs step_N.mp (ptype = 5)
//   satadj   step_N.s2                  -> microphysics  vs step_N.mp (ptype = 6)
//   solve3   step_N.mp                  -> end of step   vs step_N
//   sfcturb  step_N.s3                  -> surface layer, eddy viscosity and
//            stresses vs step_N.sgs (written with CM1_DUMP_ROUTINES=turb)
//   movesfc  <case>/movesfc/step_N/in  -> moved surface fields vs .../out, if
//            there (imove = 1, sfcmodel = 3)
// Differences are over owned points. Exit status 1 if any exceeds the tolerance.

#include "driver/cm1k_model.hpp"
#include "driver/cm1k_nudging.hpp"
#include "driver/cm1k_time_varying.hpp"
#include "init/cm1k_init.hpp"
#include "io/cm1k_output.hpp"
#include "microphysics/cm1k_morrison_process.hpp"
#include "microphysics/cm1k_satadj.hpp"
#include "radiation/cm1k_radiation.hpp"
#include "radiation/cm1k_simplerad.hpp"
#include "surface/cm1k_surface.hpp"
#include "turbulence/cm1k_sgs.hpp"

#include "routine_dump.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <initializer_list>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace cm1k;

namespace {

int g_rank = 0;
int g_bad = 0;
int g_compared = 0;            // comparisons made: none is a failure
std::vector<std::string> g_skipped;   // fields that the dumps do not hold
double g_tol = 0;

struct Cmp {
  double maxdiff = 0, refmax = 0;
  double ndiff = 0;
};

struct Box { int i1, i2, j1, j2, k1, k2; };

void compare_box(Model& m, const std::string& field, const FArray3& a, Stagger stag, const Box& x, const DumpReader& r,
                 const std::string& ref_name, const char* label) {
  FArray3 ref("ref", {a.lb(0), a.lb(1), a.lb(2)}, {a.ub(0), a.ub(1), a.ub(2)});
  m.read_field(r, ref_name, ref, stag);
  Cmp c;
  Kokkos::parallel_reduce("compare", box3(x.i1, x.i2, x.j1, x.j2, x.k1, x.k2),
    KOKKOS_LAMBDA(int i, int j, int k, double& d, double& rm, double& n) {
      const double p = a(i, j, k), q = ref(i, j, k);
      double ad = Kokkos::fabs(p - q);
      if (ad != ad) ad = 1.0e300;
      if (ad > d) d = ad;
      if (Kokkos::fabs(q) > rm) rm = Kokkos::fabs(q);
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
  ++g_compared;
  g_bad += bad;
  if (g_rank == 0)
    std::printf("  %-10s %-12s max|ref| %10.3e  max|diff| %10.3e  rel %9.2e  points %9.0f%s\n", label, field.c_str(),
                c.refmax, c.maxdiff, rel, c.ndiff, c.maxdiff == 0 ? "  identical" : bad ? "  <-- FAIL" : "");
}

void compare(Model& m, const std::string& field, const DumpReader& r, const std::string& ref_name, const char* label) {
  if (!r.has(ref_name)) { g_skipped.push_back(std::string(label) + ":" + ref_name); return; }
  const auto& e = m.fields().f3.at(field);
  const auto& b = m.grid().b;
  const int i2 = b.ni + (e.stag == Stagger::U), j2 = b.nj + (e.stag == Stagger::V);
  const bool rf = (field == "rf");
  const bool wten = (field == "wten1" || field == "tketen");
  const int k1 = wten ? 2 : 1, k2 = (e.stag == Stagger::W && !wten) || rf ? b.nk + 1 : b.nk;
  compare_box(m, field, e.a, e.stag, {1, i2, 1, j2, k1, k2}, r, ref_name, label);
}

void compare2(Model& m, const std::string& field, const DumpReader& r, const char* label) {
  const auto& b = m.grid().b;
  if (r.has(field) && m.fields().f2.count(field))
    compare_box(m, field, as_level(m.fields().f2.at(field)), Stagger::C, {1, b.ni, 1, b.nj, 1, 1}, r, field, label);
}

void compare_arrays(Model& m, const std::string& name, const FArray3& a, const FArray3& b, int k1, int k2, const char* label);

// Surface rain totals: the dump holds both of a moving grid as two levels of "rain".
void rain_totals(Model& m, const DumpReader& r, const char* label) {     // no label: read them
  if (!r.has("rain")) return;
  const auto& b = m.grid().b;
  FArray3 ref("ref", {b.ib, b.jb, 1}, {b.ie, b.je, 2});
  m.read_field(r, "rain", ref, Stagger::C);
  const char* names[] = {"rain", "rain2"};
  for (int n = 1; n <= 2; ++n) {
    if (!m.fields().f2.count(names[n - 1])) continue;
    const auto a = m.fields().f2.at(names[n - 1]);
    if (!label) {
      Kokkos::parallel_for("rain", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) { a(i, j) = ref(i, j, n); });
      continue;
    }
    FArray3 x("x", {b.ib, b.jb, 1}, {b.ie, b.je, 1}), y("y", {b.ib, b.jb, 1}, {b.ie, b.je, 1});
    Kokkos::parallel_for("rain", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) { x(i, j, 1) = a(i, j); y(i, j, 1) = ref(i, j, n); });
    compare_arrays(m, names[n - 1], x, y, 1, 1, label);
  }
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
  subsidence_at(m, r.mtime());                  // s1 has the time at which the step starts
}
std::vector<std::string> new_fields(const Model& m, bool diabatic) {
  std::vector<std::string> v{"u3d", "v3d", "w3d", "pp3d", "th3d", "rho", "prs", "ppx"};
  for (const auto& q : m.config().qname) v.push_back("q3d_" + q);
  if (m.config().use_tke()) v.push_back("tke3d");
  if (diabatic && m.config().ptype >= 1) for (const char* n : {"qpten", "qtten", "qvten", "qcten"}) v.push_back(n);
  return v;
}

struct Physics {
  MorrisonProcess morrison;
  Surface surface;
  Sgs sgs{true};
  Radiation radiation;
  SimpleRadiation simple_radiation;
  TimeVaryingForcing time_varying;
  bool have_turb = false, have_rad = false;
};

// A 3-d or 2-d array of a per-routine dump (owned points of a one-rank run)
FArray3 routine_array(const testing::RoutineDump& r, const std::string& name) {
  const auto h = r.read<3>(name);
  FArray3 a(name, {h.lb(0), h.lb(1), h.lb(2)}, {h.ub(0), h.ub(1), h.ub(2)});
  a.deep_copy_from(h);
  return a;
}

// Owned points of a (levels k1..k2) against b
void compare_arrays(Model& m, const std::string& name, const FArray3& a, const FArray3& b, int k1, int k2, const char* label) {
  Cmp c;
  Kokkos::parallel_reduce("compare", box3(1, m.grid().b.ni, 1, m.grid().b.nj, k1, k2),
    KOKKOS_LAMBDA(int i, int j, int k, double& d, double& rm, double& n) {
      double ad = Kokkos::fabs(double(a(i, j, k)) - double(b(i, j, k)));
      if (ad != ad) ad = 1.0e300;
      if (ad > d) d = ad;
      if (Kokkos::fabs(double(b(i, j, k))) > rm) rm = Kokkos::fabs(double(b(i, j, k)));
      if (ad != 0.0) n += 1.0;
    }, Kokkos::Max<double>(c.maxdiff), Kokkos::Max<double>(c.refmax), Kokkos::Sum<double>(c.ndiff));
  c.maxdiff = allreduce_max(m.decomp(), c.maxdiff);
  c.refmax = allreduce_max(m.decomp(), c.refmax);
#ifdef CM1K_HAVE_MPI
  MPI_Allreduce(MPI_IN_PLACE, &c.ndiff, 1, MPI_DOUBLE, MPI_SUM, m.decomp().comm);
#endif
  const double rel = c.refmax > 0 ? c.maxdiff / c.refmax : c.maxdiff;
  const bool bad = !(rel <= g_tol);
  ++g_compared;
  g_bad += bad;
  if (g_rank == 0)
    std::printf("  %-10s %-12s max|ref| %10.3e  max|diff| %10.3e  rel %9.2e  points %9.0f%s\n", label, name.c_str(), c.refmax, c.maxdiff, rel,
              c.ndiff, c.maxdiff == 0 ? "  identical" : bad ? "  <-- FAIL" : "");
}
void compare_number(const char* name, double a, double ref) {
  const double rel = std::fabs(a - ref)/std::max(std::fabs(ref), 1.0e-30);
  const bool bad = !(rel <= g_tol);
  ++g_compared;
  g_bad += bad;
  std::printf("  %-10s %-12s %.17g  ref %.17g  rel %9.2e%s\n", "sun", name, a, ref, rel, a == ref ? "  identical" : bad ? "  <-- FAIL" : "");
}

std::string rrtmg_dir(const std::string& root, int step, const char* part) {
  char s[40];
  std::snprintf(s, sizeof s, "/../rrtmg/step_%06d/%s", step, part);
  return root + s;
}

void setup_radiation(Model& m, Physics& ph) {
  if (m.decomp().numprocs > 1) throw std::runtime_error("cm1k_validate: the radiation dumps need one rank");
  if (!ph.have_rad) {
    ph.morrison.initialize(m);                  // registers the radii
    ph.radiation.setup(m);
    ph.have_rad = true;
  }
}

// The heating in use during step N: that of the last dumped call
void read_heating(Model& m, Physics& ph, const std::string& root, int step) {
  setup_radiation(m, ph);
  for (int n = step - 1; n >= 0; --n) {
    const std::string dir = rrtmg_dir(root, n, "out");
    FILE* t = std::fopen((dir + "/index.txt").c_str(), "r");
    if (!t) continue;
    std::fclose(t);
    const testing::RoutineDump out(dir);
    for (const auto& a : {ph.radiation.longwave().lwten, ph.radiation.shortwave().swten}) {
      const auto ref = routine_array(out, a.label());
      Kokkos::parallel_for("heating", box3(1, m.grid().b.ni, 1, m.grid().b.nj, 1, m.grid().b.nk),
                           KOKKOS_LAMBDA(int i, int j, int k) { a(i, j, k) = ref(i, j, k); });
    }
    if (g_rank == 0) std::printf("  heating of the radiation call in step %d\n", n);
    return;
  }
  throw std::runtime_error("cm1k_validate: no radiation dump before step " + std::to_string(step));
}

// radiation_driver: geometry of the sun, inputs of RRTMG, and the heating and fluxes
void check_radiation(Model& m, Physics& ph, const std::string& root, int step) {
  std::printf("step %d\n", step);
  m.load_dump(root, step);
  const bool first = !ph.have_rad;
  if (first || step > 0) ph.surface.initialize(m);
  setup_radiation(m, ph);
  const testing::RoutineDump in(rrtmg_dir(root, step, "in"));
  const int ni = m.grid().b.ni, nj = m.grid().b.nj, nk = m.grid().b.nk;
  auto& f3 = m.fields().f3;
  for (const char* n : {"effc", "effi", "effs"}) {
    const auto a = f3.at(n).a, ref = routine_array(in, n);
    if (step == 0) compare_arrays(m, n, a, ref, 1, nk, "rad_in");
    Kokkos::parallel_for("radii", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) { a(i, j, k) = ref(i, j, k); });
  }
  if (m.fields().f2.count("tsk_rad")) {         // the SST before this step's surface call: not in the state dump
    const auto t = as_level(m.fields().f2.at("tsk_rad")), ref = routine_array(in, "tsk");
    Kokkos::parallel_for("tsk_rad", box3(1, ni, 1, nj, 1, 1), KOKKOS_LAMBDA(int i, int j, int k) { t(i, j, k) = ref(i, j, k); });
  }
  const Sun sun = sun_at(m.config().radiation, m.config().testcase, m.mtime(), std::max(m.config().radiation.dtrad, m.dt()));
  compare_number("julian", sun.julian, in.getr("julian"));
  compare_number("declin", sun.declin, in.getr("declin"));
  compare_number("solcon", sun.solcon, in.getr("solcon"));
  compare_number("coszen", sun.coszen, in.read<3>("coszen")(1, 1, 1));

  rrtmg::Columns x;
  x.n = ni*nj; x.nk = nk; x.ni = ni;
  rrtmg::ColumnPool count(x.n, nullptr);
  x.layout(count);
  Kokkos::View<char*, Device> work("columns", count.bytes());
  rrtmg::ColumnPool pool(x.n, work.data());
  x.layout(pool);
  ph.radiation.load(m, x);
  auto input = [&](const char* n, const rrtmg::C1& c, int k2) {
    FArray3 a(n, {1, 1, 1}, {ni, nj, k2});
    Kokkos::parallel_for("unpack", box3(1, ni, 1, nj, 1, k2), KOKKOS_LAMBDA(int i, int j, int k) { a(i, j, k) = c(i - 1 + ni*(j - 1), k); });
    compare_arrays(m, n, a, routine_array(in, n), 1, k2, "rad_in");
  };
  input("p8w", x.p8w, nk + 1); input("t8w", x.t8w, nk + 1);
  const std::pair<const char*, rrtmg::C1> layers[] = {{"p3d", x.p3d}, {"t3d", x.t3d}, {"cldfra", x.cldfra}, {"qv", x.qv}, {"qc", x.qc},
                                                      {"qi", x.qi}, {"qs", x.qs}};
  for (const auto& [n, c] : layers) input(n, c, nk);
  const std::pair<const char*, rrtmg::C0> surface[] = {{"tsk", x.tsk}, {"emiss", x.emiss}, {"albd", x.albd}, {"xland", x.xland}};
  for (const auto& [n, c] : surface) input(n, rrtmg::C1{c.p - c.nc, c.nc, 0}, 1);

  ph.radiation.call(m);
  const testing::RoutineDump out(rrtmg_dir(root, step, "out")), lw(rrtmg_dir(root, step, "lw")), sw(rrtmg_dir(root, step, "sw"));
  for (const auto& a : {ph.radiation.longwave().lwten, ph.radiation.shortwave().swten})
    compare_arrays(m, a.label(), a, routine_array(out, a.label()), 1, nk, "radiation");
  for (const auto& [n, a] : m.fields().f2)
    for (const auto* r : {&lw, &sw})
      if (r->has(n) && n != "tsk") { compare_arrays(m, n, as_level(a), routine_array(*r, n), 1, 1, "radiation"); break; }
}

// Surface layer and sub-grid scheme: end of step N, from the Fortran's input.
void check_turb(Model& m, Physics& ph, const std::string& root, int step) {
  const std::string in = m.dump_dir(root, step, "s3"), out = m.dump_dir(root, step, "sgs");
  FILE* t = std::fopen((in + "/index.txt").c_str(), "r");
  if (!t) return;
  std::fclose(t);
  const DumpReader s3(in), sgs(out);
  const bool sfc = m.config().bbc == 3;
  auto& f = m.fields().f3;
  if (!ph.have_turb) {                          // allocates and registers
    m.load_dump(root, 0);
    if (sfc) ph.surface.initialize(m);
    ph.sgs.initialize(m);
    ph.have_turb = true;
  }
  const char* names[][2] = {{"ua", "u3d"}, {"va", "v3d"}, {"wa", "w3d"}, {"ppi", "pp3d"}, {"tha", "th3d"},
                            {"rho", "rho"}, {"prs", "prs"}};
  for (const auto& n : names) m.read_field(s3, n[1], f.at(n[0]).a, f.at(n[0]).stag);
  if (m.config().use_tke()) m.read_field(s3, "tkea", f.at("tkea").a, Stagger::W);
  for (const auto& q : m.config().qname) m.read_field(s3, "q3d_" + q, f.at("qa_" + q).a, Stagger::C);
  m.start(step, s3.mtime(), m.dyn().mass1());
  if (sfc) {
    for (const auto& e : m.fields().f2)
      if (s3.has(e.first)) m.read_field(s3, e.first, as_level(e.second), Stagger::C);
    ph.surface.diagnose(m);
    for (const auto& e : m.fields().f2) compare2(m, e.first, sgs, "sfcturb");
  }
  ph.sgs.diagnose(m);
  const auto& b = m.grid().b;
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  auto cmp = [&](const char* n, Box x, const char* ref) {
    if (sgs.has(ref)) compare_box(m, n, f.at(n).a, Stagger::W, x, sgs, ref, "sfcturb");
  };
  for (const char* n : {"nm", "lenscl", "dissten", "epst"}) cmp(n, {1, ni, 1, nj, 2, nk}, n);
  for (const char* n : {"kmh", "kmv"}) cmp(n, {0, ni + 1, 0, nj + 1, 1, nk + 1}, n);   // with halo corners
  for (const char* n : {"khh", "khv"}) cmp(n, {1, ni, 1, nj, 1, nk + 1}, n);
  for (const char* n : {"t11", "t22", "t33"}) cmp(n, {1, ni, 1, nj, 1, nk}, n);
  cmp("t12", {1, ni + 1, 1, nj + 1, 1, nk}, "t12");
  cmp("t13", {1, ni + 1, 1, nj, 1, nk + 1}, "t13");
  cmp("t23", {1, ni, 1, nj + 1, 1, nk + 1}, "t23");
  if (m.config().use_tke()) for (const char* n : {"tkea", "tke3d"}) cmp(n, {1, ni, 1, nj, 1, nk + 1}, n);
}

// The surface fields that the scheme carries over, moved with the grid. The
// dumps hold owned points of the whole domain only.
void check_move(Model& m, Physics& ph, const std::string& root, int step) {
  char name[32];
  std::snprintf(name, sizeof name, "/step_%06d", step);
  const std::string dir = root + "/../movesfc" + name;
  FILE* t = std::fopen((dir + "/in/index.txt").c_str(), "r");
  if (!t) return;
  std::fclose(t);
  if (!ph.have_turb) throw std::runtime_error("cm1k_validate: the movesfc check needs the .s3 dump or the state before step " + std::to_string(step));
  const DumpReader in(dir + "/in"), out(dir + "/out");
  const auto& b = m.grid().b;
  const int i0 = m.decomp().myi1 - 1, j0 = m.decomp().myj1 - 1;
  const char* names[] = {"znt", "ust", "tsk"};
  for (const char* n : names) {
    const auto h = in.read_host<3>(n);
    const auto a = m.fields().f2.at(n);
    auto x = a.to_host();
    for (int j = 1; j <= b.nj; ++j) for (int i = 1; i <= b.ni; ++i) x(i, j) = Real(h((i0 + i - 1) % h.ub(0) + 1, (j0 + j - 1) % h.ub(1) + 1, 1));
    a.deep_copy_from(x);
  }
  ph.surface.translate(m);
  for (const char* n : names) {
    const auto h = out.read_host<3>(n);
    const auto x = m.fields().f2.at(n).to_host();
    double v[2] = {0, 0}, nd = 0;       // largest difference, largest value; points that differ
    for (int j = 1; j <= b.nj; ++j) for (int i = 1; i <= b.ni; ++i) {
      const double p = x(i, j), q = h((i0 + i - 1) % h.ub(0) + 1, (j0 + j - 1) % h.ub(1) + 1, 1), d = std::fabs(p - q);
      v[0] = std::max(v[0], d == d ? d : 1.0e300);
      v[1] = std::max(v[1], std::fabs(q));
      nd += p != q;
    }
#ifdef CM1K_HAVE_MPI
    if (m.decomp().numprocs > 1) {
      MPI_Allreduce(MPI_IN_PLACE, v, 2, MPI_DOUBLE, MPI_MAX, m.decomp().comm);
      MPI_Allreduce(MPI_IN_PLACE, &nd, 1, MPI_DOUBLE, MPI_SUM, m.decomp().comm);
    }
#endif
    const double rel = v[1] > 0 ? v[0]/v[1] : v[0];
    const bool bad = !(rel <= g_tol);
    ++g_compared;
    g_bad += bad;
    if (g_rank == 0)
      std::printf("  %-10s %-12s max|ref| %10.3e  max|diff| %10.3e  rel %9.2e  points %9.0f%s\n", "movesfc", n, v[1], v[0], rel, nd,
                  v[0] == 0 ? "  identical" : bad ? "  <-- FAIL" : "");
  }
}

void check_stages(Model& m, Physics& ph, const std::string& root, int step) {
  const DumpReader s1(m.dump_dir(root, step, "s1")), s2(m.dump_dir(root, step, "s2")), mp(m.dump_dir(root, step, "mp")),
      end(m.dump_dir(root, step));
  auto& f = m.fields().f3;
  const auto& cfg = m.config();
  if (g_rank == 0) std::printf("step %d\n", step);
  std::vector<std::string> ten{"uten1", "vten1", "wten1", "thten1", "ppten"};
  for (const auto& q : cfg.qname) ten.push_back("qten_" + q);

  bool solve1 = true;
  if (!cfg.use_sgs()) {
    set_state(m, s1);
  } else {
    FILE* t = std::fopen((m.dump_dir(root, step - 1) + "/index.txt").c_str(), "r");
    solve1 = t != nullptr;
    if (t) {
      std::fclose(t);
      m.load_dump(root, step - 1);
      if (cfg.bbc == 3) ph.surface.initialize(m);
      ph.sgs.initialize(m);
      ph.have_turb = true;
    }
  }
  const bool from_files = cfg.lsforce_tv || cfg.lsnudge_tv;
  if (solve1) {
    if (from_files) { ph.time_varying.initialize(m); ph.time_varying.prepare(m); }
    m.dyn().begin_tendencies();
    if (cfg.use_tke()) {
      m.ten().tketen.fill(0.0_r);
    }
    if (cfg.idiss == 1) DissipativeHeating().add_tendencies(m);
    if (cfg.radopt == 2) {
      read_heating(m, ph, root, step);
      ph.radiation.add_tendencies(m);
    }
    if (cfg.use_sgs()) ph.sgs.add_tendencies(m);
    if (cfg.testcase == 4 || cfg.testcase == 5) { ph.simple_radiation.initialize(m); ph.simple_radiation.add_tendencies(m); }
    LargeScaleForcing lsf;
    if (cfg.testcase >= 1 || cfg.lsforce_tv) lsf.add_tendencies(m);
    if (cfg.nudging.on) {
      Nudging nudge;
      nudge.initialize(m);
      nudge.add_tendencies(m);
    }
    if (from_files) ph.time_varying.add_tendencies(m);
    m.dyn().end_tendencies(m.dt());
    for (const auto& n : ten) compare(m, n, s1, n, "solve1");
    if (cfg.use_tke()) compare(m, "tketen", s1, "tketen", "solve1");
  }

  set_state(m, s1);
  if (from_files) ph.time_varying.update_forcing(m, s1.mtime());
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
    ph.morrison.initialize(m);   // acts once
    const std::string before = m.dump_dir(root, step - 1);      // the totals then, if dumped
    FILE* t = std::fopen((before + "/index.txt").c_str(), "r");
    if (t) { std::fclose(t); rain_totals(m, DumpReader(before), nullptr); }
    ph.morrison.adjust(m);
    if (t) rain_totals(m, end, "morrison");
    for (const char* n : {"th3d", "pp3d", "rho", "prs"}) compare(m, n, mp, n, "morrison");
    for (const auto& q : cfg.qname) compare(m, "q3d_" + q, mp, "q3d_" + q, "morrison");
  }
  if (cfg.ptype == 6) {
    for (const auto& n : new_fields(m, true)) m.read_field(s2, n, f.at(n).a, f.at(n).stag);
    SaturationAdjustment().adjust(m);
    for (const char* n : {"th3d", "pp3d", "prs", "q3d_qv", "q3d_ql"}) compare(m, n, mp, n, "satadj");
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
  if (cfg.use_sgs()) check_turb(m, ph, root, step);
  if (cfg.bbc == 3 && cfg.imove == 1 && cfg.surface.sfcmodel == 3) check_move(m, ph, root, step);
}

// Columns (grid metrics, base state, damping, forcing) over all their levels.
void compare_columns(Model& m, const DumpReader& r) {
  for (const auto& [name, a] : m.fields().f1) {
    if (!r.has(name)) continue;
    std::vector<double> ref(size_t(a.extent(0)));
    if (r.entry(name).lb.size() == 3) {
      const auto h = r.read_host<3>(name);
      for (int k = a.lb(0); k <= a.ub(0); ++k) ref[k - a.lb(0)] = h(1, 1, k);
    } else {
      const auto h = r.read_host<1>(name);
      for (int k = a.lb(0); k <= a.ub(0); ++k) ref[k - a.lb(0)] = h(k);
    }
    const auto h = a.to_host();
    Cmp c;
    int where = 0;
    for (int k = a.lb(0); k <= a.ub(0); ++k) {
      const double y = ref[k - a.lb(0)];
      double ad = std::fabs(double(h(k)) - y);
      if (ad != ad) ad = 1.0e300;
      if (ad > c.maxdiff) { c.maxdiff = ad; where = k; }
      c.refmax = std::max(c.refmax, std::fabs(y));
      c.ndiff += ad != 0.0;
    }
    const double rel = c.refmax > 0 ? c.maxdiff / c.refmax : c.maxdiff;
    const bool bad = !(rel <= g_tol);
    ++g_compared;
    g_bad += bad;
    if (g_rank == 0) {
      std::printf("  %-10s %-12s max|ref| %10.3e  max|diff| %10.3e  rel %9.2e  levels %9.0f", "column", name.c_str(), c.refmax, c.maxdiff, rel, c.ndiff);
      if (c.maxdiff == 0) std::printf("  identical\n");
      else std::printf("  at k = %d%s\n", where, bad ? "  <-- FAIL" : "");
    }
  }
}

// Wipes the halos of a dumped state, exchanges them, and compares them with
// the dump's own halos. The dump must come from this decomposition.
void check_halos(Model& m, const std::string& root, int step) {
  const DumpReader r(m.dump_dir(root, step));
  struct F { const char* name; int width; bool corners; };
  // The Fortran exchanges three layers of the "a" arrays at the start; after a
  // step only their first layer is current (the others are left from before).
  const int w3 = step == 0 ? 3 : 1;
  std::vector<F> list{{"ua", w3, false}, {"va", w3, false}, {"wa", w3, false}, {"ppi", 1, false}, {"tha", w3, false}, {"rho", 1, true}};
  std::vector<std::string> q;
  for (const auto& n : m.config().qname) q.push_back("qa_" + n);
  for (const auto& n : q) list.push_back({n.c_str(), w3, false});
  if (m.config().use_tke()) list.push_back({"tkea", w3, false});
  const auto& b = m.grid().b;
  auto& f3 = m.fields().f3;
  for (const auto& f : list) {
    const auto& e = f3.at(f.name);
    m.read_field(r, f.name, e.a, e.stag);
    const auto a = e.a;
    const int i2 = b.ni + (e.stag == Stagger::U), j2 = b.nj + (e.stag == Stagger::V);
    Kokkos::parallel_for("wipe", box3(a.lb(0), a.ub(0), a.lb(1), a.ub(1), a.lb(2), a.ub(2)), KOKKOS_LAMBDA(int i, int j, int k) {
      if (i < 1 || i > i2 || j < 1 || j > j2) a(i, j, k) = 1.0e30_r;
    });
  }
  m.dyn().initialize(false);
  if (g_rank == 0) std::printf("step %d\n", step);
  for (const auto& f : list) {
    const auto& e = f3.at(f.name);
    const auto a = e.a;
    FArray3 ref("ref", {a.lb(0), a.lb(1), a.lb(2)}, {a.ub(0), a.ub(1), a.ub(2)});
    m.read_field(r, f.name, ref, e.stag);
    const int i2 = b.ni + (e.stag == Stagger::U), j2 = b.nj + (e.stag == Stagger::V), w = f.width;
    const int wc = f.corners ? 1 : 0, k1 = e.stag == Stagger::W ? 2 : 1;
    double nd = 0, n = 0;
    Kokkos::parallel_reduce("halo", box3(1 - w, i2 + w, 1 - w, j2 + w, k1, b.nk), KOKKOS_LAMBDA(int i, int j, int k, double& d, double& c) {
      const bool oi = i < 1 || i > i2, oj = j < 1 || j > j2;
      if (!(oi || oj)) return;
      if (oi && oj && !(i >= 1 - wc && i <= i2 + wc && j >= 1 - wc && j <= j2 + wc)) return;
      c += 1.0;
      if (!(a(i, j, k) == ref(i, j, k))) d += 1.0;
    }, Kokkos::Sum<double>(nd), Kokkos::Sum<double>(n));
#ifdef CM1K_HAVE_MPI
    MPI_Allreduce(MPI_IN_PLACE, &nd, 1, MPI_DOUBLE, MPI_SUM, m.decomp().comm);
    MPI_Allreduce(MPI_IN_PLACE, &n, 1, MPI_DOUBLE, MPI_SUM, m.decomp().comm);
#endif
    ++g_compared;
    g_bad += nd > 0;
    if (g_rank == 0)
      std::printf("  %-10s %-12s width %d%s  halo points %9.0f  different %9.0f%s\n", "halo", f.name, w, f.corners ? "+corners" : "", n, nd,
                  nd == 0 ? "  identical" : "  <-- FAIL");
  }
}

// The whole text must be a number
template <class F> auto number(const char* text, F parse) {
  std::size_t used = 0;
  const std::string s = text;
  try {
    const auto v = parse(s, &used);
    if (used == s.size()) return v;
  } catch (const std::logic_error&) {}
  throw std::runtime_error("cm1k_validate: unknown argument '" + s + "'");
}
int integer(const char* s) { return number(s, [](const std::string& t, std::size_t* n) { return std::stoi(t, n); }); }

// The code version that the Fortran printed in <case dir>/cm1.log ("code version: <hash>-..."), or "" if none
std::string code_version(const std::string& dir) {
  std::ifstream log(dir + "/cm1.log");
  const std::string key = "code version:";
  for (std::string line; std::getline(log, line);)
    if (const auto at = line.find(key); at != std::string::npos) {
      const auto b = line.find_first_not_of(' ', at + key.size());
      return b == std::string::npos ? "" : line.substr(b, line.find_first_of(" \r", b) - b);
    }
  return "";
}
// cm1-ucla commits with zero stress at free-slip boundaries and the calm-air roughness limit (since 1915afa,
// 22 Dec 2026). A reference built from another commit, or without a log, is taken to be older. Add later pins here.
bool built_from(const std::string& version, std::initializer_list<const char*> commits) {
  for (const char* c : commits)
    if (version.rfind(c, 0) == 0) return true;
  return false;
}
bool has_1915afa(const std::string& version) { return built_from(version, {"1915afa", "f18f4d5", "495464c", "c07c3ce", "a80574e", "a20bce2", "95bec57", "b72a59e", "88627d6"}); }
// ... and with the cloud of the sounding at the start of isnd = 16 (since f18f4d5, 22 Dec 2026)
bool has_f18f4d5(const std::string& version) { return built_from(version, {"f18f4d5", "495464c", "c07c3ce", "a80574e", "a20bce2", "95bec57", "b72a59e", "88627d6"}); }   // 495464c: CM1_ASR_CPs, with testcase 17

int run(int argc, char** argv) {
  if (argc < 3) { std::fprintf(stderr, "usage: cm1k_validate <case dir> stages|turb|rad|run|time|init|halos N... [--tol X] [--tile X Y] [--write D] [--out D] [--init] [--from N]\n"); return 2; }
  const std::string dir = argv[1], mode = argv[2];
  std::vector<int> steps;
  std::string write_dir, out_dir;
  int tx = 1, ty = 1, from = 0;
  bool own_init = mode == "init";
  // default: round-off accumulated over one step (stages)
  g_tol = sizeof(Real) == 4 ? 2.0e-4 : 2.0e-10;
  for (int n = 3; n < argc; ++n) {
    if (!std::strcmp(argv[n], "--tol") && n + 1 < argc) g_tol = number(argv[++n], [](const std::string& t, std::size_t* u) { return std::stod(t, u); });
    else if (!std::strcmp(argv[n], "--tile") && n + 2 < argc) { tx = integer(argv[++n]); ty = integer(argv[++n]); }
    else if (!std::strcmp(argv[n], "--from") && n + 1 < argc) from = integer(argv[++n]);
    else if (!std::strcmp(argv[n], "--write") && n + 1 < argc) write_dir = argv[++n];
    else if (!std::strcmp(argv[n], "--out") && n + 1 < argc) out_dir = argv[++n];
    else if (!std::strcmp(argv[n], "--init")) own_init = true;
    else steps.push_back(integer(argv[n]));
  }
  if (steps.empty() && mode != "init") throw std::runtime_error("cm1k_validate: no step numbers");
  Namelist nl = Namelist::from_file(dir + "/namelist.input");
  const std::string version = code_version(dir);
  // References from cm1-ucla before e640474 have no rad_full_sun and lose the light of five bands; since then it is on by default
  if (!nl.has("rad_full_sun") && !built_from(version, {"e640474", "1915afa", "f18f4d5", "495464c", "c07c3ce", "a80574e", "a20bce2", "95bec57", "b72a59e", "88627d6"})) nl.set("rad_full_sun", "0");
  // ... and before 1915afa copy the stress of the next level to a free-slip boundary, with no limit on the roughness
  const bool new_ucla = has_1915afa(version);
  if (!new_ucla) { nl.set("fix_free_slip", "0"); nl.set("fix_calm_znt", "0"); }
  // ... and before f18f4d5 start isnd = 16 without cloud water
  if (!has_f18f4d5(version)) nl.set("fix_cloud_start", "0");
  // ... and before c07c3ce do not fill negative condensate from the vapour
  nl.set("fix_clip_water", built_from(version, {"c07c3ce", "a80574e", "a20bce2", "95bec57", "b72a59e", "88627d6"}) ? "1" : "0");
  // ... and before a20bce2 (25 Dec 2026) let no air in at the top. A namelist that names the option keeps its value
  if (!nl.has("fix_top_subsidence") && !built_from(version, {"a20bce2", "95bec57", "b72a59e", "88627d6"})) nl.set("fix_top_subsidence", "0");
  // ... and before b72a59e (25 Dec 2026) the adaptive step does not limit the sum of the Courant numbers
  if (!nl.has("cfl_sum") && !built_from(version, {"b72a59e", "88627d6"})) nl.set("cfl_sum", "0.0");
  // ... and before 9b2dd8b, 6bb2236 and b3d799c (28 and 29 Dec 2026) the radiation has the mass of the moist air, and the first adaptive step sees `viscosity`
  if (!built_from(version, {"88627d6"})) for (const char* n : {"fix_rad_heating", "fix_rad_clouds", "fix_first_dt"}) if (!nl.has(n)) nl.set(n, "0");
  Config cfg = Config::from_namelist(nl);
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
  if (own_init) initialize_case(m, InitConfig::from_namelist(nl, cfg));
  else m.load_dump(root, from);
  const DumpReader r0(m.dump_dir(root, 0));
  if (g_rank == 0)
    std::printf("%s: %d x %d x %d on %d x %d ranks, Real %d bytes, %s, nsound %d\n", dir.c_str(), cfg.nx, cfg.ny, cfg.nz,
                d.nodex, d.nodey, int(sizeof(Real)), ExeSpace::name(), m.nsound());
  if (g_rank == 0)
    std::printf("  cm1 code version %s: %s\n", version.empty() ? "(no cm1.log)" : version.c_str(),
                new_ucla ? "free-slip stress 0, calm znt <= za (cm1-ucla 1915afa)" : "before cm1-ucla 1915afa");
  if (g_rank == 0 && cfg.testcase == 16)
    std::printf("  start %s\n", cfg.fix_cloud_start ? "with the cloud of the sounding (cm1-ucla f18f4d5)" : "without the cloud of the sounding (before cm1-ucla f18f4d5)");
  if (g_rank == 0)
    std::printf("  mass1 %.17g  ref %.17g  diff %.2e\n", m.dyn().mass1(), r0.mass1(), m.dyn().mass1() / r0.mass1() - 1.0);

  if (mode == "init") {
    if (cfg.lsforce_tv || cfg.lsnudge_tv) TimeVaryingForcing().initialize(m);
    compare_columns(m, r0);
    for (const char* v : {"ua", "va", "wa", "ppi", "tha", "rho", "prs"}) compare(m, v, r0, v, "init");
    for (const auto& q : cfg.qname) compare(m, "qa_" + q, r0, "qa_" + q, "init");
    if (cfg.use_tke()) compare(m, "tkea", r0, "tkea", "init");
    const std::uint64_t sum = m.checksum();
    if (g_rank == 0) std::printf("  state checksum %016llx\n", (unsigned long long)sum);
  } else if (mode == "halos") {
    for (int n : steps) check_halos(m, root, n);
  } else if (mode == "stages") {
    Physics ph;
    for (int n : steps) check_stages(m, ph, root, n);
  } else if (mode == "rad") {
    Physics ph;
    for (int n : steps) check_radiation(m, ph, root, n);
  } else if (mode == "turb") {
    Physics ph;
    for (int n : steps) {
      if (g_rank == 0) std::printf("step %d\n", n);
      check_turb(m, ph, root, n);
    }
  } else if (mode == "run" || mode == "time") {
    m.add_default_processes();
    m.require_complete();
    std::unique_ptr<Output> out;                     // CM1's output files, at the compared steps
    if (!out_dir.empty()) {
      out = std::make_unique<Output>(m, nl, out_dir);
      if (g_rank == 0) for (const auto& v : out->missing()) std::printf("  not in the output: %s\n", v.c_str());
    }
    if (from > 0) rain_totals(m, DumpReader(m.dump_dir(root, from)), nullptr);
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
      const std::uint64_t sum = m.checksum();
      if (g_rank == 0) std::printf("  state checksum %016llx\n", (unsigned long long)sum);
      if (mode == "run") {
        const DumpReader r(m.dump_dir(root, n));
        for (const char* v : {"ua", "va", "wa", "ppi", "tha", "rho", "prs"}) compare(m, v, r, v, "run");
        for (const auto& q : cfg.qname) compare(m, "qa_" + q, r, "qa_" + q, "run");
        // not the surface fields and eddy viscosities: the Fortran dumps its
        // state before the surface layer and sub-grid scheme update them
        if (cfg.use_tke()) compare(m, "tkea", r, "tkea", "run");
        rain_totals(m, r, "run");
      }
      if (!write_dir.empty()) m.write_dump(write_dir);
      if (out) { out->write_snapshot(); out->write_statistics(); out->write_profiles(); }
    }
  } else {
    std::fprintf(stderr, "unknown mode %s\n", mode.c_str());
    return 2;
  }
  if (g_rank == 0 && !g_skipped.empty()) {
    std::printf("not in the dumps, so not compared:");
    for (const auto& s : g_skipped) std::printf(" %s", s.c_str());
    std::printf("\n");
  }
  if (g_compared == 0 && mode != "time") { if (g_rank == 0) std::printf("FAIL: nothing was compared\n"); return 1; }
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
