// Restart files: the same bits after a restart, on the same and on other
// decompositions, with the memory of processes; damaged or foreign files are
// refused.

#include "cm1k_testing.hpp"

#include "driver/cm1k_model.hpp"
#include "init/cm1k_init.hpp"

#include <catch2/catch.hpp>

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

using namespace cm1k;

namespace {

testing::ThreadedMpi threaded_mpi;

Namelist bomex(int nx, int ny, int nz) {
  Namelist nl = testing::dry_case(nx, ny, nz);
  for (const auto& kv : std::vector<std::pair<const char*, const char*>>{{"testcase", "3"}, {"isnd", "19"}, {"iwnd", "9"}, {"iinit", "1"},
                             {"irandp", "1"}, {"iorigin", "2"}, {"ibalance", "0"}, {"stretch_z", "0"}, {"icor", "1"}, {"lspgrad", "2"}, {"fcor", "0.376e-4"}})
    nl.set(kv.first, kv.second);
  return nl;
}

// with the surface layer and sub-grid turbulence
void add_turbulence(Namelist& nl, const char* sfcmodel, const char* tconfig) {
  const char* kv[][2] = {
    {"cm1setup", "1"}, {"sgsmodel", "1"}, {"tconfig", tconfig}, {"ramp_sgs", "0"}, {"ramp_time", "1800.0"}, {"doimpl", "1"},
    {"bcturbs", "1"}, {"horizturb", "0"}, {"bbc", "3"}, {"sfcmodel", sfcmodel}, {"isfcflx", "1"}, {"cecd", "3"},
    {"set_flx", "0"}, {"set_znt", "0"}, {"set_ust", "0"}, {"cnstcd", "0.001"}, {"cnstce", "0.001"},
    {"cnst_shflx", "0.008"}, {"cnst_lhflx", "5.2e-5"}, {"cnst_znt", "2.0e-4"}, {"cnst_ust", "0.28"}, {"isftcflx", "0"},
    {"tsk0", "303.0"}, {"initsfc", "1"}, {"oceanmodel", "1"}, {"lu0", "16"}, {"pertflx", "0"}, {"xland0", "2.0"}};
  for (const auto& x : kv) nl.set(x[0], x[1]);
}

// Has every kind of memory, and feeds it back on the solution, so that a
// restart which loses any of it changes the checksums: a 2-d sum, a 3-d field
// on w levels used with its halo, a column, a field that is recomputed, and a
// counter.
class Memory : public Process {
public:
  explicit Memory(bool forget = false) : m_forget(forget) {}
  std::string name() const override { return "memory"; }
  void initialize(Model& m) override {
    if (sum.is_allocated()) return;
    const auto& b = m.grid().b;
    sum = FArray2("mem_sum", {b.ib, b.jb}, {b.ie, b.je});
    w3 = FArray3("mem_w", {b.ib, b.jb, b.kb}, {b.ie, b.je, b.ke + 1});
    twice = FArray2("mem_twice", {b.ib, b.jb}, {b.ie, b.je});
    column = FArray1("mem_column", {1}, {7});
    m.fields().add("mem_column", column);
    m.fields().add("mem_sum", sum);
    m.fields().add("mem_w", w3, Stagger::W);
    m.fields().add("mem_twice", twice);
  }
  void restart_fields(RestartFields& r) override {
    r.carry("mem_sum", kAll);
    r.carry("mem_w", kFaces);
    r.carry("mem_column");
    if (!m_forget) r.derived("mem_twice");
    r.scalar("calls", &calls);
  }
  void add_tendencies(Model& m) override { smear(m); }
  void diagnose(Model& m) override {
    calls += 1.0;
    const auto& b = m.grid().b;
    const auto s = sum;
    const auto w = w3, wa = m.state().wa, ua = m.state().ua;
    const Real c = Real(calls);
    const auto col = column;
    Kokkos::parallel_for("mem_column", Kokkos::RangePolicy<ExeSpace>(1, 8), KOKKOS_LAMBDA(int k) { col(k) = 0.5_r*col(k)+c*Real(k); });
    Kokkos::parallel_for("mem", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) { s(i, j) = s(i, j)+c*ua(i, j, 1); });
    Kokkos::parallel_for("mem3", box3(1, b.ni, 1, b.nj, 1, b.nk + 1), KOKKOS_LAMBDA(int i, int j, int k) {
      w(i, j, k) = 0.5_r*w(i, j, k)+wa(i, j, k)+0.001_r*Real(k);
    });
    HaloExchange h("mem", m.decomp(), {HaloField{w, Stagger::W, 1, kFaces, 1, b.nk + 1}, HaloField{as_level(sum), Stagger::C, 1, kAll, 1, 1}});
    h.exchange();
  }
  void smear(Model& m) {       // public for nvcc
    const auto& b = m.grid().b;
    const auto s = sum, t = twice;
    const auto col = column;
    const auto w = w3, ten = m.ten().thten1;
    Kokkos::parallel_for("mem_twice", box2(0, b.ni + 1, 0, b.nj + 1), KOKKOS_LAMBDA(int i, int j) { t(i, j) = 2.0_r*s(i, j); });
    Kokkos::parallel_for("mem_ten", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
      ten(i, j, k) = ten(i, j, k)+1.0e-6_r*((t(i - 1, j - 1)+t(i + 1, j + 1))+(w(i - 1, j, k + 1)+w(i, j + 1, k))+col(3));
    });
  }
  FArray1 column;
  FArray2 sum, twice;
  FArray3 w3;
  double calls = 0;
private:
  bool m_forget;
};

void add_processes(Model& m) {
  m.add(std::make_unique<Memory>());
  m.add_default_processes();
}

std::string file_name(const std::string& what, const Decomp& d) {
  return "restart_tests_" + what + "_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs) + ".nc";
}

void barrier() { MPI_Barrier(MPI_COMM_WORLD); }

} // namespace

TEST_CASE("Restart continues with the same bits on any decomposition", "[restart]") {
  const int option = GENERATE(0, 1, 2, 3, 4);    // dynamics; with turbulence and either surface scheme; moving grid; Smagorinsky
  CAPTURE(option);
  Namelist nl = bomex(18, 16, 60);
  if (option == 1) add_turbulence(nl, "1", "1");
  if (option >= 2) add_turbulence(nl, "3", "2");
  if (option == 4) for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"sgsmodel", "2"}, {"smag_cs", "0.23"}, {"smag_wall", "1"}, {"idiss", "1"}}) nl.set(k, v);
  if (option == 3) for (const char* kv : {"imove", "umove", "vmove"}) nl.set(kv, std::string(kv) == "imove" ? "1" : "-9.9");
  const Config c = Config::from_namelist(nl);
  const InitConfig ic = InitConfig::from_namelist(nl, c);
  const Decomp d = testing::decomp(c.nx, c.ny), s = Decomp::serial(c.nx, c.ny);
  const std::string many = file_name("many", d), single = file_name("single", d);

  Model m(c, d), one(c, s);
  for (Model* x : {&m, &one}) {
    add_processes(*x);
    initialize_case(*x, ic);
    for (int n = 1; n <= 3; ++n) x->step();
  }
  REQUIRE(m.restart_checksums() == one.restart_checksums());
  REQUIRE(m.restart_checksums().count("mem_w") == 1);
  REQUIRE(m.restart_checksums().count("ust") == (option > 0));
  const auto middle = m.restart_checksums();
  REQUIRE(m.write_restart(many).bytes > 0);
  if (d.myid == 0) one.write_restart(single);      // the same state from one rank
  barrier();
  for (Model* x : {&m, &one}) for (int n = 4; n <= 8; ++n) x->step();
  const auto end = m.restart_checksums();
  REQUIRE(end == one.restart_checksums());
  for (const char* n : {"ua", "va", "wa", "tha", "qa_qv", "ppx", "mem_sum"}) REQUIRE(end.at(n) != middle.at(n));

  // many ranks or one, each from the file of many ranks and of one
  for (const auto& path : {many, single})
    for (const Decomp& to : {d, s}) {
      Model again(c, to);
      add_processes(again);
      again.load_restart(path);
      REQUIRE(again.nstep() == 3);
      REQUIRE(again.dyn().mass1() == m.dyn().mass1());
      for (int n = 4; n <= 8; ++n) again.step();
      REQUIRE(again.mtime() == m.mtime());
      REQUIRE(again.restart_checksums() == end);
    }
  barrier();
  if (d.myid == 0) { std::remove(many.c_str()); std::remove(single.c_str()); }
}

TEST_CASE("A restart in several files replaces an older one in one file", "[restart]") {
  const Namelist nl = bomex(18, 17, 60);
  const Config c = Config::from_namelist(nl);
  const Decomp rows = testing::rows_of(testing::decomp(c.nx, c.ny));
  if (rows.nodey < 2) return;                      // one rank writes one file
  const std::string path = file_name("replace", rows);
  Model m(c, rows);
  add_processes(m);
  initialize_case(m, InitConfig::from_namelist(nl, c));
  for (const int files : {1, 2, 1}) {
    m.step();
    RestartOptions o;
    o.files = files;
    m.write_restart(path, o);
    barrier();
    Model again(c, rows);
    add_processes(again);
    again.load_restart(path);
    REQUIRE(again.nstep() == m.nstep());
    REQUIRE(again.restart_checksums() == m.restart_checksums());
  }
  barrier();
  if (rows.myid == 0) for (const auto& f : {path, restart_part(path, 0), restart_part(path, 1)}) std::remove(f.c_str());
}

TEST_CASE("A restart in several files, and in the background", "[restart]") {
  const Namelist nl = bomex(18, 17, 60);
  const Config c = Config::from_namelist(nl);
  const Decomp d = testing::decomp(c.nx, c.ny), s = Decomp::serial(c.nx, c.ny);
  const Decomp rows = testing::rows_of(d);         // another split than d: as many rows of ranks as there are ranks
  const std::string path = file_name("split", d);
  Model m(c, rows), one(c, s);
  for (Model* x : {&m, &one}) {
    add_processes(*x);
    initialize_case(*x, InitConfig::from_namelist(nl, c));
    for (int n = 1; n <= 3; ++n) x->step();
  }
  RestartOptions o;
  o.files = rows.nodey + 1;
  REQUIRE_THROWS(m.write_restart(path, o));
  std::unique_ptr<IoQueue> queue;
  REQUIRE(IoQueue::possible());       // not skipped in silence: the tests ask for MPI_THREAD_MULTIPLE
  if (IoQueue::possible()) queue = std::make_unique<IoQueue>(MPI_COMM_WORLD);
  for (const bool background : {false, true})
    for (int files = 1; files <= rows.nodey; ++files) {
      if (background && !queue) continue;
      CAPTURE(background, files);
      int done = 0;
      o.files = files;
      o.queue = background ? queue.get() : nullptr;
      o.done = [&](const RestartStats&) { ++done; };
      Model w(c, rows);                            // goes on while the file is written
      add_processes(w);
      initialize_case(w, InitConfig::from_namelist(nl, c));
      for (int n = 1; n <= 3; ++n) w.step();
      const bool later = w.write_restart(path, o).background;
      REQUIRE((!later || background));
      for (int n = 4; n <= 6; ++n) w.step();
      if (queue) queue->wait();
      barrier();
      REQUIRE(done == 1);
      for (const Decomp& to : {rows, d, s}) {
        Model again(c, to);
        add_processes(again);
        again.load_restart(path);
        REQUIRE(again.restart_checksums() == m.restart_checksums());
        for (int n = 4; n <= 6; ++n) again.step();
        REQUIRE(again.restart_checksums() == w.restart_checksums());
      }
      if (files > 1) {                             // a part of another restart, then a missing part
        const std::string last = restart_part(path, files - 1);
        for (const char* what : {"another", "missing"}) {
          if (d.myid == 0 && std::string(what) == "another") {
            auto f = NcFile::open(MPI_COMM_SELF, last, true);
            f.redef(); f.att(NcFile::global, "restart_id", "0123456789abcdef"); f.enddef(); f.close();
          } else if (d.myid == 0) std::remove(last.c_str());
          barrier();
          Model bad(c, d);
          add_processes(bad);
          REQUIRE_THROWS(bad.load_restart(path));
        }
      }
      barrier();
      if (d.myid == 0) { std::remove(path.c_str()); for (int p = 0; p < files; ++p) std::remove(restart_part(path, p).c_str()); }
      barrier();
    }
  // an error in the background arrives in the model's thread
  if (queue) {
    queue->submit([] { throw std::runtime_error("disk full"); });
    REQUIRE_THROWS_WITH(queue->wait(), "disk full");
    REQUIRE_THROWS_WITH(queue->check(), "disk full");
  }
}

TEST_CASE("Restart files that do not fit are refused", "[restart]") {
  const Config c = Config::from_namelist(bomex(18, 16, 60));
  const InitConfig ic = InitConfig::from_namelist(bomex(18, 16, 60), c);
  const Decomp d = testing::decomp(c.nx, c.ny);
  const std::string path = file_name("bad", d);
  {
    Model m(c, d);
    add_processes(m);
    REQUIRE_THROWS(m.write_restart(path));         // nothing to write yet
    initialize_case(m, ic);
    m.step();
    m.write_restart(path);
  }
  auto fails = [&](const Config& cfg, bool memory) {
    Model m(cfg, testing::decomp(cfg.nx, cfg.ny));
    if (memory) m.add(std::make_unique<Memory>());
    m.add_default_processes();
    try { m.load_restart(path); } catch (const std::exception&) { return true; }
    return false;
  };
  REQUIRE_FALSE(fails(c, true));
  REQUIRE(fails(c, false));                        // a process of the old run is missing
  REQUIRE(fails(Config::from_namelist(bomex(16, 18, 60)), true));
  REQUIRE(fails(Config::from_namelist(bomex(18, 16, 48)), true));
  Namelist other = bomex(18, 16, 60);
  other.set("dx", "50.0");
  REQUIRE(fails(Config::from_namelist(other), true));

  // another option that keeps the fields is allowed, and reported
  {
    other = bomex(18, 16, 60);
    other.set("kdiv", "0.05");
    Model m(Config::from_namelist(other), d);
    add_processes(m);
    const auto changed = m.load_restart(path).changed;
    REQUIRE(changed.size() == 1);
    REQUIRE_THAT(changed[0], Catch::StartsWith("kdiv from "));
  }

  // one value of a field, of a column or of the header
  const MPI_Comm comm = d.numprocs > 1 ? d.comm : MPI_COMM_SELF;
  for (const std::string name : {"tha", "va", "mem_sum", "mem_column", "th0"}) {
    CAPTURE(name);
    Real old = 0;
    for (const bool damage : {true, false}) {
      auto f = NcFile::open(comm, path, true);
      const int v = f.var(name);
      auto at = f.shape(v);
      for (auto& n : at) n -= 2;
      const std::vector<std::int64_t> one(at.size(), 1);
      if (damage) f.get(v, at, one, &old);
      const Real x = damage ? std::nextafter(old, Real(1.0e30)) : old;
      f.put(v, at, one, &x);
      f.close();
      REQUIRE(fails(c, true) == damage);
    }
  }
  for (const std::string name : {"mass1", "mtime", "memory.calls"}) {
    CAPTURE(name);
    auto f = NcFile::open(comm, path, true);
    const double old = f.att_double(NcFile::global, name);
    f.redef(); f.att(NcFile::global, name, old + 1.0); f.enddef(); f.close();
    REQUIRE(fails(c, true));
    auto g = NcFile::open(comm, path, true);
    g.redef(); g.att(NcFile::global, name, old); g.enddef(); g.close();
    REQUIRE_FALSE(fails(c, true));
  }

  // a run cannot go on after a failed restart
  {
    Model m(c, d);
    m.add_default_processes();
    REQUIRE_THROWS(m.load_restart(path));
    REQUIRE_THROWS(m.step());
  }
  barrier();
  if (d.myid == 0) std::remove(path.c_str());
  barrier();
  REQUIRE(fails(c, true));                         // no such file
}

TEST_CASE("A process must declare all its fields, and be there before the restart", "[restart]") {
  const Config c = Config::from_namelist(bomex(16, 16, 60));
  const InitConfig ic = InitConfig::from_namelist(bomex(16, 16, 60), c);
  const Decomp d = testing::decomp(c.nx, c.ny);
  const std::string path = file_name("declare", d);
  Model m(c, d);
  m.add(std::make_unique<Memory>(true));
  initialize_case(m, ic);
  REQUIRE_THROWS_WITH(m.write_restart(path), Catch::Contains("mem_twice"));
  Model a(c, d);
  initialize_case(a, ic);
  a.write_restart(path);
  {                                                // registered too late
    Model l(c, d);
    initialize_case(l, ic);
    l.fields().add("late", FArray2("late", {1, 1}, {4, 4}));
    REQUIRE_THROWS_WITH(l.write_restart(path), Catch::Contains("late"));
  }
  {                                                // smaller than its staggering needs
    struct Small : Process {
      std::string name() const override { return "small"; }
      void initialize(Model& m) override {
        const auto& b = m.grid().b;
        m.fields().add("small", FArray3("small", {1, 1, 1}, {b.ni, b.nj, b.nk}), Stagger::W);
      }
      void restart_fields(RestartFields& r) override { r.carry("small"); }
    };
    Model l(c, d);
    l.add(std::make_unique<Small>());
    initialize_case(l, ic);
    REQUIRE_THROWS_WITH(l.write_restart(path), Catch::Contains("small"));
  }
  if (d.numprocs > 1) {                            // not the same on all ranks
    struct Uneven : Process {
      std::string name() const override { return "uneven"; }
      void restart_fields(RestartFields& r) override { r.scalar("x", &x); }
      double x = 0;
    };
    Model l(c, d);
    auto p = std::make_unique<Uneven>();
    p->x = d.myid == 1 ? 1.0 : 0.0;
    l.add(std::move(p));
    initialize_case(l, ic);
    REQUIRE_THROWS_WITH(l.write_restart(path), Catch::Contains("ranks"));
    struct Partial : Process {                     // only one rank fails; the others must not hang
      explicit Partial(bool b) : bad(b) {}
      std::string name() const override { return "partial"; }
      void restart_fields(RestartFields& r) override { if (bad) r.carry("nothing"); }
      bool bad;
    };
    Model o(c, d);
    o.add(std::make_unique<Partial>(d.myid == 1));
    initialize_case(o, ic);
    REQUIRE_THROWS(o.write_restart(path));
  }
  {                                                // a process with nothing but a number
    struct Number : Process {
      std::string name() const override { return "number"; }
      void restart_fields(RestartFields& r) override { r.scalar("x", &x); }
      double x = 7;
    };
    Model l(c, d);
    l.add(std::make_unique<Number>());
    initialize_case(l, ic);
    const std::string p2 = file_name("number", d);
    l.write_restart(p2);
    Model without(c, d);
    REQUIRE_THROWS_WITH(without.load_restart(p2), Catch::Contains("number.x"));
    Model with(c, d);
    auto n = std::make_unique<Number>();
    n->x = d.myid;                                 // whatever it was before the restart
    const double* x = &n->x;
    with.add(std::move(n));
    with.load_restart(p2);
    REQUIRE(*x == 7.0);
    barrier();
    if (d.myid == 0) std::remove(p2.c_str());
  }
  Model b(c, d);
  b.load_restart(path);
  REQUIRE_THROWS(b.add(std::make_unique<Memory>()));
  barrier();
  if (d.myid == 0) std::remove(path.c_str());
}
