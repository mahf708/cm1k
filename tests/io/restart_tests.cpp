// Restart files: the same bits after a restart, on the same and on other
// decompositions, with the memory of processes; damaged or foreign files are
// refused.

#include "cm1k_testing.hpp"

#include "driver/cm1k_model.hpp"
#include "init/cm1k_init.hpp"

#include <catch2/catch.hpp>

#include <cstdio>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

using namespace cm1k;

namespace {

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
// on w levels used with its halo, a field that is recomputed, and a counter.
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
    m.fields().add("mem_sum", sum);
    m.fields().add("mem_w", w3, Stagger::W);
    m.fields().add("mem_twice", twice);
  }
  void restart_fields(RestartFields& r) override {
    r.carry("mem_sum", kAll);
    r.carry("mem_w", kFaces);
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
    const auto w = w3, ten = m.ten().thten1;
    Kokkos::parallel_for("mem_twice", box2(0, b.ni + 1, 0, b.nj + 1), KOKKOS_LAMBDA(int i, int j) { t(i, j) = 2.0_r*s(i, j); });
    Kokkos::parallel_for("mem_ten", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
      ten(i, j, k) = ten(i, j, k)+1.0e-6_r*((t(i - 1, j - 1)+t(i + 1, j + 1))+(w(i - 1, j, k + 1)+w(i, j + 1, k)));
    });
  }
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
  const int option = GENERATE(0, 1, 2);          // dynamics; with turbulence and either surface scheme
  CAPTURE(option);
  Namelist nl = bomex(18, 16, 60);
  if (option == 1) add_turbulence(nl, "1", "1");
  if (option == 2) add_turbulence(nl, "3", "2");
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

  barrier();
  if (d.myid == 0) {                               // flip one bit in the middle of the data
    std::fstream f(path, std::ios::in | std::ios::out | std::ios::binary);
    f.seekg(0, std::ios::end);
    const auto at = std::streamoff(f.tellg())/2;
    char x = 0;
    f.seekg(at); f.read(&x, 1);
    x = char(x ^ 1);
    f.seekp(at); f.write(&x, 1);
    f.close();
    REQUIRE(f.good());
  }
  barrier();
  REQUIRE(fails(c, true));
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
  Model b(c, d);
  b.load_restart(path);
  REQUIRE_THROWS(b.add(std::make_unique<Memory>()));
  barrier();
  if (d.myid == 0) std::remove(path.c_str());
}
