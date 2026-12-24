#include <catch2/catch.hpp>

#include "cm1k_testing.hpp"
#include "init/cm1k_init.hpp"
#include "io/cm1k_ncfile.hpp"
#include "io/cm1k_output.hpp"

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <thread>

using namespace cm1k;

namespace {
#ifdef CM1K_HAVE_MPI
testing::ThreadedMpi threaded_mpi;
#endif
KOKKOS_INLINE_FUNCTION Real tag(int ig, int jg, int k) { return Real(ig + 100 * (jg + 100 * k)); }
// single and double precision tests may run side by side in one directory
// the runs on 1, 3 and 4 ranks may share a directory
std::string file(const std::string& name) {
  int np = 1;
#ifdef CM1K_HAVE_MPI
  MPI_Comm_size(MPI_COMM_WORLD, &np);
#endif
  return "io_tests_" + std::to_string(sizeof(Real)) + "_np" + std::to_string(np) + "_" + name + ".nc";
}
void remove_file(const Decomp& d, const std::string& p) {
#ifdef CM1K_HAVE_MPI
  MPI_Barrier(d.comm);
#endif
  if (d.myid == 0) std::remove(p.c_str());
}
} // namespace

#ifdef CM1K_HAVE_MPI
#ifdef CM1K_HAVE_MPI
TEST_CASE("A failing program leaves the running job time to end, and drops the others", "[io]") {
  REQUIRE(IoQueue::possible());
  // shared: a thread that is left behind may outlive this function
  auto started = std::make_shared<std::atomic<bool>>(false), ended = std::make_shared<std::atomic<bool>>(false), second = std::make_shared<std::atomic<bool>>(false);
  bool in_time = false;
  struct Object {                             // like Output: the job uses it, the queue outlives it
    IoQueue& queue; std::atomic<bool>& ended; bool& in_time;
    ~Object() { queue.abandon(); in_time = ended; }
  };
  try {
    IoQueue queue(MPI_COMM_WORLD);
    Object x{queue, *ended, in_time};
    queue.submit([=] { *started = true; std::this_thread::sleep_for(std::chrono::milliseconds(300)); *ended = true; });
    queue.submit([=] { *second = true; });
    while (!*started) std::this_thread::yield();
    throw std::runtime_error("the model stops");
  } catch (const std::runtime_error&) {}
  REQUIRE(in_time);
  REQUIRE(!*second);
}
#endif

TEST_CASE("netCDF files are refused without PnetCDF", "[io]") {
  if (NcFile::available()) return;
  REQUIRE_THROWS(NcFile::create(MPI_COMM_SELF, file("none"), NcFile::Format::Classic));
}

TEST_CASE("netCDF definitions, attributes and errors", "[io]") {
  if (!NcFile::available()) return;
  const Decomp d = testing::decomp(16, 12);
  const auto path = file("defs");
  for (auto fmt : {NcFile::Format::Classic, NcFile::Format::Large}) {
    NcFile f = NcFile::create(d.comm, path, fmt);
    const int t = f.def_dim("time", NcFile::unlimited), x = f.def_dim("xh", 16);
    const int v = f.def_var("a", NcType::Float, {t, x}), n = f.def_var("n", NcType::Int, {});
    const int s = f.def_var("time", NcType::Double, {t});
    f.att(v, "units", "m/s");
    f.att(v, "scale", 0.5f);
    f.att(NcFile::global, "nx", 16);
    REQUIRE_THROWS(f.def_dim("xh", 3));
    f.enddef();
    REQUIRE_THROWS(f.var("b"));
    const int seven = 7;
    f.put(n, {}, {}, &seven);
    for (int r = 0; r < 3; ++r) {
      const double time = 1.5 * r;
      f.put(s, {r}, {d.myid == 0}, &time);      // one rank writes, the others join with nothing
    }
    f.redef();
    const int later = f.def_var("later", NcType::Double, {t});
    f.enddef();
    const float half = 0.5f;
    f.put(later, {1}, {d.myid == 0}, d.myid == 0 ? &half : nullptr);   // converted; nothing from the others
    f.close();

    NcFile g = NcFile::open(d.comm, path);
    REQUIRE(g.dim_len("time") == 3);
    double back = 0;
    g.get(g.var("later"), {1}, {1}, &back);
    REQUIRE(back == 0.5);
    REQUIRE(g.shape(g.var("a")) == std::vector<std::int64_t>{3, 16});
    REQUIRE(g.type(g.var("a")) == NcType::Float);
    REQUIRE(g.att_text(g.var("a"), "units") == "m/s");
    REQUIRE(g.att_double(g.var("a"), "scale") == 0.5);
    REQUIRE(g.att_double(NcFile::global, "nx") == 16);
    REQUIRE(g.has_var("later"));
    REQUIRE_FALSE(g.has_var("b"));
    REQUIRE_FALSE(g.has_att(NcFile::global, "ny"));
    double time[3];
    g.get(g.var("time"), {0}, {3}, time);
    REQUIRE(time[2] == 3.0);
    int got = 0;
    g.get(g.var("n"), {}, {}, &got);
    REQUIRE(got == 7);
  }
  remove_file(d, path);
  REQUIRE_THROWS(NcFile::open(d.comm, path));
}

namespace {
template <typename M, typename G> void convert(MPI_Comm comm, NcType t) {
  const auto path = file("convert");
  const std::vector<M> x{1, 2, 3, 4, 5};
  std::vector<G> y(5, G(0));
  {
    NcFile f = NcFile::create(comm, path, NcFile::Format::Large);
    const int v = f.def_var("a", t, {f.def_dim("x", 5)});
    f.enddef();
    f.put(v, {0}, {5}, x.data());
    f.close();
  }
  NcFile g = NcFile::open(comm, path);
  g.get(g.var("a"), {0}, {5}, y.data());
  INFO("file type " << int(t) << ", sizes in memory " << sizeof(M) << " " << sizeof(G));
  REQUIRE(y == std::vector<G>{1, 2, 3, 4, 5});
}
template <typename M> void convert_from(MPI_Comm comm) {
  for (NcType t : {NcType::Float, NcType::Double, NcType::Int, NcType::Int64}) {
    convert<M, float>(comm, t);
    convert<M, double>(comm, t);
    convert<M, int>(comm, t);
    convert<M, std::int64_t>(comm, t);
  }
}
} // namespace

// Cray's PnetCDF 1.12.3.13 loses the data of some of these without an error
TEST_CASE("Every pair of types in memory and in the file converts", "[io]") {
  if (!NcFile::available()) return;
  const Decomp d = testing::decomp(16, 12);
  if (d.myid > 0) return;
  convert_from<float>(MPI_COMM_SELF);
  convert_from<double>(MPI_COMM_SELF);
  convert_from<int>(MPI_COMM_SELF);
  convert_from<std::int64_t>(MPI_COMM_SELF);
  std::remove(file("convert").c_str());
}

TEST_CASE("Fields are written at their global place, in one file or in bands", "[io]") {
  if (!NcFile::available()) return;
  const int nx = 17, ny = 14, nk = 5;
  const Decomp d = testing::decomp(nx, ny);
  REQUIRE_THROWS(NcBand::make(d, 0));
  REQUIRE_THROWS(NcBand::make(d, d.nodey + 1));
  const int io = d.myi1 - 1, jo = d.myj1 - 1;
  const FArray3 a("a", {-2, -2, 0}, {d.ni + 4, d.nj + 4, nk + 1});
  a.fill(-1.0_r);
  Kokkos::parallel_for(box3(1, d.ni + 1, 1, d.nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) { a(i, j, k) = tag(i + io, j + jo, k); });
  const FArray2 b("b", {0, 0}, {d.ni + 1, d.nj + 1});
  Kokkos::parallel_for(box2(1, d.ni, 1, d.nj), KOKKOS_LAMBDA(int i, int j) { b(i, j) = tag(i + io, j + jo, 9); });

  for (int files = 1; files <= d.nodey; ++files) {
    NcBand band = NcBand::make(d, files);
    const auto path = file("field" + std::to_string(band.index));
    {
      NcFile f = NcFile::create(band.comm, path, NcFile::Format::Classic);
      const int t = f.def_dim("time", NcFile::unlimited), z = f.def_dim("zh", nk - 1);
      const int yh = f.def_dim("yh", band.ny), yf = f.def_dim("yf", band.ny + band.last), xh = f.def_dim("xh", nx), xf = f.def_dim("xf", nx + 1);
      const int v[5] = {f.def_var("c", NcType::Float, {t, z, yh, xh}), f.def_var("u", NcType::Float, {t, z, yh, xf}),
                        f.def_var("v", NcType::Float, {t, z, yf, xh}), f.def_var("s", NcType::Float, {t, yh, xh}),
                        f.def_var("l", NcType::Double, {yh, xh})};
      f.enddef();
      FieldWriter w(d, band);
      for (int r = 0; r < 2; ++r) {
        w.put(f, v[0], r, a, Stagger::C, 2, nk);
        w.put(f, v[1], r, a, Stagger::U, 2, nk);
        w.put(f, v[2], r, a, Stagger::V, 2, nk);
        w.put_level(f, v[3], r, b);
      }
      w.put_level(f, v[4], -1, a, 3);
      f.close();
    }
    NcFile g = NcFile::open(band.comm, path);
    for (const std::string name : {"c", "u", "v", "s", "l"}) {
      const auto shape = g.shape(g.var(name));
      size_t n = 1;
      for (auto x : shape) n *= size_t(x);
      std::vector<double> x(n);
      g.get(g.var(name), std::vector<std::int64_t>(shape.size(), 0), shape, x.data());
      const int nxv = nx + (name == "u"), nyv = band.ny + (name == "v" && band.last);
      const int nkv = name == "s" || name == "l" ? 1 : nk - 1, k0 = name == "s" ? 9 : name == "l" ? 3 : 2;
      REQUIRE(n == size_t(name == "l" ? 1 : 2) * nkv * nyv * nxv);
      long bad = 0;
      for (size_t m = 0; m < n; ++m) {
        const int i = int(m % nxv), j = int(m / nxv % nyv), k = int(m / nxv / nyv % nkv);
        bad += x[m] != double(tag(i + 1, band.j0 + j + 1, k + k0));
      }
      INFO("first " << x[0] << " expected " << tag(1, band.j0 + 1, k0));
      INFO(name << " in " << files << " files");
      REQUIRE(bad == 0);
    }
    g.close();
    REQUIRE((!band.last || band.j0 + band.ny == ny));
    MPI_Barrier(d.comm);
    if (d.myid == 0) for (int n = 0; n < files; ++n) std::remove(file("field" + std::to_string(n)).c_str());
    MPI_Barrier(d.comm);
    band.free();
  }
}

TEST_CASE("CM1 output files: contents, parts, continuation after a restart", "[io]") {
  if (!NcFile::available()) return;
  const int nx = 18, ny = 16, nk = 60;
  Namelist nl = testing::dry_case(nx, ny, nk);
  for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"testcase", "3"}, {"isnd", "19"}, {"iwnd", "9"}, {"iinit", "1"},
                             {"irandp", "1"}, {"iorigin", "2"}, {"ibalance", "0"}, {"stretch_z", "0"}, {"icor", "1"}, {"lspgrad", "2"}, {"fcor", "0.376e-4"},
                             {"tapfrq", "6.0"}, {"output_th", "1"}, {"output_u", "1"}, {"output_v", "1"}, {"output_w", "1"}, {"output_km", "1"},
                             {"stat_w", "1"}, {"stat_tmass", "1"}})
    nl.set(k, v);
  const Config c = Config::from_namelist(nl);
  const Decomp d = testing::decomp(nx, ny);
  const std::string dir = "io_tests_output_" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs);
  if (d.myid == 0) { std::filesystem::remove_all(dir); std::filesystem::create_directories(dir); }
  MPI_Barrier(d.comm);

  Model m(c, d);
  initialize_case(m, InitConfig::from_namelist(nl, c));
  m.add_default_processes();
  Output out(m, nl, dir);
  OutputOptions split;
  split.files = d.nodey;
  Output parts(m, nl, dir, split);
  REQUIRE(out.missing() == std::vector<std::string>{"kmh", "kmv"});
  // the first rank writes these files; the barrier lets all ranks read them
  auto series = [&](Output& o) { o.write_statistics(); o.write_profiles(); MPI_Barrier(d.comm); };
  series(out);
  REQUIRE(out.snapshot_number() == 1);
  m.step(); m.step();
  series(out);
  m.write_dump(dir + "/dump");
  REQUIRE(out.snapshot_number() == 2);
  REQUIRE(out.write_snapshot() == "cm1out_000002.nc");
  if (d.nodey > 1) parts.write_snapshot();
  REQUIRE_THROWS(Output(m, nl, dir, OutputOptions{d.nodey + 1, 0}));

  auto read = [&](const std::string& f, const std::string& name) {
    NcFile g = NcFile::open(MPI_COMM_SELF, dir + "/" + f);
    const auto shape = g.shape(g.var(name));
    size_t n = 1;
    for (auto x : shape) n *= size_t(x);
    std::vector<double> x(n);
    g.get(g.var(name), std::vector<std::int64_t>(shape.size(), 0), shape, x.data());
    g.close();
    return x;
  };
  // in the background, with the model running on: the same file
  REQUIRE(IoQueue::possible());       // not skipped in silence: the tests ask for MPI_THREAD_MULTIPLE
  if (IoQueue::possible()) {
    IoQueue queue(d.comm == MPI_COMM_NULL ? MPI_COMM_SELF : d.comm);
    const std::string there = dir + "/background";
    if (d.myid == 0) std::filesystem::create_directories(there);
    MPI_Barrier(MPI_COMM_WORLD);
    OutputOptions o;
    o.queue = &queue;
    Model b(c, d);
    initialize_case(b, InitConfig::from_namelist(nl, c));
    b.add_default_processes();
    Output bg(b, nl, there, o);
    bg.write_statistics();
    b.step(); b.step();
    bg.write_statistics();
    REQUIRE(bg.write_snapshot() == "cm1out_000002.nc");
    b.step();
    queue.wait();
    MPI_Barrier(MPI_COMM_WORLD);
    for (const char* f : {"cm1out_000002.nc", "cm1out_stats.nc"}) {
      NcFile x = NcFile::open(MPI_COMM_SELF, dir + "/" + f), y = NcFile::open(MPI_COMM_SELF, there + "/" + f);
      for (const auto& v : x.var_names()) {
        INFO(f << " " << v);
        const auto shape = x.shape(x.var(v));
        REQUIRE(y.shape(y.var(v)) == shape);
        std::size_t n = 1;
        for (const auto len : shape) n *= std::size_t(len);
        std::vector<double> p(n), q(n);
        const std::vector<std::int64_t> zero(shape.size(), 0);
        x.get(x.var(v), zero, shape, p.data());
        y.get(y.var(v), zero, shape, q.data());
        REQUIRE(p == q);
      }
      x.close(); y.close();
    }
  }
  // the snapshot holds the state
  const std::string snap = "cm1out_000002.nc";
  REQUIRE(read(snap, "time") == std::vector<double>{6.0});
  const int io = d.myi1 - 1, jo = d.myj1 - 1;
  const auto th = read(snap, "th"), u = read(snap, "u"), v = read(snap, "v"), w = read(snap, "w");
  REQUIRE(w.size() == size_t(nx * ny * (nk + 1)));
  const auto tha = m.state().tha.to_host(), ua = m.state().ua.to_host(), va = m.state().va.to_host(), wa = m.state().wa.to_host();
  const auto th0 = m.grid().th0.to_host();
  long bad = 0;
  for (int k = 1; k <= nk; ++k) for (int j = 1; j <= d.nj; ++j) for (int i = 1; i <= d.ni; ++i) {
    const size_t ig = size_t(i + io - 1), jg = size_t(j + jo - 1), kg = size_t(k - 1);
    bad += float(th[ig + nx * (jg + ny * kg)]) != float(Real(th0(k) + tha(i, j, k)));
    bad += float(u[ig + (nx + 1) * (jg + ny * kg)]) != float(ua(i, j, k));
    bad += float(v[ig + nx * (jg + (ny + 1) * kg)]) != float(va(i, j, k));
    bad += float(w[ig + nx * (jg + ny * kg)]) != float(wa(i, j, k));
  }
  REQUIRE(bad == 0);
  // the parts, one after the other, are the whole
  if (d.nodey > 1) {
    std::vector<std::vector<double>> got;
    for (int n = 0; n < d.nodey; ++n) got.push_back(read("cm1out_000002_part000" + std::to_string(n) + ".nc", "v"));
    long differ = 0;
    for (int k = 0; k < nk; ++k) {
      size_t at = size_t(nx * (ny + 1) * k);
      for (const auto& g : got) { const size_t n = g.size() / nk; for (size_t l = 0; l < n; ++l) differ += g[n * k + l] != v[at++]; }
    }
    REQUIRE(differ == 0);
  }
  // horizontal means and the maximum, from the fields
  const auto mean = read("cm1out_diag.nc", "th");
  REQUIRE(mean.size() == size_t(2 * nk));
  double wmax = -1e30;
  for (double x : w) wmax = std::fmax(wmax, x);
  REQUIRE(read("cm1out_stats.nc", "wmax").back() == Approx(wmax).epsilon(1e-6));
  for (int k = 0; k < nk; ++k) {
    double t = 0;
    for (int n = 0; n < nx * ny; ++n) t += th[size_t(nx * ny * k + n)] / (nx * ny);
    REQUIRE(mean[size_t(nk + k)] == Approx(t).epsilon(1e-6));
  }

  // a run that stopped after step 4 and is continued from step 2 replaces the later record
  m.step(); m.step();
  series(out);
  const auto before = read("cm1out_diag.nc", "thvarr_zh"), stats_before = read("cm1out_stats.nc", "wmax");
  Model again(c, d);
  again.add_default_processes();
  again.load_dump(dir + "/dump", 2);
  Output more(again, nl, dir);
  again.step(); again.step();
  series(more);
  REQUIRE(read("cm1out_stats.nc", "time") == std::vector<double>{0.0, 6.0, 12.0});
  REQUIRE(read("cm1out_diag.nc", "thvarr_zh") == before);
  REQUIRE(read("cm1out_stats.nc", "wmax") == stats_before);
  series(more);
  REQUIRE(read("cm1out_stats.nc", "time").size() == 4);
  // the first output after a restart may be later: records after the restart time go all the same
  Model third(c, d);
  third.add_default_processes();
  third.load_dump(dir + "/dump", 2);
  Output late(third, nl, dir);
  for (int n = 0; n < 5; ++n) third.step();
  series(late);
  REQUIRE(read("cm1out_stats.nc", "time") == std::vector<double>{0.0, 6.0, 21.0});
  // a snapshot between two output times does not replace a numbered one
  REQUIRE(!late.at_output_time());
  REQUIRE(late.write_snapshot(false) == "cm1out_step_00000007.nc");
  REQUIRE(read(snap, "time") == std::vector<double>{6.0});
  MPI_Barrier(d.comm);   // the other ranks may still be reading
  if (d.myid == 0) std::filesystem::remove_all(dir);
  MPI_Barrier(d.comm);
}

// A uniform layer of air with one cloud, half of it rising, rain that falls
// below it, and a sharp inversion: every average is known.
TEST_CASE("Vapour a little below 0, as centred advection leaves it, gives finite statistics and profiles", "[io]") {
  Namelist nl = testing::rico_case(18, 16);
  nl.set("radopt", "0");
  const Config c = Config::from_namelist(nl);
  Model m(c, testing::decomp(18, 16));
  m.add_default_processes();
  initialize_case(m, InitConfig::from_namelist(nl, c));
  const auto qa = m.state().qa;
  const int nqv = c.nqv, nk = c.nz;
  for (const Real q : {-3.0e-19_r, 0.0_r}) {
    Kokkos::parallel_for("negative_vapour", box3(3, 3, 3, 3, nk - 2, nk - 2), KOKKOS_LAMBDA(int i, int j, int k) { qa(i, j, k, nqv) = q; });
    for (const auto& list : {statistics(m, nl), domain_diagnostics(m, nl)})
      for (const auto& x : list) {
        INFO(x.name);
        for (const double v : x.v) REQUIRE(std::isfinite(v));
      }
  }
}

TEST_CASE("Averages over cloud classes and boundary-layer heights", "[io]") {
  if (!NcFile::available()) return;
  const int nx = 20, ny = 16, nk = 50, ktop = 30;   // inversion between levels 30 and 31, at 1200 m
  Namelist nl = testing::dry_case(nx, ny, nk);
  for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"testcase", "3"}, {"isnd", "19"}, {"iwnd", "9"}, {"iinit", "0"}, {"irandp", "0"}, {"iorigin", "2"},
                             {"ibalance", "0"}, {"stretch_z", "0"}, {"icor", "1"}, {"lspgrad", "2"}, {"fcor", "0.376e-4"}, {"ptype", "5"}, {"ihail", "0"},
                             {"ndcnst", "100.0"}, {"efall", "0"}, {"irdamp", "1"}, {"zd", "1800.0"}, {"output_sfcdiags", "2"}, {"output_maps", "1"}, {"map_z1", "590.0"}, {"maps_frq", "10.0"}, {"output_w", "1"},
                             {"hifrqfrq", "8.0"}, {"timax", "60.0"}, {"output_coldpool", "1"}, {"hf_vslab_ztop", "1500.0"}, {"hf_slab_z_w", "0., 585., 595., 990."},
                             {"hf_slab_z_thl", "10."}, {"hf_vslab_w", "1"}, {"hf_vslab_qt", "1"}, {"hf_slab_z_thv", "580."}})
    nl.set(k, v);
  {
    const double dy = nl.getd("dy", 0), dx = nl.getd("dx", 0);         // rows 15 and 2, one outside, row 2 again; column 3
    nl.set("hf_vslab_xz_y", std::to_string(6.4*dy)+", "+std::to_string(-6.4*dy)+", "+std::to_string(9*dy)+", "+std::to_string(-6.6*dy));
    nl.set("hf_vslab_yz_x", std::to_string(-7.4*dx));
  }
  const Config c = Config::from_namelist(nl);
  const Decomp d = testing::decomp(nx, ny);
  const std::string dir = "io_tests_classes_" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs);
  if (d.myid == 0) { std::filesystem::remove_all(dir); std::filesystem::create_directories(dir); }
  MPI_Barrier(d.comm);
  Model m(c, d);
  initialize_case(m, InitConfig::from_namelist(nl, c));

  const int io = d.myi1 - 1, jo = d.myj1 - 1, nqc = c.nqc, nqr = c.nql2, nqv = c.nqv;
  const auto tha = m.state().tha, wa = m.state().wa, ua = m.state().ua, va = m.state().va;
  const auto qa = m.state().qa;
  const auto th0 = m.grid().th0;
  Kokkos::deep_copy(qa.view(), 0.0_r);
  Kokkos::deep_copy(wa.view(), 0.0_r);
  Kokkos::deep_copy(ua.view(), 2.0_r);
  Kokkos::deep_copy(va.view(), -1.0_r);
  Kokkos::parallel_for(box3(1, d.ni, 1, d.nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const int ig = i + io, jg = j + jo;
    const bool cloud = ig <= 10 && jg <= 4 && k >= 11 && k <= 20, up = cloud && ig <= 5, rain = ig > 10 && jg <= 2 && k <= 5;   // 40, 20 and 20 of 320 points
    tha(i, j, k) = (k <= ktop ? 300.0_r : 310.0_r)+(up ? 2.0_r : 0.0_r)-(rain ? 1.0_r : 0.0_r)-th0(k);
    qa(i, j, k, nqv) = k <= ktop ? 0.012_r : 0.004_r;
    if (cloud) qa(i, j, k, nqc) = 1.0e-3_r;
    if (rain) qa(i, j, k, nqr) = 5.0e-5_r;
    if (up && k >= 12) wa(i, j, k) = 3.0_r;
    if (rain && k >= 2) wa(i, j, k) = -1.0_r;
  });
  Output out(m, nl, dir);
  out.write_profiles();
  const std::string snap = dir + "/" + out.write_snapshot();
  MPI_Barrier(d.comm);
  auto read = [&](const std::string& f, const std::string& name) {
    NcFile g = NcFile::open(MPI_COMM_SELF, f);
    size_t n = 1;
    const auto shape = g.shape(g.var(name));
    for (auto x : shape) n *= size_t(x);
    std::vector<double> x(n);
    g.get(g.var(name), std::vector<std::int64_t>(shape.size(), 0), shape, x.data());
    g.close();
    return x;
  };
  auto profile = [&](const std::string& name, int k) { return read(dir + "/cm1out_diag.nc", name)[size_t(k - 1)]; };
  // level 15: the mean of w is 3/16
  const double mean = 3.0 * 20 / 320;
  REQUIRE(profile("frac_c", 15) == Approx(40.0 / 320));
  REQUIRE(profile("frac_cu", 15) == Approx(20.0 / 320));
  REQUIRE(profile("frac_cc", 15) == Approx(20.0 / 320));
  REQUIRE(profile("frac_bc", 15) == Approx(20.0 / 320));
  REQUIRE(profile("frac_cdn", 15) == Approx(20.0 / 320));
  REQUIRE(profile("w_c", 15) == Approx(1.5));
  REQUIRE(profile("w_cu", 15) == Approx(3.0));
  REQUIRE(profile("w_cdn", 15) == Approx(0.0).margin(1e-12));
  REQUIRE(profile("ww_c", 15) == Approx(0.5 * ((3 - mean) * (3 - mean) + mean * mean)));
  REQUIRE(profile("th_cc", 15) == Approx(302.0));
  REQUIRE(profile("ql_c", 15) == Approx(1e-3));
  REQUIRE(profile("qt_c", 15) == Approx(0.013));
  REQUIRE(profile("u_c", 15) == Approx(2.0));
  REQUIRE(profile("v_cu", 15) == Approx(-1.0));
  REQUIRE(profile("buoy_cc", 15) > 0);
  REQUIRE(profile("buoy_cdn", 15) < 0);
  // level 3: rain outside cloud
  REQUIRE(profile("frac_dd", 3) == Approx(20.0 / 320));
  REQUIRE(profile("w_dd", 3) == Approx(-1.0));
  REQUIRE(profile("qp_dd", 3) == Approx(5e-5));
  REQUIRE(profile("th_dd", 3) == Approx(299.0));
  REQUIRE(profile("frac_c", 3) == 0);
  REQUIRE(profile("frac_cdn", 3) == 0);   // less than 1e-4 of rain
  // levels without any point of the class
  REQUIRE(profile("frac_c", 25) == 0);
  REQUIRE(profile("th_c", 25) == 0);
  REQUIRE(profile("mf_c", 25) == 0);
  for (const char* n : {"zinv", "zi", "zimin", "zimax", "ziq", "zitb"}) { INFO(n); REQUIRE(profile(n, 1) == Approx(ktop * 40.0)); }
  REQUIRE(profile("zivar", 1) == Approx(0.0).margin(1e-3));
  for (const char* n : {"zinv", "zi"}) for (double x : read(snap, n)) REQUIRE(x == Approx(ktop * 40.0));
  // the maps (output_maps): cloud in levels 11 to 20, w at the w level nearest to 590 m, the lowest level
  const auto top = read(snap, "ctop"), base = read(snap, "cbase"), w600 = read(snap, "w_z1"), th1 = read(snap, "th1"), qv1 = read(snap, "qv1");
  REQUIRE(top.size() == size_t(nx * ny));
  for (int jg = 1; jg <= ny; ++jg) for (int ig = 1; ig <= nx; ++ig) {
    const size_t at = size_t(ig - 1 + nx * (jg - 1));
    const bool cloud = ig <= 10 && jg <= 4, rain = ig > 10 && jg <= 2;
    REQUIRE(top[at] == Approx(cloud ? 800.0 : 0.0));
    REQUIRE(base[at] == Approx(cloud ? 400.0 : 0.0));
    REQUIRE(w600[at] == Approx(cloud && ig <= 5 ? 3.0 : 0.0));
    REQUIRE(th1[at] == Approx(rain ? 299.0 : 300.0));
    REQUIRE(qv1[at] == Approx(0.012));
  }
  // the maps alone (maps_frq = 10 s with steps of 4 s): the 2-d fields of the snapshot, numbered by the multiple passed
  REQUIRE(!out.maps_due());
  REQUIRE(out.write_maps() == "cm1maps_000001.nc");
  MPI_Barrier(d.comm);
  REQUIRE(read(dir + "/cm1maps_000001.nc", "ctop") == top);
  REQUIRE(read(dir + "/cm1maps_000001.nc", "w_z1") == w600);
  {
    NcFile g = NcFile::open(MPI_COMM_SELF, dir + "/cm1maps_000001.nc");
    REQUIRE(!g.has_var("w"));
    g.close();
  }
  // slices and planes (hifrq.F), in one file and in bands of which some hold no plane
  {
    const auto& lost = out.missing();
    REQUIRE(std::count(lost.begin(), lost.end(), "a plane of hf_vslab_xz_y") == 2);
    REQUIRE(std::count(lost.begin(), lost.end(), "a level of hf_slab_z_w") == 1);      // 585 and 595 m are nearest to one level
    OutputOptions split;
    split.files = d.nodey;
    if (d.nodey > 1) Output(m, nl, dir, split).write_hifrq();
    MPI_Barrier(d.comm);
    const std::string whole = dir + "/" + out.write_hifrq();
    REQUIRE(whole == dir + "/cm1out_hf_000001.nc");
    MPI_Barrier(d.comm);
    REQUIRE(read(whole, "zinv").size() == size_t(nx * ny));
    REQUIRE(read(whole, "z_w_zh") == std::vector<double>{20.0, 580.0, 980.0});
    REQUIRE(read(whole, "zv").size() == 38);                        // 20 to 1500 m
    REQUIRE(read(whole, "y_xz")[0] == Approx(6.5 * c.dy));
    REQUIRE(read(whole, "y_xz")[1] == Approx(-6.5 * c.dy));
    REQUIRE(read(whole, "x_yz")[0] == Approx(-7.5 * c.dx));
    const auto w = read(whole, "w_zh"), wxz = read(whole, "w_xz"), wyz = read(whole, "w_yz"), qt = read(whole, "qt_xz"), thl = read(whole, "thl"), thv = read(whole, "thv"), thv1 = read(whole, "thv1");
    REQUIRE(w.size() == size_t(3 * nx * ny));
    REQUIRE(wxz.size() == size_t(2 * 38 * nx));
    REQUIRE(wyz.size() == size_t(38 * ny));
    const auto velocity = [&](int ig, int jg, int k) {              // of the state above, at scalar levels
      auto at = [&](int l) { return ig <= 5 && jg <= 4 && l >= 12 && l <= 20 ? 3.0 : ig > 10 && jg <= 2 && l >= 2 && l <= 5 ? -1.0 : 0.0; };
      return 0.5 * (at(k) + at(k + 1));
    };
    const double repsm1 = m.constants().repsm1;
    const int levels[] = {1, 15, 25}, rows[] = {15, 2};
    for (int jg = 1; jg <= ny; ++jg) for (int ig = 1; ig <= nx; ++ig) {
      const size_t at = size_t(ig - 1 + nx * (jg - 1));
      const bool cloud = ig <= 10 && jg <= 4, rain = ig > 10 && jg <= 2;
      for (int l = 0; l < 3; ++l) REQUIRE(w[at + size_t(l * nx * ny)] == Approx(velocity(ig, jg, levels[l])));
      REQUIRE(thl[at] == Approx(300.0 - (rain ? 1.0 + 5.0e-5 * 2.5e6 / 1005 : 0.0)).epsilon(1e-5));
      REQUIRE(thv[at] == Approx((300.0 + (cloud && ig <= 5 ? 2.0 : 0.0)) * (1 + repsm1 * 0.012 - (cloud ? 1.0e-3 : 0.0))));
      REQUIRE(thv1[at] == Approx((300.0 - (rain ? 1.0 : 0.0)) * (1 + repsm1 * 0.012 - (rain ? 5.0e-5 : 0.0))));
    }
    for (int k = 1; k <= 38; ++k) {
      for (int p = 0; p < 2; ++p) for (int ig = 1; ig <= nx; ++ig) {
        const size_t at = size_t(ig - 1 + nx * (k - 1 + 38 * p));
        const bool low = rows[p] == 2;
        REQUIRE(wxz[at] == Approx(velocity(ig, rows[p], k)));
        REQUIRE(qt[at] == Approx((k <= ktop ? 0.012 : 0.004) + (low && ig <= 10 && k >= 11 && k <= 20 ? 1.0e-3 : 0.0) + (low && ig > 10 && k <= 5 ? 5.0e-5 : 0.0)));
      }
      for (int jg = 1; jg <= ny; ++jg) REQUIRE(wyz[size_t(jg - 1 + ny * (k - 1))] == Approx(velocity(3, jg, k)));
    }
    // cloud base at 420 m: theta_v to 336 m, 8 whole levels and 16 m of the next one, all below the cloud
    const auto column = read(whole, "thv_int_cp");
    REQUIRE(column[size_t(nx * ny - 1)] == Approx(336.0 * 300.0 * (1 + repsm1 * 0.012)));
    REQUIRE(column[size_t(nx - 1)] == Approx(336.0 * 300.0 * (1 + repsm1 * 0.012) - 200.0 * (300.0 * 5.0e-5 + 1 + repsm1 * 0.012)).epsilon(1e-6));
    MPI_Barrier(d.comm);
  }
  std::vector<int> due;
  for (int n = 1; n <= 8; ++n) {
    m.start(n, 4.0 * n);
    if (out.maps_due()) { due.push_back(n); out.write_maps(); }
  }
  REQUIRE(due == std::vector<int>{3, 5, 8});   // 12, 20 and 32 s
  MPI_Barrier(d.comm);
  REQUIRE(read(dir + "/cm1maps_000004.nc", "time") == std::vector<double>{32.0});
  MPI_Barrier(d.comm);   // the other ranks may still be reading
  if (d.myid == 0) std::filesystem::remove_all(dir);
  MPI_Barrier(d.comm);
}
#endif
