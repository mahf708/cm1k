#include <catch2/catch.hpp>

#include "cm1k_testing.hpp"
#include "io/cm1k_ncfile.hpp"

#include <cstdio>

using namespace cm1k;

namespace {
KOKKOS_INLINE_FUNCTION Real tag(int ig, int jg, int k) { return Real(ig + 100 * (jg + 100 * k)); }
// single and double precision tests may run side by side in one directory
std::string file(const std::string& name) { return "io_tests_" + std::to_string(sizeof(Real)) + "_" + name + ".nc"; }
void remove_file(const Decomp& d, const std::string& p) {
#ifdef CM1K_HAVE_MPI
  MPI_Barrier(d.comm);
#endif
  if (d.myid == 0) std::remove(p.c_str());
}
} // namespace

#ifdef CM1K_HAVE_MPI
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
    f.def_var("later", NcType::Double, {t});
    f.enddef();
    f.close();

    NcFile g = NcFile::open(d.comm, path);
    REQUIRE(g.dim_len("time") == 3);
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
#endif
