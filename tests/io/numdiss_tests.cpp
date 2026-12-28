// Optical-turbulence output (output_cn2): the numerical dissipation of a wave, slabs and planes against the 3-d
// fields, any decomposition, and no effect on the run.

#include "cm1k_isentropic.hpp"
#include "cm1k_testing.hpp"

#include "driver/cm1k_model.hpp"
#include "dynamics/cm1k_numdiss.hpp"
#include "init/cm1k_init.hpp"
#include "io/cm1k_ncfile.hpp"
#include "io/cm1k_output.hpp"

#include <catch2/catch.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <string>
#include <utility>
#include <vector>

using namespace cm1k;

namespace {

testing::ThreadedMpi threaded_mpi;

// output of every kind at the third step, hf files at the first one too
Namelist with_cn2(int nx, int ny, const char* output_cn2) {
  Namelist nl = testing::rico_case(nx, ny);
  const std::pair<const char*, const char*> kv[] = {{"radopt", "0"}, {"iorigin", "2"}, {"output_cn2", output_cn2}, {"tapfrq", "9.0"}, {"diagfrq", "9.0"}, {"hifrqfrq", "3.0"},
    {"timax", "60.0"}, {"hf_vslab_xz_y", "50.0, -350.0"}, {"hf_vslab_yz_x", "150.0"}, {"hf_vslab_ztop", "3600.0"},
    {"hf_slab_z_ct2", "0., 500., 860."}, {"hf_slab_z_cq2", "650."}, {"hf_slab_z_ctq", "30., 3570."}, {"hf_vslab_ct2", "1"}, {"hf_vslab_cq2", "1"}, {"hf_vslab_ctq", "1"}};
  for (const auto& x : kv) nl.set(x.first, x.second);
  return nl;
}

void run(Model& m, const Namelist& nl, int steps) {
  const Config& c = m.config();
  const Decomp& d = m.decomp();
  m.add_default_processes(false, nl.geti("output_cn2", 0) > 0);
  initialize_case(m, InitConfig::from_namelist(nl, c));
  // a cloud, for the condensate and the in-cloud coefficients
  const auto qa = m.state().qa;
  const int io = d.myi1 - 1, jo = d.myj1 - 1, nqv = c.nqv, nqc = c.nqc;
  Kokkos::parallel_for(box3(1, d.ni, 1, d.nj, 10, 16), KOKKOS_LAMBDA(int i, int j, int k) {
    const int ig = i+io, jg = j+jo;
    if (ig >= 4 && ig <= 9 && jg >= 3 && jg <= 8) { qa(i, j, k, nqv) = 1.3_r*qa(i, j, k, nqv); qa(i, j, k, nqc) = 1.0e-3_r; }
  });
  HaloExchange h("cloud", d, {HaloField{species(qa, nqv), Stagger::C, 3, kAll, 1, c.nz}, HaloField{species(qa, nqc), Stagger::C, 3, kAll, 1, c.nz}});
  h.exchange();
  for (int n = 0; n < steps; ++n) m.step();
}

double sum_of(const Model& m, const FArray3& a) {
  double s = 0;
  Kokkos::parallel_reduce(box3(1, m.grid().b.ni, 1, m.grid().b.nj, 1, m.grid().b.nk), KOKKOS_LAMBDA(int i, int j, int k, double& t) { t += a(i, j, k); }, s);
  return s;
}

} // namespace

TEST_CASE("Linear numerical dissipation of a wave", "[numdiss]") {
  // q_v = q0+A sin(kx) in uniform flow: chi = 2 |u|/(60 dx) <(third difference)^2> = |u|/(60 dx) A^2 (2 sin(k dx/2))^6
  const int nx = 16;
  Namelist nl = with_cn2(nx, 16, "1");
  for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"testcase", "0"}, {"isfcflx", "0"}, {"ptype", "0"}, {"icor", "0"}, {"lspgrad", "0"}, {"tapfrq", "0.5"}, {"dtl", "0.5"}, {"cm1setup", "1"}, {"iwnd", "0"}, {"isnd", "4"}, {"irandp", "0"}})
    nl.set(k, v);
  const Config c = Config::from_namelist(nl);
  const Decomp d = testing::decomp(c.nx, c.ny);
  for (const bool along_x : {true, false}) {
    Model m(c, d);
    m.add_default_processes(false, true);
    testing::isentropic(m, along_x ? -7.0 : 0.0, along_x ? 0.0 : 5.0, 0.0, false);
    const auto qv = species(m.state().qa, c.nqv);
    const double wave = 2.0*std::acos(-1.0)/nx, amplitude = 1.0e-4;
    const int first = along_x ? d.myi1-1 : d.myj1-1;
    Kokkos::parallel_for(box3(1, d.ni, 1, d.nj, 1, c.nz), KOKKOS_LAMBDA(int i, int j, int k) {
      qv(i, j, k) = Real(1.0e-3+amplitude*Kokkos::sin(wave*double((along_x ? i : j)+first)));
    });
    HaloExchange("wave", m.decomp(), {HaloField{qv, Stagger::C, 3, kAll, 1, c.nz}}).exchange();
    m.step();
    double s = sum_of(m, m.numdiss()->rates().lin[DissipationRates::Qt]);
    MPI_Allreduce(MPI_IN_PLACE, &s, 1, MPI_DOUBLE, MPI_SUM, d.comm);
    const double speed = along_x ? 7.0 : 5.0;
    REQUIRE(s/(double(nx)*c.ny*c.nz) == Approx(speed/(60.0*c.dx)*amplitude*amplitude*std::pow(2.0*std::sin(0.5*wave), 6)).epsilon(0.01));
  }
}

TEST_CASE("Optical-turbulence output: slabs, 3-d fields, ranks, and no effect on the run", "[numdiss]") {
  if (!NcFile::available()) return;
  const int nx = 18, ny = 16;
  const Namelist nl = with_cn2(nx, ny, "2"), off = with_cn2(nx, ny, "0");
  const Config c = Config::from_namelist(nl);
  const Decomp d = testing::decomp(nx, ny);
  const std::string dir = "numdiss_tests_"+std::to_string(sizeof(Real))+"_np"+std::to_string(d.numprocs);
  if (d.myid == 0) { std::filesystem::remove_all(dir); std::filesystem::create_directories(dir); }
  MPI_Barrier(d.comm);
  Model many(c, d), without(c, d), one(c, Decomp::serial(nx, ny));
  run(many, nl, 3);
  run(without, off, 3);
  run(one, nl, 3);
  REQUIRE(without.numdiss() == nullptr);
  REQUIRE(many.checksum() == without.checksum());
  REQUIRE(many.checksum() == one.checksum());
  REQUIRE(many.numdiss()->valid(many));

  // any decomposition gives the same bits
  const auto a = many.numdiss()->optical(many), b = one.numdiss()->optical(one);
  const int io = d.myi1 - 1, jo = d.myj1 - 1;
  for (int n = 0; n < OpticalTurbulence::N; ++n) {
    long bad = 0, positive = 0;
    Kokkos::parallel_reduce(box3(1, d.ni, 1, d.nj, 1, c.nz), KOKKOS_LAMBDA(int i, int j, int k, long& x, long& y) {
      x += a(i, j, k, n) != b(i+io, j+jo, k, n);
      y += b(i+io, j+jo, k, n) > 0.0_r;
    }, bad, positive);
    MPI_Allreduce(MPI_IN_PLACE, &positive, 1, MPI_LONG, MPI_SUM, d.comm);
    CAPTURE(OpticalTurbulence::names[n].name);
    REQUIRE(bad == 0);
    REQUIRE((positive > 0 || n == OpticalTurbulence::Ctq || n == OpticalTurbulence::CtqSgs));
  }

  Output out(many, nl, dir);
  for (const char* n : {"ct2", "cq2", "ctq", "cn2vis"}) REQUIRE(std::count(out.missing().begin(), out.missing().end(), n) == 0);
  const std::string snap = dir+"/"+out.write_snapshot(), hf = dir+"/"+out.write_hifrq();
  out.write_profiles();
  MPI_Barrier(d.comm);
  const auto read = [&](const std::string& f, const std::string& v) {
    NcFile nc = NcFile::open(MPI_COMM_SELF, f);
    const auto shape = nc.shape(nc.var(v));
    size_t n = 1;
    for (const auto l : shape) n *= size_t(l);
    std::vector<double> x(n);
    nc.get(nc.var(v), std::vector<std::int64_t>(shape.size(), 0), shape, x.data());
    nc.close();
    return x;
  };
  const struct { const char* name; std::vector<int> levels; } slabs[] = {{"ct2", {1, 9, 15}}, {"cq2", {11}}, {"ctq", {1, 60}}};
  for (const auto& s : slabs) {
    CAPTURE(s.name);
    const auto whole = read(snap, s.name), slab = read(hf, s.name), xz = read(hf, std::string(s.name)+"_xz"), yz = read(hf, std::string(s.name)+"_yz");
    const auto at = [&](int i, int j, int k) { return whole[size_t(i-1+nx*(j-1+ny*(k-1)))]; };
    REQUIRE(slab.size() == s.levels.size()*size_t(nx*ny));
    REQUIRE(xz.size() == size_t(2*nx*c.nz));
    REQUIRE(yz.size() == size_t(ny*c.nz));
    REQUIRE(*std::max_element(slab.begin(), slab.end()) > 0.0);
    long bad = 0;
    const int rows[] = {9, 5}, column = 11;                          // y = 50 and -350 m, x = 150 m
    for (size_t l = 0; l < s.levels.size(); ++l)
      for (int j = 1; j <= ny; ++j) for (int i = 1; i <= nx; ++i) bad += slab[size_t(i-1+nx*(j-1+ny*int(l)))] != at(i, j, s.levels[l]);
    for (int k = 1; k <= c.nz; ++k) {
      for (int p = 0; p < 2; ++p) for (int i = 1; i <= nx; ++i) bad += xz[size_t(i-1+nx*(k-1+c.nz*p))] != at(i, rows[p], k);
      for (int j = 1; j <= ny; ++j) bad += yz[size_t(j-1+ny*(k-1))] != at(column, j, k);
    }
    REQUIRE(bad == 0);
    // and the profile is the mean of the field
    const auto profile = read(dir+"/cm1out_diag.nc", s.name);
    for (int k = 1; k <= c.nz; ++k) {
      double mean = 0, size = 0;
      for (int j = 1; j <= ny; ++j) for (int i = 1; i <= nx; ++i) { mean += at(i, j, k)/(nx*ny); size += std::fabs(at(i, j, k))/(nx*ny); }
      REQUIRE(std::fabs(profile[size_t(k-1)]-mean) <= 1.0e-5*size);
    }
  }
  MPI_Barrier(d.comm);
  if (d.myid == 0) std::filesystem::remove_all(dir);
  MPI_Barrier(d.comm);
}

TEST_CASE("Optical-turbulence output needs a sub-grid scheme and 5th-order advection", "[numdiss]") {
  for (const auto& [name, value] : std::vector<std::pair<const char*, const char*>>{{"sgsmodel", "0"}, {"vadvordrs", "6"}}) {
    Namelist nl = with_cn2(16, 16, "1");
    nl.set(name, value);
    nl.set("hadvordrs", nl.gets("vadvordrs", "5"));
    nl.set("advwenos", "0");
    if (nl.geti("sgsmodel", 1) == 0) for (const char* n : {"bbc", "sfcmodel", "isfcflx", "ramp_sgs", "cm1setup"}) nl.set(n, std::string(n) == "bbc" ? "1" : "0");
    const Config c = Config::from_namelist(nl);
    CAPTURE(name);
    Model m(c, Decomp::serial(16, 16));
    REQUIRE_THROWS_WITH(run(m, nl, 0), Catch::Contains("output_cn2 needs"));
  }
}
