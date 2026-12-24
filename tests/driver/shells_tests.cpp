// The options that the subsiding-shell runs of Mulhern et al. (2026) need: explicit
// acoustic steps, dissipative heating, nudging of the vapour, parcels.
// Agreement with the Fortran is checked with tests/validation/cm1k_validate.

#include <catch2/catch.hpp>

#include "cm1k_testing.hpp"
#include "driver/cm1k_model.hpp"
#include "driver/cm1k_nudging.hpp"
#include "init/cm1k_init.hpp"

#include <cmath>
#include <cstdio>
#include <memory>
#include <string>

using namespace cm1k;

namespace {
std::unique_ptr<Model> start(const Namelist& nl, const Decomp& d) {
  const Config c = Config::from_namelist(nl);
  auto m = std::make_unique<Model>(c, d);
  initialize_case(*m, InitConfig::from_namelist(nl, c));
  m->add_default_processes();
  return m;
}
long different(const FArray1& a, const FArray1& b) {
  const auto x = a.to_host(), y = b.to_host();
  long n = 0;
  for (int i = x.lb(0); i <= x.ub(0); ++i) n += x(i) != y(i);
  return n;
}
} // namespace

TEST_CASE("Options of the shell runs are read", "[shells]") {
  const Namelist nl = testing::shells_case(12, 12);
  const Config c = Config::from_namelist(nl);
  REQUIRE((c.psolver == 2 && c.idiss == 1 && c.nudging.on && c.parcels.on));
  REQUIRE(c.bbc == 3);                    // bbc = 1 in the namelist, but there is a surface model
  REQUIRE(c.nudging.z.size() == c.nudging.qv.size());
  const std::pair<const char*, const char*> bad[] = {{"stretch_z", "1"}, {"do_lsnudge_qv", ".false."},
    {"lsnudge_tau", "0.0"}, {"lsnudge_end", "200000.0"}, {"prcl_dxy", "0.0"}, {"prclfrq", "20.0"}};
  for (const auto& [k, v] : bad) {
    Namelist m = nl;
    m.set(k, v);
    INFO(k << " = " << v);
    REQUIRE_THROWS(Config::from_namelist(m));
  }
}

TEST_CASE("Acoustic steps limited by dz too", "[shells]") {
  REQUIRE(acoustic_steps(100, 100, 1.0, nullptr, 100) == 8);    // 0.5*100/360 = 0.139 s
  REQUIRE(acoustic_steps(100, 100, 1.0) == 6);                  // 0.6*100/360 = 0.167 s
  REQUIRE(acoustic_steps(100, 100, 1.0, nullptr, 50) == 16);
}

TEST_CASE("Nudging: towards the profile, above its lowest height, the same when repeated", "[shells]") {
  const Decomp d = testing::decomp(12, 12);
  auto m = start(testing::shells_case(12, 12), d);
  Nudging nudge;
  nudge.initialize(*m);
  const int nqv = m->config().nqv, nk = m->config().nz;
  FArray1 t[2] = {FArray1("first", {1}, {nk}), FArray1("second", {1}, {nk})};
  for (auto& column : t) {
    const auto qten = m->ten().qten;
    m->dyn().begin_tendencies();   // clears the tendencies, computes the domain means
    nudge.add_tendencies(*m);
    const auto x = column;
    Kokkos::parallel_for("column", Kokkos::RangePolicy<ExeSpace>(1, nk + 1), KOKKOS_LAMBDA(int k) { x(k) = qten(1, 1, k, nqv); });
  }
  REQUIRE(different(t[0], t[1]) == 0);
  const auto x = t[0].to_host(), zh = m->grid().zh.to_host(), qv0 = m->grid().qv0.to_host();
  for (int k = 1; k <= nk; ++k) {
    CAPTURE(k);
    if (zh(k) < 3900.0_r) REQUIRE(x(k) == 0.0_r);
    // the profile has 10% more vapour than the sounding. Between its levels the
    // two are not interpolated alike, so compare only low down, where it is smooth
    else if (zh(k) < 8000.0_r) REQUIRE(double(x(k)) == Approx(0.1*double(qv0(k))/21600.0).epsilon(0.5));
  }
}

TEST_CASE("Shell run: the same on any number of ranks, parcels stay in the domain, restart is exact", "[shells]") {
  Namelist nl = testing::shells_case(12, 12);
  nl.set("prcl_start", "20.0");
  const Decomp d = testing::decomp(12, 12);
  auto m = start(nl, d), one = start(nl, Decomp::serial(12, 12));
  const std::string path = "shells_tests" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs) + ".nc";
  FArray1 z0;
  for (int n = 1; n <= 20; ++n) {
    m->step(); one->step();
    if (n == 5) { z0 = FArray1("z0", {1}, {m->fields().f1.at("parcel_z").ub(0)}); z0.deep_copy_from(m->fields().f1.at("parcel_z")); }   // where they start
#ifdef CM1K_HAVE_PNETCDF
    if (n == 10) m->write_restart(path);
#endif
  }
  REQUIRE(m->nonfinite().empty());
  const auto& b = m->grid().b;
  const int io = d.myi1 - 1, jo = d.myj1 - 1;
  for (const char* name : {"ua", "va", "wa", "ppi", "tha", "prs", "qa_qv", "qa_qc", "tkea"}) {
    const auto x = m->fields().f3.at(name).a, y = one->fields().f3.at(name).a;
    long bad = 0;
    Kokkos::parallel_reduce(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k, long& n) { n += x(i, j, k) != y(i + io, j + jo, k); }, bad);
    INFO(name);
    REQUIRE(bad == 0);
  }
  for (const char* name : {"parcel_x", "parcel_y", "parcel_z"}) {
    INFO(name);
    REQUIRE(m->fields().f1.at(name).ub(0) == 6*6*11);
    REQUIRE(different(m->fields().f1.at(name), one->fields().f1.at(name)) == 0);
  }
  REQUIRE(different(m->fields().f1.at("parcel_z"), z0) > 0);
  const auto x = m->fields().f1.at("parcel_x").to_host(), z = m->fields().f1.at("parcel_z").to_host();
  for (int n = 1; n <= x.ub(0); ++n) REQUIRE((x(n) >= -3000.0_r && x(n) <= 3000.0_r && z(n) > 0.0_r && z(n) < 15000.0_r));
#ifdef CM1K_HAVE_PNETCDF
  {
    const Config c = Config::from_namelist(nl);
    Model r(c, d);
    r.add_default_processes();
    r.load_restart(path);
    for (int n = 0; n < 10; ++n) r.step();
    REQUIRE(r.checksum() == m->checksum());
    for (const char* name : {"parcel_x", "parcel_y", "parcel_z"}) REQUIRE(different(r.fields().f1.at(name), m->fields().f1.at(name)) == 0);
  }
#ifdef CM1K_HAVE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  if (d.myid == 0) std::remove(path.c_str());
#endif
}
