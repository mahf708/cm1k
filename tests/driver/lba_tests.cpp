// Convection over land with prescribed surface fluxes: testcase = 20 (LBA), sfcmodel = 5, nudging of the wind and
// theta, and fluxes from a file (do_sfcflux_tv).
// Agreement with the Fortran is checked with tests/validation/cm1k_validate (oracle/run/lba_ref.sh).

#include <catch2/catch.hpp>

#include "cm1k_testing.hpp"
#include "driver/cm1k_model.hpp"
#include "driver/cm1k_nudging.hpp"
#include "init/cm1k_init.hpp"
#include "surface/cm1k_similarity.hpp"
#include "surface/cm1k_surface.hpp"

#include <cmath>
#include <cstdio>
#include <memory>
#include <string>

using namespace cm1k;

namespace {
constexpr double tight = sizeof(Real) == 4 ? 2.0e-6 : 1.0e-12;

std::unique_ptr<Model> start(const Namelist& nl, const Decomp& d) {
  const Config c = Config::from_namelist(nl);
  auto m = std::make_unique<Model>(c, d);
  initialize_case(*m, InitConfig::from_namelist(nl, c));
  m->add_default_processes();
  return m;
}

// testcase = 0 with fluxes from tests/share/shells/sfcflux_tv.dat and a friction velocity from the wind
Namelist file_case(int nx, int ny) {
  Namelist nl = testing::lba_case(nx, ny);
  nl.set("testcase", "0"); nl.set("do_sfcflux_tv", ".true."); nl.set("timax", "900.0");
  return nl;
}
auto field2(const Model& m, const char* name) { return m.fields().f2.at(name).to_host(); }

void same_on_any_ranks_and_after_restart(const Namelist& nl, const std::string& tag) {
  const Decomp d = testing::decomp(12, 12);
  auto m = start(nl, d), one = start(nl, Decomp::serial(12, 12));
  const std::string path = tag + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs) + ".nc";
  for (int n = 1; n <= 16; ++n) {
    m->step(); one->step();
#ifdef CM1K_HAVE_PNETCDF
    if (n == 8) m->write_restart(path);
#endif
  }
  REQUIRE(m->nonfinite().empty());
  const auto& b = m->grid().b;
  const int io = d.myi1 - 1, jo = d.myj1 - 1;
  for (const char* name : {"ua", "va", "wa", "tha", "qa_qv", "tkea"}) {
    const auto x = m->fields().f3.at(name).a, y = one->fields().f3.at(name).a;
    long bad = 0;
    Kokkos::parallel_reduce(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k, long& n) { n += x(i, j, k) != y(i + io, j + jo, k); }, bad);
    INFO(name);
    REQUIRE(bad == 0);
  }
#ifdef CM1K_HAVE_PNETCDF
  {
    const Config c = Config::from_namelist(nl);
    Model r(c, d);
    r.add_default_processes();
    r.load_restart(path);
    for (int n = 0; n < 8; ++n) r.step();
    REQUIRE(r.checksum() == m->checksum());
  }
#ifdef CM1K_HAVE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  if (d.myid == 0) std::remove(path.c_str());
#endif
}
} // namespace

TEST_CASE("Options of the LBA case are read", "[lba]") {
  const Namelist nl = testing::lba_case(12, 12);
  const Config c = Config::from_namelist(nl);
  REQUIRE((c.surface.sfcmodel == 5 && c.surface.lu0 == 13 && !c.surface.lba_const));
  REQUIRE((c.nudging.do_u && c.nudging.do_v && !c.nudging.do_th && !c.nudging.do_qv));
  const std::pair<const char*, const char*> bad[] = {{"sfcmodel", "1"}, {"lu0", "7"}, {"isnd", "4"}, {"lspgrad", "2"}, {"cnst_ust", "0.0"},
    {"isfcflx", "0"}, {"radopt", "2"}, {"do_sfcflux_tv", ".true."}, {"testcase", "0"}};
  for (const auto& [k, v] : bad) {
    Namelist m = nl;
    m.set(k, v);
    INFO(k << " = " << v);
    REQUIRE_THROWS(Config::from_namelist(m));
  }
  Namelist none = nl;                        // no surface model at all
  none.set("sfcmodel", "0"); none.set("isfcflx", "0");
  REQUIRE_THROWS(Config::from_namelist(none));
  Namelist damped = nl;
  damped.set("irdamp", "1");
  REQUIRE(Config::from_namelist(damped).irdamp == 2);      // as param.F
  Namelist off = file_case(12, 12);
  off.set("sfcmodel", "1"); off.set("lu0", "16"); off.set("set_flx", "1");
  REQUIRE_NOTHROW(Config::from_namelist(off));
  off.set("isfcflx", "0");
  REQUIRE_THROWS(Config::from_namelist(off));
  Namelist rough = file_case(12, 12);
  rough.set("set_znt", "1"); rough.set("cnst_znt", "10.0");
  REQUIRE_THROWS(start(rough, testing::decomp(12, 12)));
  Namelist long_run = file_case(12, 12);
  REQUIRE_NOTHROW(start(long_run, testing::decomp(12, 12)));
  long_run.set("timax", "2000.0");         // the file ends at 1000 s
  REQUIRE_THROWS(start(long_run, testing::decomp(12, 12)));
}

TEST_CASE("Surface fluxes of Grabowski et al. (2006)", "[lba]") {
  Config::Surface o;
  auto at = [&](double hours) { return lba_fluxes(o, Real(3600*hours)); };
  REQUIRE(double(at(5.25).sensible) == Approx(270.0));
  REQUIRE(double(at(5.25).latent) == Approx(554.0));
  const double f = std::cos(std::acos(-1.0)/2*(5.25-2.0)/5.25);
  REQUIRE(double(at(2.0).sensible) == Approx(270.0*std::pow(f, 1.5)));
  REQUIRE(double(at(2.0).latent) == Approx(554.0*std::pow(f, 1.3)));
  REQUIRE(double(at(0.0).latent) == Approx(0.0).margin(1.0e-5));
  REQUIRE((at(10.5).sensible == 0.0_r && at(11.0).latent == 0.0_r));
  o.lba_const = true; o.lba_shflx = 161.0_r; o.lba_lhflx = 343.0_r;
  REQUIRE((at(3.0).sensible == 161.0_r && at(20.0).latent == 343.0_r));
}

TEST_CASE("Prescribed fluxes in W/m2, constant friction velocity", "[lba]") {
  Namelist nl = testing::lba_case(12, 12);
  nl.set("lba_flx_const", ".true.");
  auto m = start(nl, testing::decomp(12, 12));
  for (int n = 0; n < 3; ++n) m->step();
  const auto ust = field2(*m, "ust"), th = field2(*m, "thflux"), qv = field2(*m, "qvflux"), psfc = field2(*m, "psfc"), tsk = field2(*m, "tsk");
  const Constants c = m->constants();
  const auto& b = m->grid().b;
  for (int j = 1; j <= b.nj; ++j)
    for (int i = 1; i <= b.ni; ++i) {
      REQUIRE(ust(i, j) == 0.25_r);
      const double rho = 161.0/(double(c.cp)*double(th(i, j)));
      REQUIRE(rho == Approx(double(psfc(i, j))/(287.0*300.0*1.01)).epsilon(0.02));
      REQUIRE(double(c.xlv)*rho*double(qv(i, j)) == Approx(343.0));
      REQUIRE((tsk(i, j) > 300.0_r && tsk(i, j) < 320.0_r));     // warmer than the air above it
    }
}

TEST_CASE("Fluxes from a file: linear in time, friction velocity from similarity theory", "[lba]") {
  auto m = start(file_case(12, 12), testing::decomp(12, 12));     // dt = 4 s, times 0, 40 and 1000 s
  const Constants c = m->constants();
  const auto& b = m->grid().b;
  const double za = double(m->grid().zh.to_host()(1)), thv0 = double(m->grid().thv0.to_host()(1));
  for (int n = 0; n <= 14; ++n) {
    if (n > 0) m->step();
    const double t = m->mtime();
    const double sh = t < 40 ? 5*t : 200-220*(t-40)/960, lh = t < 40 ? 50+10*t : 450-440*(t-40)/960;
    INFO("time " << t);
    const auto ust = field2(*m, "ust"), th = field2(*m, "thflux"), qv = field2(*m, "qvflux"), wspd = field2(*m, "wspd"), psim = field2(*m, "psim"), mol = field2(*m, "mol");
    for (int j = 1; j <= b.nj; ++j)
      for (int i = 1; i <= b.ni; ++i) {
        REQUIRE(double(qv(i, j)) > 0.0);
        if (sh > 1.0) REQUIRE(double(c.cp)*double(th(i, j))*lh == Approx(double(c.xlv)*double(qv(i, j))*sh).epsilon(10*tight));
        // ust = k wspd/(ln(z/z0) - psi_m), z0 = 0.5 m, and the Obukhov length of these fluxes
        const double u = double(ust(i, j));
        REQUIRE(u == Approx(0.4*double(wspd(i, j))/(std::log(za/0.5)-double(psim(i, j)))).epsilon(1.0e-4));
        const double buoy = double(th(i, j))+double(c.repsm1)*thv0*double(qv(i, j));
        REQUIRE(double(mol(i, j)) == Approx(-u*u*u*thv0/(0.4*9.81*buoy)).epsilon(1.0e-3));
      }
  }
  REQUIRE(m->nonfinite().empty());
}

TEST_CASE("Friction velocity: a solution, in light wind and in stable air too", "[lba]") {
  const double za = 25, lnz = std::log(za/0.5);
  for (double wspd : {0.05, 0.5, 2.0, 10.0})
    for (double b : {-0.2, -0.025, -0.001, 0.0, 0.001, 0.1, 0.4}) {      // buoyancy flux (K m/s)
      INFO("wind " << wspd << " flux " << b);
      const double flux = 0.4*9.81/300*b;
      const double u = double(friction_velocity(Real(wspd), Real(lnz), Real(za), Real(flux)));
      auto wanted = [&](double x) { return wspd*0.4/(lnz-std::min(double(stability(Real(-za*flux/(x*x*x))).m), 0.99*lnz)); };
      const double least = b < 0 ? std::cbrt(-9.6*za*flux/lnz) : 0.0, neutral = 0.4*wspd/lnz;
      if (neutral < 1.5*least) REQUIRE(u == Approx(least).epsilon(1.0e-4));       // no solution
      else REQUIRE(u == Approx(wanted(u)).epsilon(1.0e-3));
      REQUIRE((b < 0 ? u >= 0.999*least : u >= 0.999*neutral));
      if (b < 0 && wspd < 1) REQUIRE(-b/u/0.4*(lnz+7.8*za*0.4*9.81/300*-b/(u*u*u)) < 30.0);   // air less surface temperature (K)
    }
}

TEST_CASE("Friction velocity in stable air: the solution on the turbulent branch", "[lba]") {
  Namelist nl = file_case(12, 12);
  nl.set("dtl", "8.0");
  auto m = start(nl, testing::decomp(12, 12));
  while (m->mtime() < 992.0) m->step();       // the sensible heat flux has just turned negative
  const auto ust = field2(*m, "ust"), th = field2(*m, "thflux");
  const auto& b = m->grid().b;
  for (int j = 1; j <= b.nj; ++j)
    for (int i = 1; i <= b.ni; ++i) REQUIRE((th(i, j) < 0.0_r && ust(i, j) > 1.0e-3_r && ust(i, j) < 2.0_r));
}

TEST_CASE("Nudging of the wind and theta brings the means to the profile", "[lba]") {
  Namelist nl = testing::lba_case(12, 12);
  nl.set("do_lsnudge_th", ".true.");
  auto m = start(nl, testing::decomp(12, 12));
  const auto& b = m->grid().b;
  m->dyn().begin_tendencies();
  const auto ten = [&](const FArray3& a, int k) {
    Real x = 0;
    Kokkos::parallel_reduce("value", Kokkos::RangePolicy<ExeSpace>(k, k + 1), KOKKOS_LAMBDA(int l, Real& s) { s += a(1, 1, l); }, x);
    return double(x);
  };
  const auto& t = m->ten();
  std::vector<double> before[3];
  for (int k = 1; k <= b.nk; ++k) { before[0].push_back(ten(t.uten1, k)); before[1].push_back(ten(t.vten1, k)); before[2].push_back(ten(t.thten1, k)); }
  Nudging nudge;
  nudge.initialize(*m);
  nudge.add_tendencies(*m);
  const auto& p = m->config().nudging;
  const auto& mean = m->dyn().means();
  const auto zh = m->grid().zh.to_host();
  const FArray3 after[3] = {t.uten1, t.vten1, t.thten1};
  const std::vector<Real>* now[3] = {&mean.u_host, &mean.v_host, &mean.th_host};
  const std::vector<Real>* target[3] = {&p.u, &p.v, &p.th};
  for (int k = 1; k <= b.nk; ++k)
    for (int q = 0; q < 3; ++q) {
      INFO("level " << k << " quantity " << q);
      std::size_t up = 1;
      while (up + 1 < p.z.size() && p.z[up] < zh(k)) ++up;
      const auto& y = *target[q];
      const double w = double(zh(k)-p.z[up - 1])/double(p.z[up]-p.z[up - 1]), aim = (1-w)*double(y[up - 1])+w*double(y[up]);
      const std::size_t l = std::size_t(k - 1);
      REQUIRE(ten(after[q], k)-before[q][l] == Approx(-(double((*now[q])[l])-aim)/3600.0).margin(600*tight/3600.0));
    }
}

TEST_CASE("LBA: the same on any number of ranks, restart is exact", "[lba]") {
  same_on_any_ranks_and_after_restart(testing::lba_case(12, 12), "lba_tests");
}
TEST_CASE("Fluxes from a file: the same on any number of ranks, restart is exact", "[lba]") {
  same_on_any_ranks_and_after_restart(file_case(12, 12), "lba_file_tests");
}

TEST_CASE("Radiative heating from a file", "[lba]") {
  // tests/share/shells/radheat_tv.dat: times 0, 40 and 1000 s; -z*1e-9 K/s, then twice that, then zero
  const auto with = [](Namelist nl) { nl.set("do_radheat_tv", ".true."); nl.set("timax", "900.0"); return nl; };
  const Namelist nl = with(testing::lba_case(12, 12));
  auto m = start(nl, testing::decomp(12, 12));
  const auto zh = m->grid().zh.to_host(), pi0 = m->grid().pi0.to_host();
  for (int n = 0; n <= 12; ++n) {                       // dt = 4 s
    const double t = m->mtime(), f = t < 40 ? 1+t/40 : 2-2*(t-40)/960;
    m->step();                                        // the forcing is that of the start of the step
    const auto x = m->forcing().thfrc.to_host();
    INFO("time " << t);
    for (int k = 1; k <= m->config().nz; ++k) REQUIRE(double(x(k)) == Approx(-f*1.0e-9*double(zh(k))/double(pi0(k))).epsilon(10*tight));
  }
  REQUIRE(m->nonfinite().empty());
  {
    // what a step adds to the tendency of theta: the profile, once
    auto one = start(nl, testing::decomp(12, 12));
    one->dyn().begin_tendencies();
    const auto thten = one->ten().thten1;
    const auto ten = [&](int k) {
      Real x = 0;
      Kokkos::parallel_reduce(Kokkos::RangePolicy<ExeSpace>(k, k + 1), KOKKOS_LAMBDA(int l, Real& s) { s += thten(1, 1, l); }, x);
      return double(x);
    };
    std::vector<double> before;
    for (int k = 1; k <= one->config().nz; ++k) before.push_back(ten(k));
    LargeScaleForcing().add_tendencies(*one);
    for (int k = 1; k <= one->config().nz; ++k) {
      INFO("level " << k);
      REQUIRE(ten(k)-before[std::size_t(k - 1)] == Approx(-1.0e-9*double(zh(k))/double(pi0(k))).epsilon(10*tight).margin(1.0e-12));
    }
  }
  // without LBA's own forcing the process that adds it is there too
  auto file = start(with(file_case(12, 12)), testing::decomp(12, 12)), plain = start(file_case(12, 12), testing::decomp(12, 12));
  file->step(); plain->step();
  REQUIRE(file->checksum() != plain->checksum());

  Namelist bad = nl;
  bad.set("radopt", "2");
  REQUIRE_THROWS(Config::from_namelist(bad));
  bad = nl; bad.set("timax", "2000.0");              // the file ends at 1000 s
  REQUIRE_THROWS(start(bad, testing::decomp(12, 12)));
  same_on_any_ranks_and_after_restart(nl, "lba_heat_tests");
}
