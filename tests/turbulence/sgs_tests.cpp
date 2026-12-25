// Properties of the surface layer and the sub-grid scheme that need no
// reference data. Agreement with the Fortran is checked on Perlmutter with
// tests/validation/cm1k_validate.

#include <catch2/catch.hpp>

#include "cm1k_isentropic.hpp"
#include "surface/cm1k_surface.hpp"
#include "turbulence/cm1k_sgs.hpp"

#include <algorithm>
#include <filesystem>

using namespace cm1k;
using testing::isentropic;

namespace {

// dry_case with the sub-grid scheme over water
Namelist les_case(int nx, int ny, int nz) {
  Namelist nl = testing::dry_case(nx, ny, nz);
  const char* kv[][2] = {
    {"cm1setup", "1"}, {"sgsmodel", "1"}, {"tconfig", "1"}, {"ramp_sgs", "0"}, {"ramp_time", "1800.0"}, {"doimpl", "1"},
    {"bcturbs", "1"}, {"horizturb", "0"}, {"bbc", "3"}, {"sfcmodel", "1"}, {"isfcflx", "1"}, {"cecd", "3"},
    {"set_flx", "0"}, {"set_znt", "0"}, {"set_ust", "0"}, {"cnstcd", "0.001"}, {"cnstce", "0.001"},
    {"cnst_shflx", "0.008"}, {"cnst_lhflx", "5.2e-5"}, {"cnst_znt", "2.0e-4"}, {"cnst_ust", "0.28"}, {"isftcflx", "0"},
    {"tsk0", "303.0"}, {"initsfc", "1"}, {"oceanmodel", "1"}, {"lu0", "16"}, {"pertflx", "0"}, {"xland0", "2.0"}};
  for (const auto& x : kv) nl.set(x[0], x[1]);
  return nl;
}

// Domain sum of rho times a tendency, and of flux*rf(1)*rdz with a 2-d flux.
double column_sum(Model& m, const FArray3& ten) {
  const auto& b = m.grid().b;
  const auto rho = m.state().rho;
  double s = 0;
  Kokkos::parallel_reduce(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k, double& x) {
    x += double(rho(i, j, k)) * double(ten(i, j, k));
  }, s);
#ifdef CM1K_HAVE_MPI
  MPI_Allreduce(MPI_IN_PLACE, &s, 1, MPI_DOUBLE, MPI_SUM, m.decomp().comm);
#endif
  return s;
}
double flux_sum(Model& m, const FArray2& flux) {
  const auto& b = m.grid().b;
  const auto rf = m.state().rf;
  const double rdz = m.grid().rdz;
  double s = 0;
  Kokkos::parallel_reduce(box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j, double& x) {
    x += double(flux(i, j)) * double(rf(i, j, 1)) * rdz;
  }, s);
#ifdef CM1K_HAVE_MPI
  MPI_Allreduce(MPI_IN_PLACE, &s, 1, MPI_DOUBLE, MPI_SUM, m.decomp().comm);
#endif
  return s;
}

void run_options(Namelist& nl, int option) {
  nl.set("sfcmodel", option & 1 ? "3" : "1");
  nl.set("tconfig", option & 2 ? "2" : "1");
  if (option & 4) { nl.set("imove", "1"); nl.set("umove", "-9.9"); nl.set("vmove", "3.2"); }
  if (option & 8) nl.set("sgsmodel", "2");
  if (option & 16) for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"smag_cs", "0.23"}, {"smag_wall", "1"}, {"idiss", "1"}, {"ramp_sgs", "1"}}) nl.set(k, v);
  if (option & 32) for (const char* k : {"sfcmodel", "isfcflx", "oceanmodel"}) nl.set(k, "0");     // free slip
  if (option & 32) nl.set("bbc", "1");
}

} // namespace

TEST_CASE("Diffusion moves heat and vapour without creating any; the surface adds its flux", "[sgs]") {
  const int option = GENERATE(0, 1, 2, 3, 8, 11);
  CAPTURE(option);
  Namelist nl = les_case(16, 18, 16);
  run_options(nl, option);
  const Config c = Config::from_namelist(nl);
  Model m(c, testing::decomp(c.nx, c.ny));
  isentropic(m, 5.0, 2.0, 1.0, false);
  m.add(std::make_unique<Surface>());
  auto owned = std::make_unique<Sgs>();
  Sgs* sgs = owned.get();
  m.add(std::move(owned));
  m.add(std::make_unique<PositiveVapor>());
  for (int n = 0; n < 5; ++n) m.step();

  if (c.use_tke()) m.state().tkea.fill(0.5_r);          // strong mixing everywhere
  sgs->diagnose(m);
  m.ten().thten1.fill(0.0_r);
  Kokkos::deep_copy(m.ten().qten.view(), 0.0_r);
  sgs->add_tendencies(m);
  const double tol = sizeof(Real) == 4 ? 2.0e-3 : 1.0e-10;
  const double heat = flux_sum(m, m.fields().f2.at("thflux")), vapour = flux_sum(m, m.fields().f2.at("qvflux"));
  REQUIRE(heat > 0.0);                 // water at 303 K under dry air at 300 K
  REQUIRE(vapour > 0.0);
  REQUIRE(column_sum(m, m.ten().thten1) == Approx(heat).epsilon(tol));
  REQUIRE(column_sum(m, species(m.ten().qten, c.nqv)) == Approx(vapour).epsilon(tol));
}

TEST_CASE("A run with surface layer and sub-grid turbulence does not depend on ranks", "[sgs]") {
  const int option = GENERATE(0, 3, 5, 8, 15, 26, 42);
  CAPTURE(option);
  Namelist nl = les_case(16, 18, 16);
  run_options(nl, option);
  const Config c = Config::from_namelist(nl);
  const Decomp d = testing::decomp(c.nx, c.ny);
  Model m(c, d), one(c, Decomp::serial(c.nx, c.ny));
  for (Model* x : {&m, &one}) {
    isentropic(*x, 5.0, 2.0, 1.0);
    for (int n = 0; n < 10; ++n) x->step();
  }
  REQUIRE(m.fields().f3.count("tkea") == size_t(c.use_tke()));
  if (c.use_tke()) REQUIRE(testing::maxabs(m, m.state().tkea, 0.0) > 1.0e-4);
  const int io = d.myi1 - 1, jo = d.myj1 - 1;
  const auto& b = m.grid().b;
  for (const char* name : {"ua", "va", "wa", "tha", "qa_qv", "tkea", "kmh", "kmv", "khh", "khv"}) {
    if (!m.fields().f3.count(name)) continue;       // no TKE with sgsmodel = 2
    const auto x = m.fields().f3.at(name).a, y = one.fields().f3.at(name).a;
    long bad = 0;
    Kokkos::parallel_reduce(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k, long& n) {
      n += x(i, j, k) != y(i + io, j + jo, k);
    }, bad);
    INFO(name);
    REQUIRE(bad == 0);
  }
}

TEST_CASE("A restart continues with the same bits", "[sgs]") {
  // both surface schemes start from their previous roughness length
  const int option = GENERATE(0, 3, 5, 8, 15, 26, 42);
  CAPTURE(option);
  Namelist nl = les_case(16, 18, 16);
  run_options(nl, option);
  const Config c = Config::from_namelist(nl);
  const Decomp d = testing::decomp(c.nx, c.ny);
  Model m(c, d);
  isentropic(m, 12.0, 2.0, 1.0);
  const std::string dir = "sgs_tests_dump_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs);
  for (int n = 1; n <= 10; ++n) {
    m.step();
    if (n == 5) m.write_dump(dir);
  }
  auto barrier = [&] {
#ifdef CM1K_HAVE_MPI
    if (d.numprocs > 1) MPI_Barrier(d.comm);
#endif
  };
  barrier();
  Model again(c, d);
  again.add_default_processes();
  again.load_dump(dir, 5);
  for (int n = 6; n <= 10; ++n) again.step();
  REQUIRE(again.checksum() == m.checksum());
  barrier();
  if (d.myid == 0) std::filesystem::remove_all(dir);
  barrier();
}

TEST_CASE("The surface moves with the grid", "[sgs]") {
  // the ground-fixed pattern s(x) appears as s(x + umove*t), in one or several sub-steps
  const int nsub = GENERATE(1, 3);
  CAPTURE(nsub);
  Namelist nl = les_case(32, 16, 12);
  run_options(nl, 1);
  Config c = Config::from_namelist(nl);
  const double cells = 0.25*nsub;                      // per step in y, three times that in x
  nl.set("imove", "1");
  nl.set("umove", std::to_string(-3*cells*double(c.dx)/double(c.dtl)));
  nl.set("vmove", std::to_string(cells*double(c.dy)/double(c.dtl)));
  c = Config::from_namelist(nl);
  Model m(c, testing::decomp(c.nx, c.ny));
  isentropic(m, 5.0, 0.0, 0.0, false);
  auto owned = std::make_unique<Surface>();
  Surface* sfc = owned.get();
  m.add(std::move(owned));
  m.add(std::make_unique<Sgs>());
  m.add(std::make_unique<PositiveVapor>());
  const auto znt = sfc->fields().znt, ust = sfc->fields().ust;
  const int i0 = m.decomp().myi1 - 1, j0 = m.decomp().myj1 - 1, nx = c.nx, ny = c.ny;
  const auto& b = m.grid().b;
  const double two_pi = 6.283185307179586;
  auto error = [&](double ci, double cj, bool set) {  // pattern shifted by (ci, cj) cells
    double worst = 0;
    Kokkos::parallel_reduce(box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j, double& e) {
      const double x = 1.0 + 0.5*Kokkos::sin(two_pi*(i + i0 + ci)/nx)*Kokkos::cos(two_pi*(j + j0 + cj)/ny);
      if (set) { znt(i, j) = Real(x); ust(i, j) = Real(x); }
      e = Kokkos::fmax(e, Kokkos::fmax(Kokkos::fabs(znt(i, j) - x), Kokkos::fabs(ust(i, j) - x)));
    }, Kokkos::Max<double>(worst));
    return allreduce_max(m.decomp(), worst);
  };
  error(0, 0, true);
  const int steps = 8;
  for (int n = 0; n < steps; ++n) sfc->translate(m);
  const double ci = -3*cells*steps, cj = cells*steps;
  REQUIRE(error(ci, cj, false) < 0.02);
  REQUIRE(error(-ci, cj, false) > 0.2);
  REQUIRE(error(ci, -cj, false) > 0.2);
}

TEST_CASE("The sea-surface temperature of Sandu and Stevens (2011)", "[sst]") {
#ifndef CM1K_DOUBLE_PRECISION
  // ss11_sst of sfcphys.F with gfortran
  const std::pair<Real, std::uint32_t> ref[] = {{0.0f, 0x4392E000u}, {21600.0f, 0x4393147Bu}, {21603.5f, 0x4393147Du}, {100000.0f, 0x4393F3ADu},
                                                {259200.0f, 0x439595C3u}, {300000.0f, 0x4395C3D7u}};
  for (const auto& [t, bits] : ref) { INFO(t); REQUIRE(Kokkos::bit_cast<std::uint32_t>(ss11_sst(t)) == bits); }
#else
  REQUIRE(ss11_sst(0.0) == 293.75);
  REQUIRE(ss11_sst(100000.0) == Approx(295.903704));
  REQUIRE(ss11_sst(300000.0) == Approx(299.53));
#endif
}

TEST_CASE("No surface fluxes with isfcflx = 0", "[sgs]") {
  Namelist nl = les_case(16, 16, 12);
  nl.set("isfcflx", "0");
  const Config c = Config::from_namelist(nl);
  Model m(c, testing::decomp(c.nx, c.ny));
  isentropic(m, 5.0, 0.0, 0.0);
  for (int n = 0; n < 5; ++n) m.step();
  REQUIRE(testing::maxabs(m, species(m.state().qa, c.nqv), 0.0) == 0.0);
}

TEST_CASE("sfc_z0h: the roughness length for heat and moisture", "[sfc_z0h]") {
  sfclayrev::Tables tables;
  tables.build();
  // warm water below air at 7.5 m, 10 m/s; the friction velocity settles in a few calls
  auto call = [&](Real z0h, Real tsk) {
    sfclayrev::Params p{};
    p.cp = 1005.7_r; p.g = 9.81_r; p.rovcp = 287.04_r/1005.7_r; p.ep1 = 461.5_r/287.04_r-1.0_r; p.ep2 = 287.04_r/461.5_r;
    p.karman = phys::karman; p.p1000mb = 100000.0_r; p.set_znt = true; p.z0h = z0h;
    const sfclayrev::Input a{-1.0_r, -10.0_r, 290.0_r, 0.0102_r, 102810.0_r, 15.0_r, 102900.0_r, tsk, 1.23_r};
    const Kokkos::View<Real[4], Device> r("r");
    Kokkos::parallel_for("column", Kokkos::RangePolicy<Device::execution_space>(0, 1), KOKKOS_LAMBDA(int) {
      Real znt = 2.0e-4_r, ust = 0.3_r, mol = 0.0_r;
      sfclayrev::Output o{};
      for (int n = 0; n < 30; ++n) o = sfclayrev::column(tables, p, a, znt, ust, mol);
      r(0) = o.qfx; r(1) = o.fh+o.psih; r(2) = ust; r(3) = o.fm+o.psim;
    });
    return Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), r);
  };
  for (Real tsk : {293.0_r, 290.5_r}) {
    const auto own = call(0.0_r, tsk), same = call(2.0e-4_r, tsk), tenth = call(2.0e-5_r, tsk);
    // with the same length for all, the logarithm of the heat flux is that of the stress
    REQUIRE(same(1) == same(3));
    REQUIRE(double(tenth(1)) == Approx(std::log((7.5+2.0e-5)/2.0e-5)).epsilon(1.0e-5));
    REQUIRE(own(2) == same(2));                 // the friction velocity does not know it
    // van der Dussen et al. (2013): a tenth of the length takes 10 to 15% off the latent heat flux; one call at fixed air takes a little more
    REQUIRE(double(tenth(0)/same(0)) > 0.78); REQUIRE(double(tenth(0)/same(0)) < 0.88);
    REQUIRE(own(0) < 0.9_r*same(0));
  }
  Namelist nl = les_case(16, 16, 12);
  nl.set("sfcmodel", "3");
  REQUIRE(Config::from_namelist(nl).surface.z0h == 0.0_r);
  nl.set("sfc_z0h", "2.0e-4");
  REQUIRE(Config::from_namelist(nl).surface.z0h == 2.0e-4_r);
  nl.set("sfcmodel", "1");
  REQUIRE_THROWS(Config::from_namelist(nl));
  nl.set("sfcmodel", "3"); nl.set("sfc_z0h", "-1.0");
  REQUIRE_THROWS(Config::from_namelist(nl));
}

TEST_CASE("Options that are not ported are refused", "[sgs]") {
  const char* bad[][2] = {{"tconfig", "3"}, {"doimpl", "0"}, {"sfcmodel", "2"}, {"xland0", "1.0"}, {"oceanmodel", "2"},
                          {"cecd", "4"}, {"testcase", "13"}, {"sgsmodel", "0"}, {"sgsmodel", "3"}, {"horizturb", "1"},
                          {"do_adapt_move", ".true."}};
  REQUIRE_NOTHROW(Config::from_namelist(les_case(16, 16, 12)));
  for (const auto& x : bad) {
    Namelist nl = les_case(16, 16, 12);
    nl.set(x[0], x[1]);
    INFO(x[0] << " = " << x[1]);
    REQUIRE_THROWS(Config::from_namelist(nl));
  }
  Namelist nl = les_case(16, 16, 12);
  nl.set("sgsmodel", "2");
  REQUIRE_NOTHROW(Config::from_namelist(nl));
  nl.set("tke_shear", "1");                         // there is no TKE to produce
  REQUIRE_THROWS(Config::from_namelist(nl));
}

TEST_CASE("smag_cs and smag_wall", "[smagorinsky]") {
  Namelist nl = les_case(16, 16, 12);
  for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"smag_cs", "0.23"}, {"smag_wall", "1"}}) {
    nl.set("sgsmodel", "1");
    nl.set(k, v);
    REQUIRE_THROWS(Config::from_namelist(nl));       // no use without the Smagorinsky scheme
    nl.set("sgsmodel", "2");
    REQUIRE_NOTHROW(Config::from_namelist(nl));
    nl.set(k, "0");
  }
  for (const char* v : {"-0.1", "1.0e-15", "1.1"}) {
    nl.set("smag_cs", v);
    REQUIRE_THROWS(Config::from_namelist(nl));
  }
}

// d[n][m]: the derivative of velocity n in direction m. Not std::array, whose operator[] is a host function for nvcc.
struct Gradient { Real d[3][3]; };

TEST_CASE("Smagorinsky: the viscosity of uniform velocity and temperature gradients", "[smagorinsky]") {
  const bool two_lengths = GENERATE(false, true), wdiff = GENERATE(false, true), wall = GENERATE(false, true);
  const double cs = GENERATE(0.0, 0.23);
  CAPTURE(two_lengths, wdiff, wall, cs);
  Namelist nl = les_case(16, 18, 16);
  nl.set("sgsmodel", "2");
  nl.set("tconfig", two_lengths ? "2" : "1");
  nl.set("fix_wdiff", wdiff ? "1" : "0");
  nl.set("smag_wall", wall ? "1" : "0");
  nl.set("smag_cs", std::to_string(cs));
  const Config c = Config::from_namelist(nl);
  Model m(c, testing::decomp(c.nx, c.ny));
  isentropic(m, 0.0, 0.0, 0.0, false);
  m.add(std::make_unique<Surface>());
  auto owned = std::make_unique<Sgs>(true);
  Sgs* sgs = owned.get();
  m.add(std::move(owned));
  m.add(std::make_unique<PositiveVapor>());
  m.step();
  const auto& s = m.state();
  const auto& b = m.grid().b;
  // sqrt(0.1/pi) = 0.1784
  const double cs2 = cs > 0 ? cs*cs : 0.1/3.141592653589793, dz = c.dz, dh = std::sqrt(double(c.dx)*c.dy), pr = 3.0;
  const double len = two_lengths ? dz : std::cbrt(double(c.dx)*c.dy*dz);

  const Gradient shear = {{{0, 0.01_r, 0.02_r}, {0, 0, 0}, {0, 0, 0}}};
  const Gradient all = {{{0.011_r, 0.007_r, 0.02_r}, {-0.002_r, -0.006_r, 0.013_r}, {0.005_r, -0.003_r, 0.009_r}}};
  for (const Gradient& g : {shear, all}) for (const double n2 : {0.0, 5.0e-5, -2.0e-4, 1.0e-2}) {   // neutral, stable, unstable, too stable for mixing
    const Gradient a = g;
    CAPTURE(a.d[1][1], n2);
    const Real dx = c.dx, dy = c.dy, dzr = c.dz, th = Real(300.0*n2/double(m.constants().g));
    const auto qa = s.qa;
    s.ppi.fill(0.0_r);
    Kokkos::deep_copy(qa.view(), 0.0_r);
    Kokkos::parallel_for("gradients", box3(b.ib, b.ie, b.jb, b.je, b.kb, b.ke), KOKKOS_LAMBDA(int i, int j, int k) {
      const Real x = dx*Real(i), y = dy*Real(j), z = dzr*Real(k), h = 0.5_r;
      s.ua(i, j, k) = a.d[0][0]*(x-h*dx)+a.d[0][1]*y+a.d[0][2]*z;
      s.va(i, j, k) = a.d[1][0]*x+a.d[1][1]*(y-h*dy)+a.d[1][2]*z;
      s.wa(i, j, k) = a.d[2][0]*x+a.d[2][1]*y+a.d[2][2]*(z-h*dzr);
      s.tha(i, j, k) = th*z;
    });
    sgs->diagnose(m);
    auto sq = [](double x) { return x*x; };
    const double s33 = 2*sq(a.d[2][2]), v = sq(a.d[0][2]+a.d[2][0])+sq(a.d[1][2]+a.d[2][1])+(wdiff ? s33 : 0.0);
    const double h = 2*(sq(a.d[0][0])+sq(a.d[1][1]))+sq(a.d[0][1]+a.d[1][0])+(wdiff ? 0.0 : s33);
    const auto kmv = sgs->fields().kmv.to_host(), kmh = sgs->fields().kmh.to_host(), khv = sgs->fields().khv.to_host(), khh = sgs->fields().khh.to_host();
    const auto eps = sgs->fields().dissten.to_host(), pro = sgs->fields().epst.to_host();
    for (int k : {3, 4, b.nk/2}) for (int j : {3, b.nj - 2}) for (int i : {3, b.ni - 2}) {
      const double kz = double(phys::karman)*dz*(k - 1), t = 1+double(th)*dz*(k - 0.5)/300;
      const double nm = n2/t;                                          // N2 = g d(ln theta)/dz
      const double kv = std::sqrt(std::max((two_lengths ? v : v+h)-3*nm, 1.0e-10))/(1/(cs2*len*len)+(wall ? 1/(kz*kz) : 0.0));
      const double kh = two_lengths ? cs2*dh*dh*std::sqrt(h) : kv;
      REQUIRE(double(kmv(i, j, k)) == Approx(kv).epsilon(5.0e-3));     // the density is interpolated
      REQUIRE(double(kmh(i, j, k)) == Approx(kh).epsilon(5.0e-3));
      REQUIRE(double(khv(i, j, k)) == Approx(pr*kv).epsilon(5.0e-3));
      REQUIRE(double(khh(i, j, k)) == Approx(pr*kh).epsilon(5.0e-3));
      // neutral: production = dissipation, away from the viscosity of the surface
      if (n2 == 0.0 && k > 3) REQUIRE(double(eps(i, j, k)) == Approx(double(pro(i, j, k))).epsilon(1.0e-2));
    }
  }
}
