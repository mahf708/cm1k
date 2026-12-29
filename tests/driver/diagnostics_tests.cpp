// What cm1k computes besides the solution: budgets, running extremes, the check
// for NaN, reflectivity, CAPE; and the options that correct faults of CM1.

#include <catch2/catch.hpp>

#include "cm1k_testing.hpp"
#include "driver/cm1k_budget.hpp"
#include "driver/cm1k_model.hpp"
#include "init/cm1k_init.hpp"
#include "io/cm1k_cape.hpp"
#include "io/cm1k_output.hpp"
#include "microphysics/cm1k_reflectivity.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>

using namespace cm1k;

namespace {
struct UseData { UseData() { setenv("CM1K_RRTMG_DATA_DIR", CM1K_RRTMG_TEST_DATA_DIR, 1); } } use_data;

// All physics on a moving grid; rain near the ground from the start
Namelist wet() {
  Namelist nl = testing::rico_case(18, 16);
  for (const char* kv : {"sfcmodel=3", "tconfig=2", "imove=1", "umove=-6.0", "vmove=-3.8", "irdamp=1", "rdalpha=0.0033", "zd=2500.0"}) {
    const std::string s = kv;
    nl.set(s.substr(0, s.find('=')), s.substr(s.find('=') + 1));
  }
  return nl;
}
// In a column of 10 levels with `low` up to level 5 and `high` above: the level
// above which nothing has melted, and dBZ of `low` at level k, dry and with the
// melting. On the device, where the scheme's table is.
std::array<double, 3> reflectivity(const morrison::Reflectivity& z, const morrison::Reflectivity::Point& low, const morrison::Reflectivity::Point& high, int k) {
  const Kokkos::View<double[3], Device> r("reflectivity");
  Kokkos::parallel_for("reflectivity", Kokkos::RangePolicy<ExeSpace>(0, 1), KOKKOS_LAMBDA(int) {
    const auto ref = z.melting_level(10, [&](int level) { return level <= 5 ? low : high; });
    r(0) = ref.k0; r(1) = z.dbz(low, k, {}); r(2) = z.dbz(low, k, ref);
  });
  const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, r);
  return {h(0), h(1), h(2)};
}
double sum_all(const Decomp& d, double x) {
#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) MPI_Allreduce(MPI_IN_PLACE, &x, 1, MPI_DOUBLE, MPI_SUM, d.comm);
#endif
  (void)d;
  return x;
}
// Water (kg per m2) that is missing in columns with less than nothing of a
// species, which the advection can leave behind. The microphysics sets negative
// values to 0 and scales the rest of the column, so it makes up for the others.
struct Negative : Process {
  explicit Negative(double& s) : sum(s) {}
  std::string name() const override { return "negative"; }
  void adjust(Model& m) override {
    const auto q = m.state().q3d;
    const auto rho = m.state().rho;
    const int nk = m.config().nz;
    double s = 0;
    Kokkos::parallel_reduce("negative", box3(1, m.grid().b.ni, 1, m.grid().b.nj, 1, morrison::nqg), KOKKOS_LAMBDA(int i, int j, int n, double& t) {
      double column = 0;
      for (int k = 1; k <= nk; ++k) column += double(rho(i, j, k))*double(q(i, j, k, n));
      t += Kokkos::fmin(column, 0.0);
    }, s);
    sum += sum_all(m.decomp(), s)*double(m.config().dz)/(double(m.config().nx)*m.config().ny);
  }
  double& sum;
};
std::unique_ptr<Model> start(const Namelist& nl, const Decomp& d, bool rain = true, double* negative = nullptr) {
  const Config c = Config::from_namelist(nl);
  auto m = std::make_unique<Model>(c, d);
  if (negative) m->add(std::make_unique<Negative>(*negative));
  initialize_case(*m, InitConfig::from_namelist(nl, c));
  m->add_default_processes();
  if (!rain) return m;
  const auto qa = m->state().qa, q3d = m->state().q3d;
  const int nqr = c.nql2, nqc = c.nqc, i0 = d.myi1 - 1;
  Kokkos::parallel_for(box3(m->grid().b.ib, m->grid().b.ie, m->grid().b.jb, m->grid().b.je, 1, 12), KOKKOS_LAMBDA(int i, int j, int k) {
    const int ig = (i + i0 + 17) % 18;
    if (ig < 9) qa(i, j, k, nqr) = 1.0e-3_r;
    if (ig > 5 && k > 6) qa(i, j, k, nqc) = 5.0e-4_r;
    q3d(i, j, k, nqr) = qa(i, j, k, nqr); q3d(i, j, k, nqc) = qa(i, j, k, nqc);
  });
  m->dyn().refresh_levels();
  return m;
}
// 4 K, at the pressure it finds
void warm_bubble(Model& m) {
  const auto tha = m.state().tha, rho = m.state().rho;
  const auto th0 = m.grid().th0;
  const auto& b = m.grid().b;
  const int i0 = m.decomp().myi1 - 1, j0 = m.decomp().myj1 - 1;
  Kokkos::parallel_for(box3(1, b.ni, 1, b.nj, 5, 20), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real x = Real(i + i0 - 9)/5.0_r, y = Real(j + j0 - 8)/5.0_r, z = Real(k - 12)/7.0_r, r = x*x+y*y+z*z;
    if (r >= 1.0_r) return;
    const Real old = th0(k)+tha(i, j, k), more = 4.0_r*(1.0_r-r);
    tha(i, j, k) = tha(i, j, k)+more;
    rho(i, j, k) = rho(i, j, k)*(old/(old+more));
  });
  m.dyn().initialize(true);
}
// domain means per m2 of water and by level of theta
double water(const Model& m) {
  const auto rho = m.state().rho.to_host();
  const auto qa = m.state().qa.to_host();
  const auto rmh = m.grid().rmh.to_host();
  const auto& c = m.config();
  const auto& b = m.grid().b;
  double s = 0;
  for (int k = 1; k <= b.nk; ++k) for (int j = 1; j <= b.nj; ++j) for (int i = 1; i <= b.ni; ++i) {
    double q = qa(i, j, k, c.nqv);
    for (int n = c.nql1; n <= c.nql2; ++n) q += qa(i, j, k, n);
    for (int n = c.nqs1; n <= c.nqs2; ++n) q += qa(i, j, k, n);
    s += double(rho(i, j, k)) * double(rmh(k)) * double(c.dz) * q;
  }
  return sum_all(m.decomp(), s) / (double(c.nx) * c.ny);
}
double level_mean(const Model& m, const FArray3& field, int k) {
  const auto a = field.to_host();
  double s = 0;
  for (int j = 1; j <= m.grid().b.nj; ++j) for (int i = 1; i <= m.grid().b.ni; ++i) s += a(i, j, k);
  return sum_all(m.decomp(), s) / (double(m.config().nx) * m.config().ny);
}
const Series& find(const SeriesList& l, const std::string& name) {
  for (const auto& s : l) if (s.name == name) return s;
  throw std::runtime_error("no " + name);
}
} // namespace

TEST_CASE("fix_water_mass: the dynamics makes no water", "[budget]") {
  Namelist nl = wet();
  nl.set("budgets", "1");
  const Decomp d = testing::decomp(18, 16);
  const auto still = [&](const Decomp& on) {     // without RICO's subsidence, and with a warm bubble that moves dry and moist air
    auto x = start(nl, on);
    x->forcing().wprof.fill(0.0_r);
    warm_bubble(*x);
    return x;
  };
  auto stock = still(d);
  nl.set("fix_water_mass", "1");
  auto m = still(d), one = still(Decomp::serial(18, 16));
  // so short a run makes a tenth of what it takes to act: the account starts near the limit
  const double owed = -0.9e-5*water(*m);
  for (Model* x : {m.get(), one.get()}) x->dyn().set_water_account(owed, 0.0);
  const int nsteps = 40, half = 3;
  const std::string file = "water_" + std::to_string(d.numprocs) + ".nc";
  std::uint64_t middle = 0;
  double least = 0, kept = 0, removed = 0;
  for (int n = 1; n <= nsteps; ++n) {
    const double before = m->dyn().water_removed();
    stock->step(); m->step(); one->step();
    if (m->dyn().water_removed() == before) least = std::max(least, std::fabs(m->dyn().water_made()));
    if (n == half) { m->write_restart(file); middle = m->checksum(); kept = m->dyn().water_made(); removed = m->dyn().water_removed(); }
  }
  const double w = water(*m);
  const double made = stock->budget()->total(Budget::Dyn, Budget::Water), left = m->budget()->total(Budget::Dyn, Budget::Water);
  CAPTURE(w, made, left, m->dyn().water_made(), m->dyn().water_removed(), kept, removed);
  REQUIRE(m->dyn().water_removed() != 0);
  REQUIRE(least <= 1.01e-5*w);                 // it waits until the factor is large enough for single precision
  REQUIRE(m->dyn().water_removed()+m->dyn().water_made() == Approx(owed+made).margin(0.05*std::fabs(made)));
  REQUIRE(removed == 0.0);                     // the run goes on from the restart file with a remainder, and acts later
  // the budget, which is computed apart from it, has what was made less what was taken out
  REQUIRE(left == Approx(m->dyn().water_made()-owed).margin(1e-10*w));
  REQUIRE(m->dyn().dry_mass()/m->dyn().mass1() == Approx(1.0).epsilon(1.0e-6));
  REQUIRE(m->checksum() == one->checksum());
  REQUIRE(m->dyn().water_made() == one->dyn().water_made());

  // the remainder is in the restart file
  auto again = start(nl, d, false);
  again->load_restart(file);
  REQUIRE(again->checksum() == middle);
  REQUIRE(again->dyn().water_made() == kept);
  for (int n = half; n < nsteps; ++n) again->step();
  REQUIRE(again->checksum() == m->checksum());
  REQUIRE(again->dyn().water_removed() == m->dyn().water_removed());
  MPI_Barrier(MPI_COMM_WORLD);
  if (d.myid == 0) std::remove(file.c_str());

  // an account of the other sign takes vapour out; its restart file is read on other ranks
  const double before = m->dyn().water_removed(), more = 3e-5*w;
  for (Model* x : {m.get(), one.get()}) { x->dyn().set_water_account(more, before); x->step(); }
  REQUIRE(m->dyn().water_removed()-before == Approx(more).epsilon(0.02));
  REQUIRE(std::fabs(m->dyn().water_made()) < 0.02*more);
  m->write_restart(file);
  auto other = start(nl, Decomp::serial(18, 16), false);
  other->load_restart(file);
  for (Model* x : {m.get(), other.get()}) for (int n = 0; n < 3; ++n) x->step();
  const auto many = m->restart_checksums();
  for (const auto& [name, sum] : other->restart_checksums()) {
    INFO(name);
    if (name.find("budget") == std::string::npos) CHECK(many.at(name) == sum);     // those are plain sums, whose last bits depend on the ranks
  }
  MPI_Barrier(MPI_COMM_WORLD);
  if (d.myid == 0) std::remove(file.c_str());

  // at each point the temperature and the dry density stay; of the pressure tendency kept for the next step, only the change follows
  const auto& s = m->state();
  const int nqv = m->config().nqv;
  const auto temperature = [&] {
    auto th = s.th3d.to_host(), pp = s.pp3d.to_host();
    const auto th0 = m->grid().th0.to_host(), pi0 = m->grid().pi0.to_host();
    std::vector<double> x;
    for (int k = 1; k <= m->config().nz; ++k) x.push_back((double(th0(k))+double(th(2, 2, k)))*(double(pi0(k))+double(pp(2, 2, k))));
    return x;
  };
  m->dyn().pressure_density();
  const auto t0 = temperature();
  const auto column = [&](const auto& a) {       // a copy: on the CPU to_host() may be the array itself
    const auto h = a.to_host();
    std::vector<double> x;
    for (int k = 1; k <= m->config().nz; ++k) x.push_back(h(2, 2, k));
    return x;
  };
  const auto rho0 = column(s.rho), pp0 = column(s.pp3d), hold0 = column(s.qpten), q0 = column(species(s.q3d, nqv));
  m->dyn().scale_vapour(0.995);
  m->dyn().pressure_density();
  const auto t1 = temperature();
  const auto rho1 = column(s.rho), pp1 = column(s.pp3d), hold1 = column(s.qpten), q1 = column(species(s.q3d, nqv));
  const double eps = std::numeric_limits<Real>::epsilon();
  REQUIRE(std::fabs(pp1[0]-pp0[0]) > 1e-5);
  for (std::size_t k = 0; k < t0.size(); ++k) {
    INFO("level " << k + 1);
    REQUIRE(t1[k] == Approx(t0[k]).epsilon(4*eps+1e-9));
    REQUIRE(rho1[k] == Approx(rho0[k]).epsilon(10*eps+1e-9));
    REQUIRE(q1[k] == Approx(0.995*q0[k]).epsilon(4*eps));
    REQUIRE(hold1[k]-hold0[k] == Approx(pp1[k]-pp0[k]).margin(4*eps*(0.1+std::fabs(hold0[k]))));
  }

  // what subsidence brings in would be taken for water that the dynamics makes
  REQUIRE_THROWS_WITH(start(nl, d)->step(), Catch::Contains("subsidence"));
  REQUIRE_THROWS_WITH(m->write_dump("dump"), Catch::Contains("restart file"));
}

TEST_CASE("Budgets add up to the change of the state and change nothing", "[budget]") {
  Namelist nl = wet();
  const Decomp d = testing::decomp(18, 16);
  auto plain = start(nl, d);
  for (const char* k : {"budgets", "output_sws", "output_svs", "output_sps", "output_srs", "output_sus", "output_shs", "output_fallvel", "output_radten", "output_radten_cldfra"}) nl.set(k, "1");
  nl.set("dodomaindiag", ".true.");
  nl.set("diagfrq", "60.0");
  double negative = 0;
  auto m = start(nl, d, true, &negative), one = start(nl, Decomp::serial(18, 16));
  double stock_negative = 0;                   // CM1's clipping alone (cm1-ucla before c07c3ce)
  nl.set("fix_clip_water", "0");
  auto stock = start(nl, d, true, &stock_negative);
  const double w0 = water(*m);
  const int nk = m->config().nz, nsteps = 8;
  std::vector<double> th0, qv0, u0;
  for (int k = 1; k <= nk; ++k) { th0.push_back(level_mean(*m, m->state().tha, k)); qv0.push_back(level_mean(*m, species(m->state().qa, m->config().nqv), k)); u0.push_back(level_mean(*m, m->state().ua, k)); }
  for (int n = 0; n < nsteps; ++n) { plain->step(); m->step(); one->step(); stock->step(); }
  REQUIRE(m->checksum() == plain->checksum());

  Budget* b = m->budget();
  REQUIRE(b != nullptr);
  const double w1 = water(*m), eps = std::numeric_limits<Real>::epsilon();
  const auto totals = b->totals(*m), profiles = b->profiles(*m, true);
  REQUIRE(find(totals, "wat_tot").v[0] == Approx(w1 - w0).margin(1e-13 * w0));
  // the microphysics takes the rain at the ground, its own conversions leave less than 1e-4 of the rain; negative
  // condensate is filled from the vapour, or, with fix_clip_water = 0, columns of it are filled with new water
  REQUIRE(negative < 0);
  REQUIRE(stock_negative < 0);
  REQUIRE(b->rain() > 1e-3);
  const auto made = [](Budget& x) { return x.total(Budget::Mp, Budget::Water) + x.rain(); };
  CAPTURE(made(*b), negative, made(*stock->budget()), stock_negative);
  REQUIRE(std::fabs(made(*b)) < 40 * eps * w0 + 1e-4 * b->rain());
  REQUIRE(std::fabs(made(*b)) < 0.1 * made(*stock->budget()));
  REQUIRE(std::fabs(made(*stock->budget()) + stock_negative) < 40 * eps * w0 + 1e-4 * b->rain());
  // evaporation from the sea, through the sub-grid scheme
  REQUIRE(b->total(Budget::Sgs, Budget::Water) > 0);
  REQUIRE(b->total(Budget::Rad, Budget::Water) == 0);
  REQUIRE(b->total(Budget::Rad, Budget::Energy) != 0);
  const double time = nsteps * 3.0;
  for (int k = 1; k <= nk; ++k) {
    const std::size_t n = std::size_t(k - 1);
    REQUIRE(find(profiles, "thb_tot").v[n] * time == Approx(level_mean(*m, m->state().tha, k) - th0[n]).margin(1e-12 * 300));
    REQUIRE(find(profiles, "qvb_tot").v[n] * time == Approx(level_mean(*m, species(m->state().qa, m->config().nqv), k) - qv0[n]).margin(1e-13));
    REQUIRE(find(profiles, "ub_tot").v[n] * time == Approx(level_mean(*m, m->state().ua, k) - u0[n]).margin(1e-12));
    REQUIRE(find(profiles, "ub_rad").v[n] == 0);
  }
  // the same on one rank, but for the order of the sums
  const auto p1 = one->budget()->profiles(*one, true);
  REQUIRE(p1.size() == profiles.size());
  for (std::size_t s = 0; s < p1.size(); ++s) {
    double most = 0;
    for (double x : p1[s].v) most = std::fmax(most, std::fabs(x));
    const double scale = p1[s].name.compare(0, 2, "th") == 0 ? 10.0 : 1.0;
    INFO(p1[s].name);
    for (std::size_t k = 0; k < p1[s].v.size(); ++k) REQUIRE(std::fabs(p1[s].v[k] - profiles[s].v[k]) <= 1e-12 * (most + scale));
  }
  // an output starts the next mean
  b->profiles(*m);
  REQUIRE(find(b->profiles(*m), "thb_tot").v[0] == Approx(double(missing_value)));
  REQUIRE(find(b->totals(*m), "wat_tot").v[0] == Approx(w1 - w0).margin(1e-13 * w0));
}

TEST_CASE("Running extremes are those of every step", "[swaths]") {
  Namelist nl = wet();
  for (const char* k : {"output_sws", "output_sps", "output_srs"}) nl.set(k, "1");
  nl.set("imove", "0"); nl.set("umove", "0.0"); nl.set("vmove", "0.0");
  const Decomp d = testing::decomp(18, 16);
  auto m = start(nl, d);
  const int ni = d.ni, nj = d.nj;
  std::vector<double> wind(std::size_t(ni * nj), 0.0), p(wind.size(), 2e5), qr(wind.size(), 0.0);
  const auto prs0 = m->grid().prs0.to_host();
  for (int n = 0; n < 5; ++n) {
    m->step();
    const auto ua = m->state().ua.to_host(), va = m->state().va.to_host(), prs = m->state().prs.to_host();
    const auto qa = m->state().qa.to_host();
    for (int j = 1; j <= nj; ++j) for (int i = 1; i <= ni; ++i) {
      const std::size_t l = std::size_t((j - 1) * ni + i - 1);
      wind[l] = std::fmax(wind[l], std::hypot(0.5 * (double(ua(i, j, 1)) + ua(i + 1, j, 1)), 0.5 * (double(va(i, j, 1)) + va(i, j + 1, 1))));
      p[l] = std::fmin(p[l], double(prs(i, j, 1) - prs0(1)));
      qr[l] = std::fmax(qr[l], double(qa(i, j, 1, m->config().nql2)));
    }
  }
  const auto a = m->fields().f2.at("sws").to_host(), b = m->fields().f2.at("sps").to_host(), c = m->fields().f2.at("srs").to_host();
  for (int j = 1; j <= nj; ++j) for (int i = 1; i <= ni; ++i) {
    const std::size_t l = std::size_t((j - 1) * ni + i - 1);
    REQUIRE(a(i, j) == Approx(wind[l]).epsilon(1e-5));
    REQUIRE(b(i, j) == Approx(p[l]).epsilon(1e-6).margin(1e-6));
    REQUIRE(c(i, j) == Approx(qr[l]).margin(1e-15));
  }
}

TEST_CASE("A NaN is found on every rank", "[nan]") {
  const Decomp d = testing::decomp(18, 16);
  const Real nan = std::numeric_limits<Real>::quiet_NaN();
  auto m = start(wet(), d);
  m->step();
  REQUIRE(m->nonfinite().empty());
  auto poison = [&](const FArray3& a, Real x) {
    if (d.myid == d.numprocs - 1) Kokkos::parallel_for(Kokkos::RangePolicy<ExeSpace>(0, 1), KOKKOS_LAMBDA(int) { a(2, 2, 5) = x; });
  };
  poison(species(m->state().qa, 1), nan);
  REQUIRE(m->nonfinite() == "qa_qv (1 points)");
  poison(m->state().tha, std::numeric_limits<Real>::infinity());
  REQUIRE(m->nonfinite() == "tha (1 points), qa_qv (1 points)");
  // the sum of the dry mass refuses it, on all ranks
  poison(m->state().rho, nan);
  REQUIRE_THROWS(m->dyn().dry_mass());
}

// The numbers themselves. The comparisons with the Fortran need its dumps, so CI does not run them; the other tests compare
// the model with itself and miss an error that is in both runs. These sums hold for any number of ranks, on CPU and GPU. A change that is
// meant to change results has to pass `cm1k_validate --tol 0` first (or say why not); then put the new sums here.
TEST_CASE("Twelve steps with all physics give the known bits", "[bits]") {
  const Decomp d = testing::decomp(18, 16);
  auto sum = [&](Namelist nl, const char* seeds) {
    nl.set("rad_index_seeds", seeds);
    auto m = start(nl, d, true);
    const auto qa = m->state().qa, q3d = m->state().q3d;
    const int nqc = m->config().nqc, i0 = d.myi1 - 1;
    // thin cloud in air that is not saturated: the radiation takes it for a partial cloud and draws random numbers
    Kokkos::parallel_for(box3(m->grid().b.ib, m->grid().b.ie, m->grid().b.jb, m->grid().b.je, 14, 20), KOKKOS_LAMBDA(int i, int j, int k) {
      if ((i + i0 + 17) % 18 < 12) q3d(i, j, k, nqc) = qa(i, j, k, nqc) = 3.0e-5_r;
    });
    m->dyn().refresh_levels();
    for (int n = 0; n < 12; ++n) m->step();
    REQUIRE(m->nonfinite().empty());
    return m->checksum();
  };
  Namelist other = wet();
  other.set("irain", "1");
  const auto a = sum(testing::rico_case(18, 16), "0"), b = sum(other, "1");
  REQUIRE(sum(other, "0") != b);                // the random numbers matter
  if (d.myid == 0) std::printf("bits: 0x%016llxull, 0x%016llxull\n", (unsigned long long)a, (unsigned long long)b);
  const bool sp = sizeof(Real) == 4;
  // rad_full_sun = 1 since 21 Dec 2026 (cm1-ucla e640474); with 0 the sums were 0x7c4512e5cc3126ba, 0x5af7a80db5df128b (SP)
  // and 0x7702ec2b960a35b2, 0x5fe4a222b38f1c35 (DP). Zero stress at the free-slip top since 22 Dec 2026 (cm1-ucla 1915afa):
  // the same in SP, where the stress up there is 0 anyway; in DP the sums were 0x199a53b593159fa5, 0xd52f2df96ae3130f
  // fix_clip_water = 1 since 23 Dec 2026 (cm1-ucla c07c3ce); with 0 the sums were 0x3764274f51378f47, 0x626aa28b3677bf5c (SP)
  // and 0x6b6f56006f194146, 0x8542e81f1d859173 (DP)
  // fix_top_subsidence = 1 since 25 Dec 2026 (cm1-ucla 95bec57); with 0, here and below, the sums are those from before
  // fix_rad_heating = fix_rad_clouds = 1 since 29 Dec 2026 (cm1-ucla 88627d6); with 0 here and below, the sums are those from before
  CHECK(a == (sp ? 0xa259c62fe5eb28ddull : 0xa74bb1301cd27bafull));
  CHECK(b == (sp ? 0x3a3f071bef39d84bull : 0x515ed0a487d4f498ull));
  auto moist_mass = [](Namelist& nl) { nl.set("fix_rad_heating", "0"); nl.set("fix_rad_clouds", "0"); };
  Namelist stock = testing::rico_case(18, 16);
  moist_mass(stock);
  moist_mass(other);
  CHECK(sum(stock, "0") == (sp ? 0xb5d051b7af973e08ull : 0xb6c42630877d9dd0ull));
  CHECK(sum(other, "1") == (sp ? 0xf72484988bea951bull : 0xdac99e48b3d7e56cull));
  stock.set("fix_top_subsidence", "0");
  other.set("fix_top_subsidence", "0");
  CHECK(sum(stock, "0") == (sp ? 0xc5a0deaefb502c4bull : 0x9c415a59dd113cf3ull));
  CHECK(sum(other, "1") == (sp ? 0x65063c4cd3a0cf05ull : 0x33174c4e46518ef7ull));
  stock.set("fix_clip_water", "0");
  CHECK(sum(stock, "0") == (sp ? 0x3764274f51378f47ull : 0x6b6f56006f194146ull));
  // centred advection, 4th and 6th order: checked with cm1k_validate against cm1-ucla f18f4d5 when it was added
  auto centred = [&](const char* order) {
    Namelist nl = testing::rico_case(18, 16);
    for (const char* k : {"hadvordrs", "vadvordrs", "hadvordrv", "vadvordrv"}) nl.set(k, order);
    for (const char* k : {"advwenos", "advwenov", "fix_top_subsidence"}) nl.set(k, "0");
    moist_mass(nl);
    return sum(nl, "0");
  };
  const auto c4 = centred("4"), c6 = centred("6");
  if (d.myid == 0) std::printf("bits, centred: 0x%016llxull, 0x%016llxull\n", (unsigned long long)c4, (unsigned long long)c6);
  CHECK(c4 == (sp ? 0x616612d36d3e4d92ull : 0x60ea52b319f612e8ull));
  CHECK(c6 == (sp ? 0x56015423479eeee0ull : 0x0602fbc4b9a1f075ull));
}

#ifdef CM1K_HAVE_PNETCDF
TEST_CASE("Restart files with and without the optional fields", "[restart]") {
  const Decomp d = testing::decomp(18, 16);
  Namelist with = wet(), without = wet();
  for (const char* k : {"budgets", "output_sws", "output_fallvel"}) with.set(k, "1");
  const std::string tag = std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs) + ".nc", a = "diag_tests_with" + tag, b = "diag_tests_without" + tag;
  auto m = start(with, d), n = start(without, d);
  for (int s = 0; s < 3; ++s) { m->step(); n->step(); }
  m->write_restart(a);
  n->write_restart(b);
  const double mp = m->budget()->total(Budget::Mp, Budget::Water);
  for (int s = 0; s < 3; ++s) m->step();
  for (const auto& path : {a, b})
    for (const auto& nl : {with, without}) {
      const Config c = Config::from_namelist(nl);
      Model r(c, d);
      r.add_default_processes();
      r.load_restart(path);
      if (c.budgets) REQUIRE(r.budget()->total(Budget::Mp, Budget::Water) == (path == a ? mp : 0.0));
      for (int s = 0; s < 3; ++s) r.step();
      REQUIRE(r.checksum() == m->checksum());
      if (c.budgets && path == a) REQUIRE(r.restart_checksums() == m->restart_checksums());
    }
  MPI_Barrier(MPI_COMM_WORLD);
  if (d.myid == 0) { std::remove(a.c_str()); std::remove(b.c_str()); }
}
#endif

TEST_CASE("The corrections of CM1 act only where they should", "[fixes]") {
  const Decomp d = testing::decomp(18, 16);
  auto sum = [&](const char* option, const char* value = "1", const char* bbc = "3") {
    Namelist nl = wet();
    nl.set("horizturb", "0");
    nl.set("bbc", bbc);
    if (bbc[0] == '1') for (const char* k : {"radopt", "sfcmodel", "isfcflx"}) nl.set(k, "0");   // a surface model would make it bbc = 3
    if (option) nl.set(option, value);
    auto m = start(nl, d);
    for (int n = 0; n < 4; ++n) m->step();
    REQUIRE(m->nonfinite().empty());
    return m->checksum();
  };
  const auto stock = sum(nullptr);
  REQUIRE(sum("fix_wdiff") != stock);
  REQUIRE(sum("tke_shear") != stock);
  REQUIRE(sum("tke_shear", "0") == stock);
  // cm1-ucla before 1915afa: a free-slip boundary has the stress of the next level (at the top it is 0 in SP)
  REQUIRE(sum("fix_free_slip", "0", "1") != sum(nullptr, "1", "1"));
  REQUIRE(sum("fix_calm_znt", "0") == stock);   // there is wind everywhere
  REQUIRE(sum("fix_clip_water", "0") != stock); // cm1-ucla before c07c3ce: advection leaves negative cloud water next to clouds
}

TEST_CASE("fix_top_subsidence: vapour added to the top level is replaced from above", "[fixes]") {
  const Decomp d = testing::decomp(18, 16);
  // Vapour added to the whole top level: how much of it is there after a minute. CM1's subsidence makes it grow at
  // |w|/(2 dz); with the start profile coming in it decays at |w|/dz.
  // It is little, because its buoyancy moves the air: 1e-3 would leave 1.0006 of it at first, with no growth later.
  auto kept = [&](const char* fix) {
    double q[2];
    for (int with = 0; with < 2; ++with) {
      Namelist nl = testing::rico_case(18, 16);
      nl.set("radopt", "0");
      nl.set("fix_top_subsidence", fix);
      auto m = start(nl, d, false);
      const int nk = m->config().nz, nqv = m->config().nqv;
      const auto qa = m->state().qa, q3d = m->state().q3d;
      const Real extra = with ? 1.0e-4_r : 0.0_r;
      Kokkos::parallel_for(box3(m->grid().b.ib, m->grid().b.ie, m->grid().b.jb, m->grid().b.je, nk, nk), KOKKOS_LAMBDA(int i, int j, int k) {
        q3d(i, j, k, nqv) = qa(i, j, k, nqv) = qa(i, j, k, nqv)+extra;
      });
      m->dyn().refresh_levels();
      while (m->mtime() < 59.9) m->step();
      q[with] = level_mean(*m, m->state().qa.slice(nqv), nk);
    }
    return (q[1] - q[0])/1.0e-4;
  };
  const double growth = 60.0*0.005/(2.0*60.0);   // w = -5 mm/s, dz = 60 m
  const double stock = kept("0"), fixed = kept("1");
  INFO(stock << " " << fixed);
  REQUIRE(stock - 1.0 == Approx(growth).epsilon(0.1));
  REQUIRE(1.0 - fixed == Approx(2.0*growth).epsilon(0.1));
}

TEST_CASE("fix_top_subsidence: the start profile stays in balance at the top", "[fixes]") {
  // Above 3260 m RICO's subsidence of the linear vapour profile balances the large-scale moistening
  const Decomp d = testing::decomp(18, 16);
  Namelist nl = testing::rico_case(18, 16);
  nl.set("radopt", "0");
  nl.set("fix_top_subsidence", "1");
  auto m = start(nl, d, false);
  const int nk = m->config().nz;
  const auto qv = [&](int k) { return level_mean(*m, m->state().qa.slice(m->config().nqv), k); };
  const double top = qv(nk), next = qv(nk - 1);
  while (m->mtime() < 59.9) m->step();
  const double subsided = 60.0*0.005*(next - top)/60.0;   // w = -5 mm/s, dz = 60 m
  INFO(top << " " << next << " " << subsided << " changes " << qv(nk) - top << " " << qv(nk - 1) - next);
  REQUIRE(subsided > 0);
  REQUIRE(std::abs(qv(nk) - top) < 0.1*subsided);
  REQUIRE(std::abs(qv(nk - 1) - next) < 0.1*subsided);
}

TEST_CASE("Index seeds do not depend on the decomposition", "[rad_index_seeds]") {
  Namelist nl = wet();
  nl.set("rad_index_seeds", "1");
  auto m = start(nl, testing::decomp(18, 16)), one = start(nl, Decomp::serial(18, 16));
  for (int n = 0; n < 3; ++n) { m->step(); one->step(); }
  REQUIRE(m->checksum() == one->checksum());
}

TEST_CASE("Reflectivity of rain", "[reflectivity]") {
  // exponential drops: Z = 720 N0 / lambda^7 with N0 = N lambda; CM1 divides N0 by the air density once more
  morrison::Options o;
  o.ndcnst = 70.0_r;
  const morrison::Reflectivity z(morrison::Params::init(o));
  const double q = 1.0e-3, n = 2.0e3, rho = 1.1;
  const double lam = std::cbrt(3.141592653589793 * 997.0 * n / q), expect = 10 * std::log10(1e18 * 720 * n / std::pow(lam, 6));
  const morrison::Reflectivity::Point rain{290.0_r, Real(rho), Real(q), 0.0_r, 0.0_r, Real(n), 0.0_r, 0.0_r}, dry{290.0_r, 1.1_r, 0.0_r, 0.0_r, 0.0_r, 0.0_r, 0.0_r, 0.0_r};
  const auto r = reflectivity(z, rain, rain, 1);
  REQUIRE(r[0] == 0);
  REQUIRE(r[1] == Approx(expect).margin(0.05));
  REQUIRE(reflectivity(z, dry, dry, 1)[1] <= -30);
  // ice: dry snow scatters less than the same mass that melts below the level k0
  auto snow = rain;
  snow.qr = 1.0e-4_r; snow.qs = 1.0e-3_r; snow.ns = 5.0e3_r; snow.t = 275.0_r;
  auto above = snow; above.t = 272.0_r; above.qs = 2.0e-3_r;
  const auto melts = reflectivity(z, snow, above, 4);
  REQUIRE(melts[0] == 6);
  REQUIRE(melts[2] > melts[1] + 1);
}

TEST_CASE("CAPE of dry columns", "[cape]") {
  // theta rises with height: no CAPE but that of the 500 m mean over the colder
  // surface air; a mixed layer 8 K warmer up to 900 hPa: more, but never saturated
  struct Level { Real warm; KOKKOS_INLINE_FUNCTION void operator()(int k, Real& p, Real& t, Real& q) const {
    p = 100000.0_r-1000.0_r*Real(k-1); const Real th = 300.0_r+0.5_r*Real(k-1);
    t = Kokkos::fmax(th, k <= 11 ? 300.0_r+warm : 0.0_r)*Kokkos::pow(p/100000.0_r, 287.04_r/1005.7_r); q = 1.0e-6_r; } };
  const auto stable = Parcel500::rise(60, Level{0.0_r}), warm = Parcel500::rise(60, Level{8.0_r});
  REQUIRE(stable.cape < 10);
  REQUIRE(warm.lcl == -1);
  REQUIRE(warm.lfc == -1);
  // g/theta times the area: 1.5 K at 890 hPa falling to 0 K at 840 hPa, 500 m higher
  REQUIRE(warm.cape == Approx(9.81 / 308 * 0.5 * 3.0 * 500).epsilon(0.3));

}
