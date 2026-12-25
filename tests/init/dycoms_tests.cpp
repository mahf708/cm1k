#include "cm1k_testing.hpp"

#include "driver/cm1k_model.hpp"
#include "init/cm1k_init.hpp"
#include "microphysics/cm1k_satadj.hpp"
#include "radiation/cm1k_simplerad.hpp"
#include "share/cm1k_saturation.hpp"

#include <catch2/catch.hpp>

#include <array>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using namespace cm1k;

namespace {
constexpr double tight = sizeof(Real) == 8 ? 1e-12 : 2e-6;

struct Run {
  Config c;
  Model m;
  Run(const Namelist& nl, const Decomp& d) : c(Config::from_namelist(nl)), m(c, d) { initialize_case(m, InitConfig::from_namelist(nl, c)); }
};

// Sets every column of qa to the profile q(k), zero outside 1..nk
template <typename F>
void set_columns(const FArray4& qa, int n, int nk, const F& q) {
  const auto a = species(qa, n);
  const auto h = a.to_host();
  for (int k = h.lb(2); k <= h.ub(2); ++k)
    for (int j = h.lb(1); j <= h.ub(1); ++j)
      for (int i = h.lb(0); i <= h.ub(0); ++i) h(i, j, k) = k >= 1 && k <= nk ? Real(q(k)) : 0.0_r;
  a.deep_copy_from(h);
}
double local_sum(const Model& m, const std::string& name) {   // sum over the points of this rank
  const auto a = m.fields().f3.at(name).a.to_host();
  double sum = 0;
  for (int k = 1; k <= m.grid().b.nk; ++k)
    for (int j = 1; j <= m.grid().b.nj; ++j)
      for (int i = 1; i <= m.grid().b.ni; ++i) sum += double(a(i, j, k));
  return sum;
}
} // namespace

TEST_CASE("DYCOMS-II: base state, wind, subsidence and the cloud at the start", "[init]") {
  for (int testcase : {4, 5}) {
    INFO(testcase);
    Run r(testing::dycoms_case(testcase, 16, 16), testing::decomp(16, 16));
    const bool rf01 = testcase == 4;
    const auto& g = r.m.grid();
    const auto zh = g.zh.to_host(), zf = g.zf.to_host(), th0 = g.th0.to_host(), pi0 = g.pi0.to_host(), qv0 = g.qv0.to_host(), qc0 = g.qc0.to_host();
    const auto u0 = g.u0.to_host(), v0 = g.v0.to_host(), w = r.m.forcing().wprof.to_host();
    const auto qa = species(r.m.state().qa, r.c.nqc).to_host();
    const auto tke = r.m.state().tkea.to_host();
    const double umove = rf01 ? 7.0 : 5.0, vmove = -5.5, zi = rf01 ? 840 : 795;
    int cloudy = 0;
    for (int k = 1; k <= r.c.nz; ++k) {
      INFO(k);
      const double z = double(zh(k)), up = z-zi;
      // theta_l and total water of the specifications
      const double thl = double(th0(k))*(1-double(r.m.constants().xlv)*double(qc0(k))/(double(r.m.constants().cp)*double(th0(k))*double(pi0(k))));
      const double thl_spec = up <= 0 ? (rf01 ? 289.0 : 288.3) : (rf01 ? 297.5 : 295.0)+std::cbrt(up);
      const double qt_spec = up <= 0 ? (rf01 ? 0.009 : 0.00945) : rf01 ? 0.0015/(1-0.0015) : 0.001*(5-3*(1-std::exp(-up/500)));
      REQUIRE(thl == Approx(thl_spec).margin(1e-3));
      REQUIRE(double(qv0(k))+double(qc0(k)) == Approx(qt_spec).epsilon(1e-5));
      REQUIRE(double(u0(k)) == Approx((rf01 ? 7.0 : 3+4.3*z/1000)-umove).margin(1e-5));
      REQUIRE(double(v0(k)) == Approx((rf01 ? -5.5 : -9+5.6*z/1000)-vmove).margin(1e-5));
      REQUIRE(double(w(k)) == Approx(k == 1 ? 0.0 : -3.75e-6*double(zf(k))).epsilon(tight).margin(1e-12));
      REQUIRE(qa(1, 1, k) == qc0(k));
      REQUIRE(tke(1, 1, k) == 1.0_r);
      if (qc0(k) > 0) { ++cloudy; REQUIRE(z < zi); REQUIRE(z > 400); }
    }
    REQUIRE(cloudy > 8);
  }
}

TEST_CASE("DYCOMS-II: ft_qt_fac changes the total water above the inversion only", "[init]") {
  for (int testcase : {4, 5}) {
    INFO(testcase);
    Namelist nl = testing::dycoms_case(testcase, 16, 16);
    Run r(nl, testing::decomp(16, 16));
    nl.set("ft_qt_fac", "1.0");
    Run same(nl, testing::decomp(16, 16));
    nl.set("ft_qt_fac", "0.5");
    Run dry(nl, testing::decomp(16, 16));
    const auto zh = r.m.grid().zh.to_host(), qv = r.m.grid().qv0.to_host(), qc = r.m.grid().qc0.to_host();
    const auto qv1 = same.m.grid().qv0.to_host(), qc1 = same.m.grid().qc0.to_host(), qvd = dry.m.grid().qv0.to_host(), qcd = dry.m.grid().qc0.to_host();
    for (int k = 1; k <= r.c.nz; ++k) {
      INFO(k);
      REQUIRE(qv1(k) == qv(k));
      REQUIRE(qc1(k) == qc(k));
      const bool above = double(zh(k)) > (testcase == 4 ? 840 : 795);
      REQUIRE(double(qvd(k))+double(qcd(k)) == Approx((above ? 0.5 : 1.0)*(double(qv(k))+double(qc(k)))).epsilon(1e-5));
    }
  }
}

TEST_CASE("DYCOMS-II: options that do not go with the cases", "[init]") {
  auto refused = [](int testcase, const char* key, const char* value) {
    INFO(key);
    Namelist nl = testing::dycoms_case(testcase, 16, 16);
    nl.set(key, value);
    REQUIRE_THROWS([&] { const Config c = Config::from_namelist(nl); InitConfig::from_namelist(nl, c); }());
  };
  refused(4, "v_t", "5.0");
  refused(4, "radopt", "2");
  refused(4, "ptype", "0");
  refused(4, "isnd", "20");
  refused(5, "iwnd", "6");
  refused(5, "ft_qt_fac", "-1.0");
  refused(4, "drop_fall", "0.5");     // ptype = 6 has no droplet number
  Namelist file = testing::ss11_case(16, 16);     // the wind of a sounding file: iwnd does not matter
  file.set("iwnd", "6");
  REQUIRE_NOTHROW([&] { const Config c = Config::from_namelist(file); InitConfig::from_namelist(file, c); }());
  Namelist still = testing::dycoms_case(4, 16, 16);
  still.set("icor", "0");
  REQUIRE(Config::from_namelist(still).fcor == 0.0_r);    // no geostrophic forcing either
  Namelist rico = testing::rico_case(16, 16);
  rico.set("isnd", "15");
  REQUIRE_THROWS([&] { const Config c = Config::from_namelist(rico); InitConfig::from_namelist(rico, c); }());
}

TEST_CASE("Simple radiation: flux of a slab cloud, inversion height and heating", "[radiation]") {
  Run r(testing::dycoms_case(4, 16, 16), testing::decomp(16, 16));
  const auto& g = r.m.grid();
  const int nk = r.c.nz, top = 40;   // cloud in 31..40, moist up to 40, dry above
  const double ql = 5e-4, cp = double(r.m.constants().cp);
  SimpleRadiation rad;
  rad.initialize(r.m);
  const auto zh = g.zh.to_host(), zf = g.zf.to_host(), rho0 = g.rho0.to_host(), mh = g.mh.to_host();
  auto run = [&](const auto& qv, const auto& qc) {
    set_columns(r.m.state().qa, r.c.nqv, nk, qv);
    set_columns(r.m.state().qa, r.c.nqc, nk, qc);
    r.m.ten().thten1.fill(0.0_r);
    rad.add_tendencies(r.m);
  };
  run([&](int k) { return k <= top ? 0.009 : 0.002; }, [&](int k) { return k > 30 && k <= top ? ql : 0.0; });
  const auto frad = r.m.fields().f3.at("frad").a.to_host();
  const auto zir = r.m.fields().f2.at("zir").to_host();
  const auto ten = r.m.ten().thten1.to_host();
  const double qt = 0.009+ql, zi = double(zh(top))+(double(zh(top + 1))-double(zh(top)))*(0.008-qt)/(0.002-qt);
  REQUIRE(double(zir(2, 3)) == Approx(zi).epsilon(tight));
  std::vector<double> q(std::size_t(nk + 2), 0.0);   // optical depth from the ground
  for (int k = 1; k <= nk; ++k) q[std::size_t(k + 1)] = q[std::size_t(k)]+(k > 30 && k <= top ? 85*double(rho0(k))*ql*(double(zf(k + 1))-double(zf(k))) : 0.0);
  std::vector<double> flux(std::size_t(nk + 2), 0.0);
  for (int k = 1; k <= nk + 1; ++k) {
    INFO(k);
    const double dz = double(zf(k))-zi;
    flux[std::size_t(k)] = 70*std::exp(-(q[std::size_t(nk + 1)]-q[std::size_t(k)]))+22*std::exp(-q[std::size_t(k)])
                         +(dz < 0 ? 0.0 : 1.12*cp*3.75e-6*(0.25*std::pow(dz, 4.0/3)+zi*std::pow(dz, 1.0/3)));
    REQUIRE(double(frad(2, 3, k)) == Approx(flux[std::size_t(k)]).epsilon(sizeof(Real) == 8 ? 2e-6 : 1e-4));   // the Fortran rounds the exponents
  }
  double sum = 0;
  for (int k = 1; k <= nk; ++k) sum += double(ten(2, 3, k))*1.12*cp/(double(g.rdz)*double(mh(k)));
  REQUIRE(sum == Approx(flux[1]-flux[std::size_t(nk + 1)]).epsilon(1e-3));
  REQUIRE(ten(2, 3, top) < 0);      // cooling at the top of the cloud, warming at its base
  REQUIRE(ten(2, 3, 31) > 0);
  // no level, or all, above 8 g/kg: the Fortran reads outside its column
  run([](int) { return 0.001; }, [](int) { return 0.0; });
  REQUIRE(double(r.m.fields().f2.at("zir").to_host()(1, 1)) == 0.0);
  run([](int) { return 0.010; }, [](int) { return 0.0; });
  REQUIRE(r.m.fields().f2.at("zir").to_host()(1, 1) == zf(nk + 1));
  REQUIRE(std::isfinite(double(r.m.fields().f3.at("frad").a.to_host()(1, 1, nk + 1))));
}

TEST_CASE("Saturation adjustment: condensation, evaporation, no cloud", "[microphysics]") {
  Run r(testing::dycoms_case(4, 16, 16), testing::decomp(16, 16));
  const auto s = r.m.state();
  const auto c = r.m.constants();
  const auto th0 = r.m.grid().th0.to_host(), pi0 = r.m.grid().pi0.to_host();
  s.th3d.fill(0.0_r); s.pp3d.fill(0.0_r);
  const auto prs = s.prs.to_host(), rho = s.rho.to_host();
  auto qv = species(s.q3d, 1).to_host(), qc = species(s.q3d, 2).to_host();
  std::vector<std::array<double, 5>> v0(std::size_t(r.c.nz + 1)), l0(v0);   // before the adjustment, i = 1..4 (to_host may alias the state)
  for (int k = 1; k <= r.c.nz; ++k)
    for (int j = 1; j <= r.m.grid().b.nj; ++j)
      for (int i = 1; i <= r.m.grid().b.ni; ++i) {
        const Real t = th0(k)*pi0(k);
        prs(i, j, k) = phys::p00*std::pow(pi0(k), c.cp/c.rd);
        const Real qs = rslf(prs(i, j, k), t, c.eps);
        const int kind = i % 4;                         // 0: supersaturated, 1: cloud in dry air, evaporates in part, 2: all of it, 3: clear
        qv(i, j, k) = kind == 0 ? 1.1_r*qs : kind == 1 ? 0.95_r*qs : 0.5_r*qs;
        qc(i, j, k) = kind == 1 ? 2.0e-3_r : kind == 2 ? 1.0e-5_r : 0.0_r;
        rho(i, j, k) = prs(i, j, k)/((c.rd+c.rv*qv(i, j, k))*t);
        if (i <= 4) { v0[std::size_t(k)][std::size_t(i)] = double(qv(i, j, k)); l0[std::size_t(k)][std::size_t(i)] = double(qc(i, j, k)); }
      }
  species(s.q3d, 1).deep_copy_from(qv); species(s.q3d, 2).deep_copy_from(qc);
  s.prs.deep_copy_from(prs); s.rho.deep_copy_from(rho);
  SaturationAdjustment().adjust(r.m);
  const auto nv = species(s.q3d, 1).to_host(), nc = species(s.q3d, 2).to_host(), th = s.th3d.to_host(), pp = s.pp3d.to_host(), p = s.prs.to_host();
  for (int k = 1; k <= r.c.nz; ++k)
    for (int i = 1; i <= 4; ++i) {
      INFO(k); INFO(i);
      const double vap = v0[std::size_t(k)][std::size_t(i)], liq = l0[std::size_t(k)][std::size_t(i)];
      const double t = (double(th0(k))+double(th(i, 1, k)))*(double(pi0(k))+double(pp(i, 1, k)));
      REQUIRE(double(nv(i, 1, k))+double(nc(i, 1, k)) == Approx(vap+liq).epsilon(4*tight));
      REQUIRE(double(p(i, 1, k)) == Approx(double(rho(i, 1, k))*(double(c.rd)+double(c.rv)*double(nv(i, 1, k)))*t).epsilon(4*tight));
      if (i % 4 <= 1) {
        REQUIRE(nc(i, 1, k) > 0);
        REQUIRE(double(nv(i, 1, k)) == Approx(double(rslf(p(i, 1, k), Real(t), c.eps))).epsilon(1e-4));
        REQUIRE((double(nc(i, 1, k)) > liq) == (i % 4 == 0));
      } else if (i % 4 == 2) {
        REQUIRE(nc(i, 1, k) == 0.0_r);
        REQUIRE(t < double(th0(k))*double(pi0(k)));
      } else {
        REQUIRE(double(nv(i, 1, k)) == vap);
        REQUIRE(th(i, 1, k) == 0.0_r);
      }
    }
}

// The same value on 1 and 4 ranks (ctest runs both), on CPU and GPU, and after a restart
TEST_CASE("DYCOMS-II: twelve steps give the known bits", "[bits]") {
  // fix_top_subsidence = 1 since 25 Dec 2026 (cm1-ucla 95bec57); with 0 the sums are those from before
  for (int testcase : {4, 5}) for (bool stock_top : {false, true}) {
    INFO(testcase); INFO(stock_top);
    Namelist nl = testing::dycoms_case(testcase, 18, 16);
    if (stock_top) nl.set("fix_top_subsidence", "0");
    const Decomp d = testing::decomp(18, 16);
    Run r(nl, d);
    r.m.add_default_processes();
    for (int n = 0; n < 6; ++n) r.m.step();
#ifdef CM1K_HAVE_PNETCDF
    const std::string file = "dycoms_tests_"+std::to_string(testcase)+"_"+std::to_string(sizeof(Real))+"_np"+std::to_string(d.numprocs)+".nc";
    r.m.write_restart(file);
#endif
    const auto frad = local_sum(r.m, "frad");
    for (int n = 0; n < 6; ++n) r.m.step();
    REQUIRE(r.m.nonfinite().empty());
    const auto sum = r.m.checksum();
    if (d.myid == 0) std::printf("bits, testcase %d%s: 0x%016llxull\n", testcase, stock_top ? ", fix_top_subsidence = 0" : "", (unsigned long long)sum);
    const bool sp = sizeof(Real) == 4;
    const auto known = stock_top ? (testcase == 4 ? (sp ? 0x1166718f5a694d12ull : 0xc94e1bca0fa70046ull) : (sp ? 0x8d9498380d0ebbe6ull : 0x92a157033536ed01ull))
                                 : (testcase == 4 ? (sp ? 0xa61b46c7e896ca0bull : 0xc695ec639e934320ull) : (sp ? 0x6c1cd8c351c0311cull : 0x9fb0bfbdfe1250d7ull));
    CHECK(sum == known);
#ifdef CM1K_HAVE_PNETCDF
    Model again(r.c, d);
    again.add_default_processes();
    again.load_restart(file);
    REQUIRE(local_sum(again, "frad") == frad);
    REQUIRE(frad > 0);
    for (int n = 0; n < 6; ++n) again.step();
    REQUIRE(again.checksum() == sum);
#endif
  }
}
