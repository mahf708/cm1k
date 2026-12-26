#include <catch2/catch.hpp>

#include "cm1k_testing.hpp"
#include "driver/cm1k_model.hpp"
#include "microphysics/cm1k_morrison_impl.hpp"
#include "microphysics/cm1k_morrison_process.hpp"
#include "morrison_replay.hpp"
#include "share/cm1k_comm.hpp"
#include "share/cm1k_libm.hpp"
#include "share/cm1k_saturation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

using namespace cm1k;
using namespace cm1k::morrison;

namespace {
// Twelve columns with liquid, ice, snow, graupel and rain in each case; the
// expected values are the Fortran's (tools/make_morrison_inputs.py, replayed
// with oracle/replay/replay_morrison.F).
std::string golden(const std::string& name) {
  return std::string(CM1K_MORRISON_DATA_DIR) + "/" + name + (sizeof(Real) == 4 ? "_sp" : "_dp");
}
template <typename F> FArray1 eval(int n, F f) {
  FArray1 a("a", {1}, {n});
  Kokkos::parallel_for(n, KOKKOS_LAMBDA(int i) { a(i + 1) = f(i); });
  return a;
}
struct Exp { KOKKOS_INLINE_FUNCTION static Real x(int i) { return -80.0_r + Real(i) * 1.6e-3_r; }
             KOKKOS_INLINE_FUNCTION Real operator()(int i) const { return libm::exp(x(i)); } };
struct Log { KOKKOS_INLINE_FUNCTION static Real x(int i) { return 1.0e-20_r * Real(i + 1) * Real(i + 1) * Real(i + 1) * Real(i + 1) * Real(i + 1); }
             KOKKOS_INLINE_FUNCTION Real operator()(int i) const { return libm::log(x(i)); } };
struct Pow { KOKKOS_INLINE_FUNCTION static Real x(int i) { return 1.0e-8_r * Real(i + 1) * Real(i + 1); }
             KOKKOS_INLINE_FUNCTION static Real y(int i) { return -1.5_r + Real(i % 31) * 0.1_r; }
             KOKKOS_INLINE_FUNCTION Real operator()(int i) const { return libm::pow(x(i), y(i)); } };
} // namespace

TEST_CASE("libm: same bits on the host and the device, within one ulp of the C library", "[math]") {
  const int n = 100000;
  const auto e = eval(n, Exp{}).to_host(), l = eval(n, Log{}).to_host(), p = eval(n, Pow{}).to_host();
  const double ulp = 1.01 * std::numeric_limits<Real>::epsilon();
  int bad = 0, bits = 0;
  for (int i = 0; i < n; ++i) {
    const Real re = std::exp(Exp::x(i)), rl = std::log(Log::x(i)), rp = std::pow(Pow::x(i), Pow::y(i));
    bad += !(std::fabs(e(i + 1) - re) <= ulp * re);
    bad += !(std::fabs(l(i + 1) - rl) <= ulp * std::fabs(rl));
    bad += !(std::fabs(p(i + 1) - rp) <= ulp * rp);
    bits += (e(i + 1) != Exp{}(i)) + (l(i + 1) != Log{}(i)) + (p(i + 1) != Pow{}(i));
  }
  REQUIRE(bad == 0);
  if (sizeof(Real) == 4) REQUIRE(bits == 0);
  REQUIRE(libm::exp(-200.0f) == 0.0f);
  REQUIRE(std::isinf(libm::exp(100.0f)));
  REQUIRE(std::isnan(libm::log(-1.0f)));
  REQUIRE(libm::pow(0.0f, 0.5f) == 0.0f);
  REQUIRE(libm::pow(1.0e-30f, 2.0f) == 0.0f);
}

TEST_CASE("The scheme reproduces the Fortran on ice-bearing columns", "[morrison]") {
  for (const std::string name : {"graupel_sb", "eqtset1"}) {
    testing::MorrisonCase c(golden(name));
    c.run();
    const auto diffs = c.compare();
    REQUIRE(diffs.size() == (c.opt.radopt == 1 ? 24 : 21));
    for (const auto& d : diffs) {
      INFO(name << " " << d.name << ": " << d.ndiff << " of " << d.n << " differ, max " << d.max_abs << " of " << d.max_ref);
      if (sizeof(Real) == 4) REQUIRE(d.ndiff == 0);
      else REQUIRE(d.rel() <= 1.0e-9);   // the device's exp, log and pow differ in the last bit
    }
  }
}

TEST_CASE("Results do not depend on the block size", "[morrison]") {
  testing::MorrisonCase a(golden("graupel_sb")), b(golden("graupel_sb"));
  const Morrison ma(a.opt, a.ni, a.nj, a.nk, a.ni * a.nj), mb(b.opt, b.ni, b.nj, b.nk, 1);
  REQUIRE(ma.work_bytes() == a.nj * mb.work_bytes());
  REQUIRE(a.nj > 1);
  ma.mp_graupel(a.dt, a.dzq, a.rho, a.prs, a.t, a.q, a.out);
  mb.mp_graupel(b.dt, b.dzq, b.rho, b.prs, b.t, b.q, b.out);
  const auto qa = a.q.to_host(), qb = b.q.to_host();
  int diff = 0;
  for (int n = 1; n <= numq; ++n)
    for (int k = 1; k <= a.nk; ++k)
      for (int j = 1; j <= a.nj; ++j)
        for (int i = 1; i <= a.ni; ++i) diff += qa(i, j, k, n) != qb(i, j, k, n);
  REQUIRE(diff == 0);
}

TEST_CASE("gamma function", "[morrison]") {
  const double tol = sizeof(Real) == 4 ? 5.0e-6 : 1.0e-9;
  for (const Real x : {0.5_r, 1.0_r, 1.8_r, 2.5_r, 4.0_r, 6.3_r, 11.0_r, 14.5_r})
    REQUIRE(morrison::impl::gamma(x) == Approx(std::tgamma(double(x))).epsilon(tol));
}

TEST_CASE("Options that are not ported throw", "[morrison]") {
  REQUIRE_NOTHROW(Options{}.check());
  Options o;
  o.ihail = 2; REQUIRE_THROWS(o.check());
  o = {}; o.irain = 2; REQUIRE_THROWS(o.check());
  o = {}; o.ndcnst = 0; REQUIRE_THROWS(o.check());
  o = {}; o.eqtset = 3; REQUIRE_THROWS(o.check());
  o = {}; o.fix_rounding = true; REQUIRE_NOTHROW(o.check());
  o.eqtset = 1; REQUIRE_THROWS(o.check());
  // optional outputs come in groups
  testing::MorrisonCase c(golden("eqtset1"));
  c.out.vtr = FArray3();
  REQUIRE_THROWS(c.run());
}

namespace {
Namelist moist_case() {
  Namelist nl = testing::dry_case(12, 8, 40);
  const std::pair<const char*, const char*> set[] = {{"ptype", "5"}, {"ihail", "0"}, {"ndcnst", "100.0"}, {"efall", "0"}, {"dz", "200.0"}};
  for (const auto& [k, v] : set) nl.set(k, v);
  return nl;
}
} // namespace

TEST_CASE("The namelist selects the scheme", "[morrison]") {
  Namelist nl = moist_case();
  REQUIRE(Config::from_namelist(nl).irain == 0);
  nl.set("irain", "1");
  REQUIRE(Config::from_namelist(nl).irain == 1);
  nl.set("efall", "1");
  REQUIRE_THROWS(Config::from_namelist(nl));
  nl.set("efall", "0");
  REQUIRE_FALSE(Config::from_namelist(nl).subcloud_homog);
  nl.set("do_subcloud_homog", ".true.");
  REQUIRE((Config::from_namelist(nl).subcloud_homog && Config::from_namelist(nl).homog_vapour));
  nl.set("homog_vapour", "0");
  REQUIRE_FALSE(Config::from_namelist(nl).homog_vapour);
  REQUIRE(Config::from_namelist(nl).fix_homog_means);
  nl.set("do_subcloud_homog", ".false.");
  REQUIRE_THROWS(Config::from_namelist(nl));
}

TEST_CASE("do_subcloud_homog spreads the rain evaporation of a level evenly", "[morrison]") {
  testing::MorrisonCase a(golden("graupel_sb")), b(golden("graupel_sb")), start(golden("graupel_sb"));
  // the lowest levels at +5 C, 80% relative humidity, with rain in every other column only
  const int warm = 4;
  for (auto* c : {&a, &b, &start}) {
    const auto t = c->t, p = c->prs;
    const auto q = c->q;
    const Real eps = 287.04_r / 461.5_r;
    Kokkos::parallel_for(box3(1, c->ni, 1, c->nj, 1, warm), KOKKOS_LAMBDA(int i, int j, int k) {
      for (int n = 1; n <= numq; ++n) q(i, j, k, n) = 0.0_r;
      t(i, j, k) = 278.15_r + 0.1_r * Real(i);
      q(i, j, k, nqv) = 0.8_r * rslf(p(i, j, k), t(i, j, k), eps);
      if ((i + j) % 2 == 0) { q(i, j, k, nqr) = 1.0e-3_r; q(i, j, k, nncr) = 1.0e4_r; }
    });
  }
  const auto q0 = start.q.to_host();
  Decomp d;
  d.nx = d.ni = a.ni; d.ny = d.nj = a.nj;
  Morrison(a.opt, a.ni, a.nj, a.nk).mp_graupel(a.dt, a.dzq, a.rho, a.prs, a.t, a.q, a.out);
  Morrison(b.opt, b.ni, b.nj, b.nk).mp_graupel(b.dt, b.dzq, b.rho, b.prs, b.t, b.q, b.out, &d, 2);
  const auto qa = a.q.to_host(), qb = b.q.to_host();
  const auto ta = a.t.to_host(), tb = b.t.to_host();
  const double tol = sizeof(Real) == 4 ? 2.0e-3 : 1.0e-9;
  for (int k = 1; k <= a.nk; ++k) {
    double sa = 0, sb = 0, ca = 0, cb = 0, lo = 1, hi = 0;
    int other = 0, moved = 0;
    for (int j = 1; j <= a.nj; ++j)
      for (int i = 1; i <= a.ni; ++i) {
        sa += double(qa(i, j, k, nqv)) - double(q0(i, j, k, nqv));
        const double gain = double(qb(i, j, k, nqv)) - double(q0(i, j, k, nqv));
        sb += gain; lo = std::min(lo, gain); hi = std::max(hi, gain);
        ca += ta(i, j, k); cb += tb(i, j, k);
        moved += qa(i, j, k, nqv) != qb(i, j, k, nqv) || ta(i, j, k) != tb(i, j, k);
        for (int n = 2; n <= numq; ++n) other += qa(i, j, k, n) != qb(i, j, k, n);
      }
    REQUIRE(other == 0);                            // the rain itself is not touched
    if (k > 2) { REQUIRE(moved == 0); continue; }
    REQUIRE(moved > 0);
    REQUIRE(sa > 0.0);
    REQUIRE(sb == Approx(sa).epsilon(tol));         // the same water and heat in the level
    REQUIRE(cb == Approx(ca).epsilon(1.0e-6));
    REQUIRE(hi - lo <= 0.01 * hi);                  // the same gain of vapour in every column
  }
}

TEST_CASE("The cooling of weak showers is not lost when it is spread", "[morrison]") {
  // light rain in one column of 96 below saturation: a mean cooling of about 1e-5 K per step
  for (const char* vapour : {"1", "0"}) {
    double sum[2][2];          // change of theta and vapour, summed over level 1, with local and with even evaporation
    int cooled = 0, points = 0;
    std::vector<Real> local;   // vapour of level 1 with local evaporation
    for (int run = 0; run < 2; ++run) {
      Namelist nl = moist_case();
      nl.set("fix_clip_water", "0");
      if (run == 1) { nl.set("do_subcloud_homog", ".true."); nl.set("fix_homog_means", "1"); nl.set("homog_vapour", vapour); }
      const Config cfg = Config::from_namelist(nl);
      Model m(cfg, testing::decomp(cfg.nx, cfg.ny));
      const auto& g = m.grid();
      const auto& s = m.state();
      const auto& b = g.b;
      const auto pi0 = g.pi0, th0 = g.th0, rmh = g.rmh, zh = g.zh;
      const auto th3d = s.th3d, pp3d = s.pp3d, rho = s.rho, prs = s.prs;
      const auto q3d = s.q3d;
      const Real rd = 287.04_r, rv = 461.5_r, cp = 1005.7_r, dz = g.dz;
      const int i1 = m.decomp().myi1, j1 = m.decomp().myj1;
      Kokkos::parallel_for(Kokkos::RangePolicy<ExeSpace>(b.kb, b.ke + 1), KOKKOS_LAMBDA(int k) {
        rmh(k) = 1.0_r; zh(k) = (Real(k) - 0.5_r)*dz; th0(k) = 300.0_r; pi0(k) = 1.0_r - 9.81_r*(Real(k) - 0.5_r)*dz/(cp*300.0_r);
      });
      Kokkos::parallel_for(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
        for (int n = 1; n <= numq; ++n) q3d(i, j, k, n) = 0.0_r;
        th3d(i, j, k) = 0.0_r; pp3d(i, j, k) = 0.0_r; prs(i, j, k) = 1.0e5_r*Kokkos::pow(pi0(k), cp/rd);
        q3d(i, j, k, nqv) = k <= 5 ? 0.012_r : 0.0_r;
        rho(i, j, k) = prs(i, j, k)/(th0(k)*pi0(k)*(rd + rv*q3d(i, j, k, nqv)));
        if (i + i1 == 2 && j + j1 == 2 && k == 1) { q3d(i, j, k, nqr) = 2.0e-5_r; q3d(i, j, k, nncr) = 1.0e3_r; }
      });
      MorrisonProcess process;
      process.initialize(m);
      process.adjust(m);
      const auto th = th3d.to_host();
      const auto q = q3d.to_host();
      sum[run][0] = sum[run][1] = 0.0;
      for (int j = 1; j <= b.nj; ++j)
        for (int i = 1; i <= b.ni; ++i) {
          sum[run][0] += th(i, j, 1); sum[run][1] += double(q(i, j, 1, nqv)) - 0.012;
          if (run == 0) local.push_back(q(i, j, 1, nqv));
          else cooled += th(i, j, 1) < 0.0_r;
          // homog_vapour = 0: the vapour stays where the rain evaporated
          if (run == 1 && !cfg.homog_vapour) REQUIRE(q(i, j, 1, nqv) == local[std::size_t((j - 1) * b.ni + i - 1)]);
        }
      points = b.ni * b.nj;
    }
    INFO("homog_vapour " << vapour << ": theta " << sum[0][0] << ", " << sum[1][0] << "; vapour " << sum[0][1] << ", " << sum[1][1] << "; mean " << sum[1][0] / points);
    REQUIRE(sum[0][0] < 0.0);
    REQUIRE(cooled == points);                                   // the dry columns too
    REQUIRE(sum[1][0] == Approx(sum[0][0]).epsilon(0.05));
    // the vapour itself is stored to half a digit of 0.012, about a twelfth of the increment in single precision
    REQUIRE(std::fabs(sum[1][1] - sum[0][1]) <= 0.05 * sum[0][1] + 0.5 * points * 0.012 * std::numeric_limits<Real>::epsilon());
  }
}

TEST_CASE("The process condenses, rains and conserves water and the equation of state", "[morrison]") {
  const Config cfg = Config::from_namelist(moist_case());
  Model m(cfg, testing::decomp(cfg.nx, cfg.ny));
  const auto& g = m.grid();
  const auto& s = m.state();
  const auto& b = g.b;
  const int nk = b.nk;
  const Real rd = 287.04_r, rv = 461.5_r, cp = 1005.7_r, dz = g.dz;
  const auto pi0 = g.pi0, th0 = g.th0, rmh = g.rmh;
  const auto th3d = s.th3d, pp3d = s.pp3d, rho = s.rho, prs = s.prs;
  const auto q3d = s.q3d;
  Kokkos::parallel_for(Kokkos::RangePolicy<ExeSpace>(b.kb, b.ke + 1), KOKKOS_LAMBDA(int k) {
    rmh(k) = 1.0_r;
    th0(k) = 300.0_r;
    pi0(k) = 1.0_r - 9.81_r * (Real(k) - 0.5_r) * dz / (cp * 300.0_r);
  });
  // 8 km deep, every other column 2% supersaturated, rain in the lowest 4 km
  Kokkos::parallel_for(box3(1, b.ni, 1, b.nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real z = (Real(k) - 0.5_r) * dz, t = 300.0_r - 0.0065_r * z;
    const Real p = 1.0e5_r * Kokkos::pow(pi0(k), cp / rd);
    const Real es = 611.2_r * Kokkos::exp(17.67_r * (t - 273.15_r) / (t - 29.65_r));
    const Real qv = ((i + j) % 2 ? 0.7_r : 1.02_r) * rd / rv * es / (p - es);
    for (int n = 1; n <= numq; ++n) q3d(i, j, k, n) = 0.0_r;
    q3d(i, j, k, nqv) = qv;
    if (z < 4000.0_r) { q3d(i, j, k, nqr) = 2.0e-3_r; q3d(i, j, k, nncr) = 5.0e3_r; }
    prs(i, j, k) = p;
    rho(i, j, k) = p / ((rd + rv * qv) * t);
    th3d(i, j, k) = t / pi0(k) - th0(k);
    pp3d(i, j, k) = 0.0_r;
  });
  auto water = [&](int i, int j) {            // kg/m2
    const auto q = s.q3d.to_host();
    const auto r = s.rho.to_host();
    double sum = 0;
    for (int k = 1; k <= nk; ++k)
      for (int n = nqv; n <= nqg; ++n) sum += double(r(i, j, k)) * double(q(i, j, k, n)) * double(dz);
    return sum;
  };
  std::vector<double> before;
  for (int i = 1; i <= b.ni; ++i) before.push_back(water(i, 1));
  MorrisonProcess p;
  REQUIRE(p.role() == "microphysics");
  p.initialize(m);
  p.adjust(m);
  const auto rain = m.fields().f2.at("rain").to_host(), prate = m.fields().f2.at("prate").to_host();
  const auto q = s.q3d.to_host();
  const auto hp = s.prs.to_host(), hr = s.rho.to_host(), hth = s.th3d.to_host(), hpp = s.pp3d.to_host();
  const auto hp0 = g.pi0.to_host(), hth0 = g.th0.to_host();
  const double tol = sizeof(Real) == 4 ? 3.0e-6 : 1.0e-13;
  const double eps = 30 * std::numeric_limits<Real>::epsilon();
  double qcmax = 0;
  for (int i = 1; i <= b.ni; ++i) {
    const double fallen = double(prate(i, 1)) * m.dt();
    REQUIRE(fallen > 1.0e-3);
    REQUIRE(rain(i, 1) == Approx(0.1 * fallen));
    REQUIRE(std::fabs(before[i - 1] - water(i, 1) - fallen) <= tol * before[i - 1]);
    for (int k = 1; k <= nk; ++k) {
      qcmax = std::max(qcmax, double(q(i, 1, k, nqc)));
      for (int n = 1; n <= numq; ++n) REQUIRE(q(i, 1, k, n) >= 0);
      const double t = (double(hth(i, 1, k)) + hth0(k)) * (double(hp0(k)) + hpp(i, 1, k));
      REQUIRE(hp(i, 1, k) == Approx(hr(i, 1, k) * (rd + double(rv) * q(i, 1, k, nqv)) * t).epsilon(eps));
    }
  }
  REQUIRE(qcmax > 1.0e-5);
}

TEST_CASE("Negative cloud water in a clear column is filled from the vapour", "[morrison]") {
  // no cloud and no level near saturation: the scheme itself has nothing to do in such a column
  for (const char* fix : {"1", "0"}) {
    Namelist nl = moist_case();
    nl.set("fix_clip_water", fix);
    const Config cfg = Config::from_namelist(nl);
    Model m(cfg, testing::decomp(cfg.nx, cfg.ny));
    const auto& b = m.grid().b;
    const auto pi0 = m.grid().pi0, th0 = m.grid().th0, rmh = m.grid().rmh;
    const auto th3d = m.state().th3d, pp3d = m.state().pp3d, rho = m.state().rho, prs = m.state().prs;
    const auto q3d = m.state().q3d;
    Kokkos::parallel_for(Kokkos::RangePolicy<ExeSpace>(b.kb, b.ke + 1), KOKKOS_LAMBDA(int k) { rmh(k) = 1.0_r; th0(k) = 300.0_r; pi0(k) = 1.0_r; });
    Kokkos::parallel_for(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
      for (int n = 1; n <= numq; ++n) q3d(i, j, k, n) = 0.0_r;
      q3d(i, j, k, nqv) = 5.0e-3_r;
      if (k == 5) q3d(i, j, k, nqc) = -1.0e-4_r;
      prs(i, j, k) = 1.0e5_r;
      rho(i, j, k) = 1.0e5_r / ((287.04_r + 461.5_r * 5.0e-3_r) * 300.0_r);
      th3d(i, j, k) = pp3d(i, j, k) = 0.0_r;
    });
    MorrisonProcess p;
    p.initialize(m);
    p.adjust(m);
    const auto q = m.state().q3d.to_host();
    const auto th = m.state().th3d.to_host();
    const bool on = fix[0] == '1';
    for (int k : {4, 5, 6}) {
      INFO("fix_clip_water = " << fix << ", level " << k);
      REQUIRE(q(1, 1, k, nqc) == 0);
      REQUIRE(q(1, 1, k, nqv) == Approx(on && k == 5 ? 4.9e-3 : 5.0e-3).epsilon(1e-5));
      if (on && k == 5) REQUIRE(th(1, 1, k) > 0.2);   // latent heat of 0.1 g/kg
      else REQUIRE(th(1, 1, k) == 0);
    }
  }
}

TEST_CASE("fix_mp_rounding keeps the heat of small changes", "[morrison]") {
  // a little rain evaporates in almost saturated air, by less per step than the last digit of a temperature in single precision.
  // With the option 200 calls change temperature and vapour as the latent heat asks for, and theta does not drift
  for (const bool fix : {true, false}) {
    Namelist nl = moist_case();
    nl.set("fix_mp_rounding", fix ? "1" : "0");
    const Config cfg = Config::from_namelist(nl);
    Model m(cfg, testing::decomp(cfg.nx, cfg.ny));
    const auto& b = m.grid().b;
    const auto pi0 = m.grid().pi0, th0 = m.grid().th0, rmh = m.grid().rmh;
    const auto th3d = m.state().th3d, pp3d = m.state().pp3d, rho = m.state().rho, prs = m.state().prs;
    const auto q3d = m.state().q3d;
    const Real pi = Real(std::pow(0.95, 287.04 / 1005.7));
    Kokkos::parallel_for(Kokkos::RangePolicy<ExeSpace>(b.kb, b.ke + 1), KOKKOS_LAMBDA(int k) { rmh(k) = 1.0_r; th0(k) = 290.0_r; pi0(k) = pi; });
    Kokkos::parallel_for(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
      for (int n = 1; n <= numq; ++n) q3d(i, j, k, n) = 0.0_r;
      q3d(i, j, k, nqv) = 9.3e-3_r;
      q3d(i, j, k, nqr) = 2.0e-6_r;
      q3d(i, j, k, nncr) = 1.5e2_r;
      th3d(i, j, k) = pp3d(i, j, k) = 0.0_r;
      prs(i, j, k) = 0.95e5_r;
      rho(i, j, k) = 0.95e5_r / ((287.04_r + 461.5_r * 9.3e-3_r) * 290.0_r * pi);
    });
    MorrisonProcess p;
    p.initialize(m);
    for (int n = 0; n < 200; ++n) p.adjust(m);
    const auto q = m.state().q3d.to_host();
    const auto th = m.state().th3d.to_host(), pp = m.state().pp3d.to_host();
    double dt = 0, dq = 0;
    for (int k = 1; k <= b.nk; ++k) {
      dt += (290.0 + double(th(1, 1, k))) * (double(pi) + double(pp(1, 1, k))) - 290.0 * double(pi);
      dq += double(q(1, 1, k, nqv)) - double(9.3e-3_r);
    }
    INFO("fix_mp_rounding = " << fix << ", mean change of temperature " << dt / b.nk << " K, of vapour " << dq / b.nk);
    REQUIRE(dq > 0);
    const double heat = dt / dq;    // -(latent heat - Rv T)/cv, about -3200 K; without the option about -10 K in single precision
    if (fix || sizeof(Real) == 8) REQUIRE(heat == Approx(-3200).epsilon(0.05));
    else REQUIRE(heat > -2000);
  }
}

TEST_CASE("Rain falls with the speed that rain_fall selects", "[morrison]") {
  // rain in the lowest level only, in supersaturated air, where none evaporates: what it loses in a short step has fallen out
  struct Case { const char* irain; const char* fall; double dv, speed, number; };   // speeds of mass and number
  const double c = std::sqrt(1.225 / 1.15);
  for (const Case& x : {Case{"0", "0", 80, 0, 0}, Case{"0", "1", 80, 0.28, 0.18}, Case{"0", "1", 300, 1.6, 0.95},
                        Case{"1", "1", 80, c * (9.65 - 10.3 * std::pow(1 + 0.048 / 1.8171206, -4)), 0.001},
                        Case{"1", "1", 500, c * (9.65 - 10.3 * std::pow(1 + 0.3 / 1.8171206, -4)), c * (9.65 - 10.3 / (1 + 0.3 / 1.8171206))},
                        // Beard's speeds, integrated over the exponential spectrum outside cm1k
                        Case{"0", "2", 40, 0.223, 0.027}, Case{"0", "2", 100, 0.801, 0.128}, Case{"1", "2", 200, 1.766, 0.346}, Case{"0", "2", 1200, 7.061, 2.413},
                        Case{"0", "2", 4000, 9.1 * std::pow(1.0837 / 1.15, 0.54), 5.33}}) {
    Namelist nl = moist_case();
    nl.set("irain", x.irain);
    nl.set("rain_fall", x.fall);
    const Config cfg = Config::from_namelist(nl);
    Model m(cfg, testing::decomp(cfg.nx, cfg.ny));
    const auto& b = m.grid().b;
    const auto pi0 = m.grid().pi0, th0 = m.grid().th0, rmh = m.grid().rmh;
    const auto th3d = m.state().th3d, pp3d = m.state().pp3d, rho = m.state().rho, prs = m.state().prs;
    const auto q3d = m.state().q3d;
    const Real qr = 1.0e-6_r, mass = Real(3.14159265 / 6 * 997 * std::pow(x.dv * 1e-6, 3));
    const Real t = 295.0_r, p = 1.15_r * 287.04_r * 295.0_r;
    const Real es = 611.2_r * std::exp(17.67_r * (t - 273.15_r) / (t - 29.65_r)), qv = 1.01_r * 0.62197_r * es / (p - es);
    Kokkos::parallel_for(Kokkos::RangePolicy<ExeSpace>(b.kb, b.ke + 1), KOKKOS_LAMBDA(int k) { rmh(k) = 1.0_r; th0(k) = t; pi0(k) = 1.0_r; });
    Kokkos::parallel_for(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
      for (int n = 1; n <= numq; ++n) q3d(i, j, k, n) = 0.0_r;
      q3d(i, j, k, nqv) = qv;
      if (k == 1) { q3d(i, j, k, nqr) = qr; q3d(i, j, k, nncr) = qr / mass; }
      prs(i, j, k) = p;
      rho(i, j, k) = 1.15_r;
      th3d(i, j, k) = pp3d(i, j, k) = 0.0_r;
    });
    MorrisonProcess proc;
    proc.initialize(m);
    proc.adjust(m);
    const auto q = m.state().q3d.to_host();
    const double levels = m.grid().dz / m.dt();
    const double speed = (1 - double(q(1, 1, 1, nqr)) / qr) * levels, number = (1 - double(q(1, 1, 1, nncr)) * mass / qr) * levels;
    INFO("irain " << x.irain << " rain_fall " << x.fall << " diameter " << x.dv << " speeds " << speed << " " << number);
    if (x.speed == 0) REQUIRE(speed > 0.7);                        // Morrison's 842*D**0.8
    else {
      REQUIRE(speed == Approx(x.speed).epsilon(0.03));
      REQUIRE(number == Approx(x.number).epsilon(0.03).margin(0.01));
    }
  }
}

TEST_CASE("rain_vent = 0 leaves the evaporation of drops at rest", "[morrison]") {
  // rain in clear air of 80% relative humidity, one step: the vapour gained with and without ventilation
  for (const double dv : {100.0, 200.0, 500.0}) {
    double gain[2];
    const Real t = 295.0_r, p = 1.0e5_r, rh0 = p/(287.04_r*t);
    for (int vent : {0, 1}) {
      Namelist nl = moist_case();
      nl.set("rain_vent", std::to_string(vent));
      const Config cfg = Config::from_namelist(nl);
      Model m(cfg, testing::decomp(cfg.nx, cfg.ny));
      const auto& b = m.grid().b;
      const auto pi0 = m.grid().pi0, th0 = m.grid().th0, rmh = m.grid().rmh;
      const auto th3d = m.state().th3d, pp3d = m.state().pp3d, rho = m.state().rho, prs = m.state().prs;
      const auto q3d = m.state().q3d;
      const Real qr = 1.0e-5_r, mass = Real(3.14159265/6*997*std::pow(dv*1e-6, 3));
      const Real es = 611.2_r*std::exp(17.67_r*(t-273.15_r)/(t-29.65_r)), qv = 0.8_r*0.62197_r*es/(p-es);
      Kokkos::parallel_for(Kokkos::RangePolicy<ExeSpace>(b.kb, b.ke + 1), KOKKOS_LAMBDA(int k) { rmh(k) = 1.0_r; th0(k) = t; pi0(k) = 1.0_r; });
      Kokkos::parallel_for(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
        for (int n = 1; n <= numq; ++n) q3d(i, j, k, n) = 0.0_r;
        q3d(i, j, k, nqv) = qv; q3d(i, j, k, nqr) = qr; q3d(i, j, k, nncr) = qr/mass;
        prs(i, j, k) = p; rho(i, j, k) = rh0; th3d(i, j, k) = pp3d(i, j, k) = 0.0_r;
      });
      MorrisonProcess proc;
      proc.initialize(m);
      proc.adjust(m);
      const auto q = m.state().q3d.to_host();
      gain[vent] = double(q(1, 1, 5, nqv))-double(qv);
    }
    // the ratio of the formulas, integrated over the exponential spectrum: Pr. and K., as in the scheme
    const double T = t, mu = 1.496e-6*std::pow(T, 1.5)/(T+120), d = 8.794e-5*std::pow(T, 1.81)/double(p), sc = mu/(double(rh0)*d);
    const double a = 841.99667*std::pow(85000/(287.04*273.15)/double(rh0), 0.54), lam = 1.8171206/(dv*1e-6);
    const double expect = 0.78+0.308*std::sqrt(a*double(rh0)/mu)*std::cbrt(sc)*std::tgamma(2.9)/std::pow(lam, 0.9);
    INFO("diameter " << dv << " gains " << gain[0] << " " << gain[1] << " ratio expected " << expect);
    REQUIRE(gain[0] > 0);
    REQUIRE(gain[1]/gain[0] == Approx(expect).epsilon(0.05));
  }
}

TEST_CASE("Droplets fall and turn into drizzle as drop_fall, drop_law, auto_nd and auto_fac say", "[morrison]") {
  // cloud water in the lowest level only: what reaches the ground in one step, and the drizzle that forms
  struct Result { double ground, drizzle, drops; };
  const auto run = [](const char* nd, std::initializer_list<std::pair<const char*, const char*>> options) {
    Namelist nl = moist_case();
    nl.set("irain", "0");
    nl.set("ndcnst", nd);
    for (const auto& [n, v] : options) nl.set(n, v);
    const Config cfg = Config::from_namelist(nl);
    Model m(cfg, testing::decomp(cfg.nx, cfg.ny));
    const auto& b = m.grid().b;
    const auto pi0 = m.grid().pi0, th0 = m.grid().th0, rmh = m.grid().rmh;
    const auto th3d = m.state().th3d, pp3d = m.state().pp3d, rho = m.state().rho, prs = m.state().prs;
    const auto q3d = m.state().q3d;
    const Real t = 285.0_r, p = 1.15_r * 287.04_r * 285.0_r;
    const Real es = 611.2_r * std::exp(17.67_r * (t - 273.15_r) / (t - 29.65_r)), qv = 0.62197_r * es / (p - es);
    Kokkos::parallel_for(Kokkos::RangePolicy<ExeSpace>(b.kb, b.ke + 1), KOKKOS_LAMBDA(int k) { rmh(k) = 1.0_r; th0(k) = t; pi0(k) = 1.0_r; });
    Kokkos::parallel_for(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
      for (int n = 1; n <= numq; ++n) q3d(i, j, k, n) = 0.0_r;
      q3d(i, j, k, nqv) = qv;
      if (k == 1) q3d(i, j, k, nqc) = 5.0e-4_r;
      prs(i, j, k) = p;
      rho(i, j, k) = 1.15_r;
      th3d(i, j, k) = pp3d(i, j, k) = 0.0_r;
    });
    MorrisonProcess proc;
    proc.initialize(m);
    proc.adjust(m);
    return Result{double(m.fields().f2.at("rain").to_host()(1, 1)), double(m.state().q3d.to_host()(1, 1, 1, nqr)), double(m.state().q3d.to_host()(1, 1, 1, nncr))};
  };
  const Result stock = run("100", {});
  REQUIRE(stock.ground > 0);
  REQUIRE(stock.drizzle > 0);
  const Result same = run("100", {{"drop_fall", "1.0"}, {"auto_fac", "1.0"}, {"auto_nd", "0.0"}, {"drop_law", "0"}});
  REQUIRE(same.ground == stock.ground);
  REQUIRE(same.drizzle == stock.drizzle);
  // only droplets fall
  const Result fall = run("100", {{"auto_fac", "0.0"}});
  REQUIRE(fall.drizzle == 0);
  REQUIRE(run("100", {{"auto_fac", "0.0"}, {"drop_fall", "2.0"}}).ground == Approx(2 * fall.ground).epsilon(0.01));
  REQUIRE(run("100", {{"auto_fac", "0.0"}, {"drop_fall", "0.0"}}).ground == 0);
  // the lognormal spectrum: speed proportional to N**(-2/3)
  const Result few = run("25", {{"auto_fac", "0.0"}, {"drop_law", "1"}});
  REQUIRE(run("200", {{"auto_fac", "0.0"}, {"drop_law", "1"}, {"drop_fall", "4.0"}}).ground == Approx(few.ground).epsilon(0.002));
  // autoconversion
  REQUIRE(run("100", {{"auto_fac", "2.0"}}).drizzle == Approx(2 * stock.drizzle).epsilon(0.05));
  // same bits at any droplet number; at 5 per cm3 droplets are heavier than a new drizzle drop, and limit the number of these without auto_nd
  const Result fixed = run("500", {{"auto_nd", "63.0"}, {"drop_fall", "0.0"}}), heavy = run("5", {{"auto_nd", "63.0"}, {"drop_fall", "0.0"}});
  REQUIRE(fixed.drizzle > 0);
  REQUIRE(fixed.drops > 0);
  REQUIRE(heavy.drizzle == fixed.drizzle);
  REQUIRE(heavy.drops == fixed.drops);
  REQUIRE(heavy.ground == fixed.ground);
}
