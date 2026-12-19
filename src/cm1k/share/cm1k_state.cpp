#include "cm1k_state.hpp"

#include <algorithm>

namespace cm1k {

void Grid::allocate(const Bounds& bb) {
  b = bb;
  auto col = [&](const char* n, int extra = 0) { return FArray1(n, {b.kb}, {b.ke + extra}); };
  zh = col("zh"); mh = col("mh"); rmh = col("rmh"); c1 = col("c1"); c2 = col("c2");
  zf = col("zf", 1); mf = col("mf", 1); rmf = col("rmf", 1);
  pi0 = col("pi0"); th0 = col("th0"); rho0 = col("rho0"); prs0 = col("prs0"); thv0 = col("thv0");
  rth0 = col("rth0"); qv0 = col("qv0"); qc0 = col("qc0"); qi0 = col("qi0");
  rr0 = col("rr0"); rf0 = col("rf0"); rrf0 = col("rrf0"); u0 = col("u0"); v0 = col("v0");
  tauh = col("tauh"); taus = col("taus"); tauf = col("tauf", 1);
}

void Grid::set_spacing(Real dx_, Real dy_, Real dz_) {
  dx = dx_; dy = dy_; dz = dz_;
  rdx = 1.0_r / dx; rdy = 1.0_r / dy; rdz = 1.0_r / dz;
}

// param.F (Fornberg 1988): value at x0 from three points, with the Fortran's
// double-precision recurrence (bign = 3, bigm = 1 there; only m = 0 is needed).
void Grid::set_extrapolation_weights() {
  const auto s = zh.to_host(), f = zf.to_host();
  auto weights = [](double x0, const double (&alpha)[4], Real& w1, Real& w2, Real& w3) {
    double delta[4][4] = {};
    delta[0][0] = 1.0;
    double b1 = 1.0;
    for (int n = 1; n <= 3; ++n) {
      double b2 = 1.0;
      for (int nu = 0; nu <= n - 1; ++nu) {
        const double b3 = alpha[n] - alpha[nu];
        b2 = b2 * b3;
        delta[n][nu] = ((alpha[n] - x0) * delta[n - 1][nu]) / b3;
      }
      delta[n][n] = (b1 / b2) * (-(alpha[n - 1] - x0) * delta[n - 1][n - 1]);
      b1 = b2;
    }
    w1 = Real(delta[2][0]); w2 = Real(delta[2][1]); w3 = Real(delta[2][2]);
  };
  const int nk = b.nk;
  {
    const Real d = f(2) - f(1);
    const double a[4] = {s(1) / d, s(2) / d, s(3) / d, s(4) / d};
    weights(f(1) / d, a, cgs1, cgs2, cgs3);
  }
  {
    const Real d = f(nk + 1) - f(nk);
    const double a[4] = {s(nk) / d, s(nk - 1) / d, s(nk - 2) / d, s(nk - 3) / d};
    weights(f(nk + 1) / d, a, cgt1, cgt2, cgt3);
  }
}

void Forcing::allocate(const Bounds& b) {
  auto col = [&](const char* n) { return FArray1(n, {b.kb}, {b.ke}); };
  wprof = col("wprof"); ufrc = col("ufrc"); vfrc = col("vfrc"); thfrc = col("thfrc"); qvfrc = col("qvfrc");
  ug = col("ug"); vg = col("vg");
}

namespace {
struct Alloc {
  const Bounds& b;
  FArray3 operator()(const char* n, int ei = 0, int ej = 0, int ek = 0) const {
    return FArray3(n, {b.ib, b.jb, b.kb}, {b.ie + ei, b.je + ej, b.ke + ek});
  }
  FArray4 q(const char* n, int numq) const {
    return FArray4(n, {b.ib, b.jb, b.kb, 1}, {b.ie, b.je, b.ke, numq});
  }
};
} // namespace

void State::allocate(const Config& c, const Bounds& b) {
  const Alloc a{b};
  ua = a("ua", 1); va = a("va", 0, 1); wa = a("wa", 0, 0, 1);
  ppi = a("ppi"); tha = a("tha"); qa = a.q("qa", c.numq);
  u3d = a("u3d", 1); v3d = a("v3d", 0, 1); w3d = a("w3d", 0, 0, 1);
  pp3d = a("pp3d"); th3d = a("th3d"); q3d = a.q("q3d", c.numq);
  rho = a("rho"); prs = a("prs"); rr = a("rr"); rf = a("rf"); ppx = a("ppx");
  if (c.use_tke()) { tkea = a("tkea", 0, 0, 1); tke3d = a("tke3d", 0, 0, 1); }
  if (c.ptype >= 1) { qpten = a("qpten"); qtten = a("qtten"); qvten = a("qvten"); qcten = a("qcten"); }
}

void Tendencies::allocate(const Config& c, const Bounds& b) {
  const Alloc a{b};
  uten1 = a("uten1", 1); vten1 = a("vten1", 0, 1); wten1 = a("wten1", 0, 0, 1);
  thten1 = a("thten1"); ppten = a("ppten"); qten = a.q("qten", c.numq);
  if (c.use_tke()) tketen = a("tketen", 0, 0, 1);
}

} // namespace cm1k
