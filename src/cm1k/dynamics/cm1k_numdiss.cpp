// Port of numdiss.F (cm1-ucla): see cm1k_numdiss.hpp. The order of the operations is the Fortran's, which adds the
// contributions of the faces to the cells around them; here each cell collects them in the same order.
#include "dynamics/cm1k_numdiss.hpp"
#include "driver/cm1k_model.hpp"

#include <stdexcept>

namespace cm1k {

using namespace transport;
using Rates = DissipationRates;

namespace {

constexpr Real c60 = 1.0_r/60.0_r;

// 5th and 3rd differences at a face
template <typename L> KOKKOS_FORCEINLINE_FUNCTION Real diff5(const L& l) {
  return -l(-2)+5.0_r*l(-1)-10.0_r*l(0)+10.0_r*l(1)-5.0_r*l(2)+l(3);
}
template <typename L> KOKKOS_FORCEINLINE_FUNCTION Real diff3(const L& l) { return l(2)-3.0_r*l(1)+3.0_r*l(0)-l(-1); }

struct Parts {
  Real lin = 0.0_r, nl = 0.0_r;
  KOKKOS_FORCEINLINE_FUNCTION void add(Real f, const Parts& p) { lin = lin+f*p.lin; nl = nl+f*p.nl; }
  KOKKOS_FORCEINLINE_FUNCTION void add(Real f, Real h, const Parts& p) { lin = lin+f*(p.lin*h); nl = nl+f*(p.nl*h); }
};

// What the scheme's flux through a face has in excess of the 6th-order one, times the field's difference there
struct Face {
  Real c = 0.0_r, fd = 0.0_r, d3 = 0.0_r, d5 = 0.0_r;

  template <Scheme S, typename L>
  KOKKOS_FORCEINLINE_FUNCTION static Face horizontal(Real vel, const L& l, double weps, bool skip_zero = false) {
    return {Kokkos::fabs(vel)*c60, hface<S>(vel, l, weps, skip_zero)-vel*flux::centred6(l), diff3(l), diff5(l)};
  }
  // between the levels lev and lev + 1 of lo..hi; no linear part where the scheme has a lower order
  template <Scheme S, typename L>
  KOKKOS_FORCEINLINE_FUNCTION static Face vertical(Real vel, const L& l, int lev, int lo, int hi, Real linear, double weps, bool skip_zero = false) {
    Face f;
    f.fd = vface<S>(vel, l, lev, lo, hi, linear, weps, skip_zero)-vface<Scheme::Centred6>(vel, l, lev, lo, hi, linear, weps);
    if (lev - lo >= 2 && hi - lev >= 3) { f.c = Kokkos::fabs(vel)*c60; f.d3 = diff3(l); f.d5 = diff5(l); }
    return f;
  }
  // of the field itself
  template <typename L> KOKKOS_FORCEINLINE_FUNCTION Parts squared(Real h, const L& l) const {
    return {-h*c*d3*d3, h*(fd+c*d5)*(l(1)-l(0))};
  }
  template <typename L> KOKKOS_FORCEINLINE_FUNCTION Parts squared(const L& l) const {
    return {-c*d3*d3, (fd+c*d5)*(l(1)-l(0))};
  }
};

} // namespace

void NumDiss::initialize(Model& m) {
  m_c = m.config(); m_d = m.decomp(); m_g = m.grid();
  if (m_c.advords != 5 || m_c.advordv != 5) throw std::runtime_error("cm1k: output_cn2 needs 5th-order advection (hadvordrs, vadvordrs, hadvordrv, vadvordrv = 5)");
  if (!m.fields().f3.count("dissten")) throw std::runtime_error("cm1k: output_cn2 needs a sub-grid scheme (sgsmodel = 1 or 2)");
  const auto& b = m_g.b;
  const auto a = [&](const char* n, int h) { return FArray3(n, {1 - h, 1 - h, 1}, {b.ni + h, b.nj + h, b.nk}); };
  const char* const lin[4] = {"epsnum_lin", "chinum_thl_lin", "chinum_qt_lin", "chinum_thlqt_lin"};
  const char* const nl[4] = {"epsnum_nl", "chinum_thl_nl", "chinum_qt_nl", "chinum_thlqt_nl"};
  const char* const sgs[3] = {"chisgs_thl", "chisgs_qt", "chisgs_thlqt"};
  std::vector<HaloField> h;
  for (int n = 0; n < 4; ++n) { m_r.lin[n] = a(lin[n], 0); m_r.nonlin[n] = a(nl[n], 1); h.push_back({m_r.nonlin[n], Stagger::C, 1, kAll, 1, b.nk}); }
  for (int n = 0; n < 3; ++n) m_r.sgs[n] = a(sgs[n], 0);
  for (const auto* x : {&m_r.lin, &m_r.nonlin}) for (const auto& y : *x) y.fill(0.0_r);
  for (const auto& y : m_r.sgs) y.fill(0.0_r);
  m_halo = HaloExchange("numdiss", m_d, h);
  const auto p = [&](const char* n) { return FArray1(n, {b.kb}, {b.ke}); };
  m_zero = p("zero"); m_one = p("one"); m_aliq = p("aliq"); m_aice = p("aice"); m_thlm = p("thlm"); m_qtm = p("qtm");
  m_zero.fill(0.0_r); m_one.fill(1.0_r);
  const Constants k = m.constants();
  const auto pi0 = m_g.pi0, aliq = m_aliq, aice = m_aice;
  Kokkos::parallel_for("numdiss_latent", Kokkos::RangePolicy<ExeSpace>(1, b.nk + 1), KOKKOS_LAMBDA(int l) {
    aliq(l) = k.xlv/(k.cp*pi0(l));
    aice(l) = k.xls/(k.cp*pi0(l));
  });
  for (int n = 1; n <= m_c.numq; ++n) if (m_c.qname[std::size_t(n - 1)] == "qi") m_nqi = n;
}

bool NumDiss::valid(const Model& m) const { return m.nstep() == 0 || m.nstep() == m_step; }

//---------------------------------------------------------------------------
// numdiss_sgs: chi = 2 K |grad s|^2 in the form of the scalar fluxes of the sub-grid scheme

void NumDiss::add_tendencies(Model& m) {
  const auto& t = m.time();
  m_active = t.due(TimeControl::Tape) || t.due(TimeControl::Diag) || t.due(TimeControl::Hifrq);
  if (!m_active) return;
  m_step = m.nstep();
  const auto& b = m_g.b;
  const int ni = b.ni, nj = b.nj, nk = b.nk, nqv = m_c.nqv, nqc = m_c.nqc, nqi = m_nqi;
  const auto tha = m.state().tha, rho = m.state().rho, rf = m.state().rf;
  const auto qa = m.state().qa;
  const auto khh = m.fields().f3.at("khh").a, khv = m.fields().f3.at("khv").a;
  const auto th0 = m_g.th0, aliq = m_aliq, aice = m_aice, mh = m_g.mh, mf = m_g.mf;
  const Real rdx = m_g.rdx, rdy = m_g.rdy, rdz = m_g.rdz;
  const auto rate = m_r.sgs;
  const FArray3 out[3] = {rate[0], rate[1], rate[2]};
  Kokkos::parallel_for("numdiss_sgs", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    struct Pair { Real thl, qt; };
    const auto at = [&](int ii, int jj, int kk) {
      const Real ql = nqc > 0 ? 0.0_r+qa(ii, jj, kk, nqc) : 0.0_r, qi = nqi > 0 ? 0.0_r+qa(ii, jj, kk, nqi) : 0.0_r;
      const Real qv = nqv > 0 ? qa(ii, jj, kk, nqv) : 0.0_r;
      return Pair{((th0(kk)-phys::th0r)+tha(ii, jj, kk))-aliq(kk)*ql-aice(kk)*qi, qv+ql+qi};
    };
    Real thl = 0.0_r, qt = 0.0_r, thlqt = 0.0_r;
    const Pair here = at(i, j, k);
    const auto add = [&](const Pair& below, const Pair& above, Real kap, Real f) {
      const Real dtl = above.thl-below.thl, dqt = above.qt-below.qt;
      thl = thl+f*(-kap*dtl*dtl);
      qt = qt+f*(-kap*dqt*dqt);
      thlqt = thlqt+f*(-2.0_r*kap*dtl*dqt);
    };
    const auto kx = [&](int ii) {
      return 0.125_r*( rho(ii, j, k)+rho(ii - 1, j, k) )
                    *( (khh(ii, j, k)+khh(ii - 1, j, k))
                      +(khh(ii, j, k + 1)+khh(ii - 1, j, k + 1)) )*rdx*rdx;
    };
    const auto ky = [&](int jj) {
      return 0.125_r*( rho(i, jj, k)+rho(i, jj - 1, k) )
                    *( (khh(i, jj, k)+khh(i, jj - 1, k))
                      +(khh(i, jj, k + 1)+khh(i, jj - 1, k + 1)) )*rdy*rdy;
    };
    const auto kz = [&](int kk) { return khv(i, j, kk)*rdz*mf(kk)*rf(i, j, kk); };
    add(at(i - 1, j, k), here, kx(i), 0.5_r);
    add(here, at(i + 1, j, k), kx(i + 1), 0.5_r);
    add(at(i, j - 1, k), here, ky(j), 0.5_r);
    add(here, at(i, j + 1, k), ky(j + 1), 0.5_r);
    if (k > 1) add(at(i, j, k - 1), here, kz(k), 0.5_r*rdz*mh(k));
    if (k < nk) add(here, at(i, j, k + 1), kz(k + 1), 0.5_r*rdz*mh(k));
    out[0](i, j, k) = -2.0_r*thl/rho(i, j, k);
    out[1](i, j, k) = -2.0_r*qt/rho(i, j, k);
    out[2](i, j, k) = -1.0_r*thlqt/rho(i, j, k);
  });
}

//---------------------------------------------------------------------------
// numdiss_mom: a face at a scalar point belongs to that cell, one at an edge to the four cells around it

template <Scheme S>
void NumDiss::velocities_kernel(const VelocityTransport& a, const State& s) {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const auto lin = m_r.lin[Rates::Eps], nl = m_r.nonlin[Rates::Eps];
  const auto u = s.u3d, v = s.v3d, w = s.w3d, uf = a.f.u, vf = a.f.v, wf = a.f.w;
  const auto rho0 = a.f.rho0, rf0 = a.f.rf0, mh = a.f.mh, c2 = a.c2;
  const Real rdx = a.f.rdx, rdy = a.f.rdy, rdz = a.f.rdz;
  const double weps = a.weps;
  // u: x faces at (i, j), y faces at the corners, z faces above and below the u points
  Kokkos::parallel_for("numdiss_u", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Parts sum;
    {
      const Real vel = 0.5_r*(rho0(k)*uf(i, j, k)+rho0(k)*uf(i + 1, j, k));
      const Pencil p(u.at(i, j, k), 1);
      sum.add(1.0_r, Face::horizontal<S>(vel, After{p}, weps).squared(rdx, After{p}));
    }
    for (int jj = j; jj <= j + 1; ++jj)
      for (int ii = i; ii <= i + 1; ++ii) {
        const Real vel = 0.5_r*(rho0(k)*vf(ii, jj, k)+rho0(k)*vf(ii - 1, jj, k));
        const Pencil p(u.at(ii, jj, k), u.stride_j());
        sum.add(0.25_r, Face::horizontal<S>(vel, Before{p}, weps).squared(rdy, Before{p}));
      }
    const Real hz = rdz*mh(k);
    for (int kk = Kokkos::max(k, 2); kk <= Kokkos::min(k + 1, nk); ++kk)
      for (int ii = i; ii <= i + 1; ++ii) {
        const Real vel = 0.5_r*(rf0(kk)*wf(ii, j, kk)+rf0(kk)*wf(ii - 1, j, kk));
        const Pencil p(u.at(ii, j, kk), u.stride_k(), kk, 1, nk);
        sum.add(0.25_r, hz, Face::vertical<S>(vel, Before{p}, kk - 1, 1, nk, a.linear(kk, vel, p[-1], p[0]), weps).squared(Before{p}));
      }
    lin(i, j, k) = sum.lin;
    nl(i, j, k) = sum.nl;
  });
  Kokkos::parallel_for("numdiss_v", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Parts sum{lin(i, j, k), nl(i, j, k)};
    for (int jj = j; jj <= j + 1; ++jj)
      for (int ii = i; ii <= i + 1; ++ii) {
        const Real vel = 0.5_r*(rho0(k)*uf(ii, jj, k)+rho0(k)*uf(ii, jj - 1, k));
        const Pencil p(v.at(ii, jj, k), 1);
        sum.add(0.25_r, Face::horizontal<S>(vel, Before{p}, weps).squared(rdx, Before{p}));
      }
    {
      const Real vel = 0.5_r*(rho0(k)*vf(i, j, k)+rho0(k)*vf(i, j + 1, k));
      const Pencil p(v.at(i, j, k), v.stride_j());
      sum.add(1.0_r, Face::horizontal<S>(vel, After{p}, weps).squared(rdy, After{p}));
    }
    const Real hz = rdz*mh(k);
    for (int kk = Kokkos::max(k, 2); kk <= Kokkos::min(k + 1, nk); ++kk)
      for (int jj = j; jj <= j + 1; ++jj) {
        const Real vel = 0.5_r*(rf0(kk)*wf(i, jj, kk)+rf0(kk)*wf(i, jj - 1, kk));
        const Pencil p(v.at(i, jj, kk), v.stride_k(), kk, 1, nk);
        sum.add(0.25_r, hz, Face::vertical<S>(vel, Before{p}, kk - 1, 1, nk, a.linear(kk, vel, p[-1], p[0]), weps).squared(Before{p}));
      }
    lin(i, j, k) = sum.lin;
    nl(i, j, k) = sum.nl;
  });
  // w: half of what is at a w level goes to each of the two cells that it separates
  Kokkos::parallel_for("numdiss_w", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Parts sum{lin(i, j, k), nl(i, j, k)};
    for (int kk = Kokkos::max(k, 2); kk <= Kokkos::min(k + 1, nk); ++kk) {
      const Real cc2 = c2(kk), cc1 = 1.0_r-cc2;
      for (int ii = i; ii <= i + 1; ++ii) {
        const Real vel = cc2*(rho0(kk)*uf(ii, j, kk))+cc1*(rho0(kk - 1)*uf(ii, j, kk - 1));
        const Pencil p(w.at(ii, j, kk), 1);
        sum.add(0.25_r, Face::horizontal<S>(vel, Before{p}, weps).squared(rdx, Before{p}));
      }
    }
    for (int kk = Kokkos::max(k, 2); kk <= Kokkos::min(k + 1, nk); ++kk) {
      const Real cc2 = c2(kk), cc1 = 1.0_r-cc2;
      for (int jj = j; jj <= j + 1; ++jj) {
        const Real vel = cc2*(rho0(kk)*vf(i, jj, kk))+cc1*(rho0(kk - 1)*vf(i, jj, kk - 1));
        const Pencil p(w.at(i, jj, kk), w.stride_j());
        sum.add(0.25_r, Face::horizontal<S>(vel, Before{p}, weps).squared(rdy, Before{p}));
      }
    }
    const Real below = k == 1 ? 0.0_r : rf0(k)*wf(i, j, k), above = k == nk ? 0.0_r : rf0(k + 1)*wf(i, j, k + 1);
    const Real vel = 0.5_r*(below+above);
    const Pencil p(w.at(i, j, k), w.stride_k(), k, 1, nk + 1);
    sum.add(1.0_r, Face::vertical<S>(vel, After{p}, k, 1, nk + 1, vel*0.5_r*(p[0]+p[1]), weps).squared(rdz*mh(k), After{p}));
    lin(i, j, k) = sum.lin;
    nl(i, j, k) = sum.nl;
  });
}

void NumDiss::velocities(const VelocityTransport& a, const State& s) {
  with_scheme(5, m_c.advwenov, phys::nrkmax, [&](auto scheme) { velocities_kernel<decltype(scheme)::value>(a, s); });
}

//---------------------------------------------------------------------------
// numdiss_scalar: products of the flux of one scalar with the differences of theta_l and q_t

namespace {
struct Product {
  FArray3 phi;                 // theta_l or q_t
  FArray1 cf;                  // times this
  FArray3 lin, nl;             // is added to these
  Real wt;                     // times 1 or -1
};
template <int N> struct Products { Product p[N]; };
} // namespace

// All products of one scalar in one kernel, so that its fluxes are computed once. The order in each sum is the Fortran's.
template <Scheme S, int N, typename Pairs>
void NumDiss::scalar_kernel(const ScalarTransport& a, double weps, bool pdefweno, const FArray1& offset, const FArray3& s, const Pairs& pairs) {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const Real rdz = a.f.rdz;
  const bool pdef = a.pdef;
  Kokkos::parallel_for("numdiss_scalar", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Stencil q(s.at(i, j, k), s.stride_j(), s.stride_k(), k, 1, nk);
    for (int n = 0; n < 7; ++n) {
      q.x.v[n] = offset(k)+q.x.v[n];
      q.y.v[n] = offset(k)+q.y.v[n];
      q.z.v[n] = offset(Kokkos::min(Kokkos::max(k+n-3, 1), nk))+q.z.v[n];
    }
    const auto m = a.f.faces(i, j, k);
    const Face xw = Face::horizontal<S>(m.xw, Before{q.x}, weps, pdef), xe = Face::horizontal<S>(m.xe, After{q.x}, weps, pdef);
    const Face ys = Face::horizontal<S>(m.ys, Before{q.y}, weps, pdef), yn = Face::horizontal<S>(m.yn, After{q.y}, weps, pdef);
    Face zb, zt;
    if (k > 1) zb = Face::vertical<S>(m.zb, Before{q.z}, k - 1, 1, nk, m.zb*(a.c1(k)*q.z[-1]+a.c2(k)*q.z[0]), weps, pdefweno);
    if (k < nk) zt = Face::vertical<S>(m.zt, After{q.z}, k, 1, nk, m.zt*(a.c1(k + 1)*q.z[0]+a.c2(k + 1)*q.z[1]), weps, pdefweno);
    for (int n = 0; n < N; ++n) {
      const Product& p = pairs.p[n];
      const Stencil f(p.phi.at(i, j, k), p.phi.stride_j(), p.phi.stride_k(), k, 1, nk);
      Pencil z = f.z;
      for (int o = 0; o < 7; ++o) z.v[o] = p.cf(Kokkos::min(Kokkos::max(k+o-3, 1), nk))*z.v[o];
      const Real cf = p.cf(k), hx = 0.5_r*p.wt*a.f.rdx, hy = 0.5_r*p.wt*a.f.rdy, half = 0.5_r*p.wt, hz = rdz*a.f.mh(k);
      Real lin = p.lin(i, j, k), nl = p.nl(i, j, k);
      const auto across = [&](Real h, const Face& e, const auto& l) {
        lin = lin+(-h*e.c*e.d3*(cf*diff3(l)));
        nl = nl+h*(e.fd+e.c*e.d5)*(cf*(l(1)-l(0)));
      };
      const auto up = [&](const Face& e, const auto& l) {
        lin = lin+(-half*e.c*e.d3*diff3(l))*hz;
        nl = nl+(half*(e.fd+e.c*e.d5)*(l(1)-l(0)))*hz;
      };
      across(hx, xw, Before{f.x});
      across(hx, xe, After{f.x});
      across(hy, ys, Before{f.y});
      across(hy, yn, After{f.y});
      if (k > 1) up(zb, Before{z});
      if (k < nk) up(zt, After{z});
      p.lin(i, j, k) = lin;
      p.nl(i, j, k) = nl;
    }
  });
}

// numdiss_pdef and nd_pdadd: what the positive-definite limiter changes, times the departure from the horizontal mean
template <Scheme S>
void NumDiss::limiter_kernel(const ScalarTransport& a, double weps, bool pdefweno, Real dt, const Levels& lev, const FArray3& s, const FArray3& s0,
                             const FArray1& alat, bool condensate, const DynScratch& w) {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk, k1 = lev.k1, k2 = lev.k2;
  const auto mx = w.w2, my = w.w3, mz = w.w4, thl = w.w6, qt = w.w7;
  const auto thlm = m_thlm, qtm = m_qtm;
  const auto rthl = m_r.nonlin[Rates::Thl], rqt = m_r.nonlin[Rates::Qt], rtq = m_r.nonlin[Rates::ThlQt];
  const Real rdt = 1.0_r/dt;
  const int sj = mx.stride_j(), sk = mx.stride_k();
  Kokkos::parallel_for("numdiss_limiter", box3(1, ni, 1, nj, k1, k2), KOKKOS_LAMBDA(int i, int j, int k) {
    const auto m = a.f.faces(i, j, k);
    const Stencil q(s.at(i, j, k), s.stride_j(), s.stride_k(), k, 1, nk);
    auto t = a.terms<S>(k, q, m, weps, pdefweno);
    Real pd = -(t.x+t.y);
    pd = pd-t.z;
    const Real *const px = mx.at(i, j, k), *const py = my.at(i, j, k), *const pz = mz.at(i, j, k);
    Real dx, dy, dz;
    const bool cx = pdef_gather([&](int o) { return px[o]; }, dx);
    const bool cy = pdef_gather([&](int o) { return py[o*sj]; }, dy);
    const bool cz = pdef_gather([&](int o) { return (k+o < k1 || k+o > k2) ? 0.0_r : pz[o*sk]; }, dz);
    const Real sc = q.x[0], start = a.rho0(k)*s0(i, j, k);
    if (cx) t.x = (*px+dx-start)*rdt-sc*(m.xe-m.xw)*a.f.rdx;
    if (cy) t.y = (*py+dy-start)*rdt-sc*(m.yn-m.ys)*a.f.rdy;
    if (cz) t.z = (*pz+dz-start)*rdt-sc*(m.zt-m.zb)*a.f.rdz*a.f.mh(k);
    pd = pd+(t.x+t.y)+t.z;
    const Real dthl = thl(i, j, k)-thlm(k), dqt = qt(i, j, k)-qtm(k);
    if (condensate) {
      rthl(i, j, k) = rthl(i, j, k)+(-1.0_r*alat(k)*dthl*pd);
      rtq(i, j, k) = rtq(i, j, k)+(-1.0_r*alat(k)*dqt*pd);
    }
    rqt(i, j, k) = rqt(i, j, k)+dqt*pd;
    rtq(i, j, k) = rtq(i, j, k)+dthl*pd;
  });
}

void NumDiss::level_means(const FArray3& thl, const FArray3& qt) {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  std::vector<ExactSum> sum(std::size_t(nk)*2);
  ExactSum::check_terms(std::int64_t(ni)*nj);
  for (int k = 1; k <= nk; ++k) {
    auto &t = sum[std::size_t(k - 1)*2], &q = sum[std::size_t(k - 1)*2 + 1];
    Kokkos::parallel_reduce("numdiss_means", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j, std::int64_t& th, std::int64_t& tl, std::int64_t& qh, std::int64_t& ql) {
      const double x = thl(i, j, k), y = qt(i, j, k);
      if (x > -4096.0 && x < 4096.0) ExactSum::add(x, th, tl);      // a NaN stops the run elsewhere
      if (y > -4096.0 && y < 4096.0) ExactSum::add(y, qh, ql);
    }, t.hi, t.lo, q.hi, q.lo);
  }
  allreduce(m_d, sum);
  const double points = double(m_c.nx)*double(m_c.ny);
  const auto a = m_thlm.to_host(), b = m_qtm.to_host();
  for (int k = 1; k <= nk; ++k) { a(k) = Real(sum[std::size_t(k - 1)*2].value()/points); b(k) = Real(sum[std::size_t(k - 1)*2 + 1].value()/points); }
  m_thlm.deep_copy_from(a);
  m_qtm.deep_copy_from(b);
}

void NumDiss::theta(const ScalarTransport& a, double weps, const FArray1& thoff, const State& s, const DynScratch& w) {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk, nqv = m_c.nqv, nqc = m_c.nqc, nqi = m_nqi;
  // numdiss_snap: theta_l (less th0r) and q_t of the fields that this stage advects, with their halos
  const auto thl = w.w6, qt = w.w7, th3d = s.th3d;
  const auto q3d = s.q3d;
  const auto aliq = m_aliq, aice = m_aice;
  Kokkos::parallel_for("numdiss_snap", box3(-2, ni + 3, -2, nj + 3, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real ql = nqc > 0 ? 0.0_r+q3d(i, j, k, nqc) : 0.0_r, qi = nqi > 0 ? 0.0_r+q3d(i, j, k, nqi) : 0.0_r;
    const Real qv = nqv > 0 ? q3d(i, j, k, nqv) : 0.0_r;
    thl(i, j, k) = (thoff(k)+th3d(i, j, k))-aliq(k)*ql-aice(k)*qi;
    qt(i, j, k) = qv+ql+qi;
  });
  level_means(thl, qt);
  for (int n : {int(Rates::Thl), int(Rates::Qt), int(Rates::ThlQt)}) { m_r.lin[n].fill(0.0_r); m_r.nonlin[n].fill(0.0_r); }
  const Products<2> p{{{thl, m_one, m_r.lin[Rates::Thl], m_r.nonlin[Rates::Thl], 1.0_r}, {qt, m_one, m_r.lin[Rates::ThlQt], m_r.nonlin[Rates::ThlQt], 1.0_r}}};
  with_scheme(5, m_c.advwenos, phys::nrkmax, [&](auto scheme) { scalar_kernel<decltype(scheme)::value, 2>(a, weps, false, thoff, th3d, p); });
}

void NumDiss::species(int n, const ScalarTransport& a, double weps, bool pdefweno, Real dt, const Levels& lev, const State& s, const DynScratch& w) {
  const bool vapour = n == m_c.nqv;
  if (!vapour && n != m_c.nqc && n != m_nqi) return;
  const FArray1 alat = n == m_nqi ? m_aice : m_aliq;
  const auto thl = w.w6, qt = w.w7;
  const auto q = cm1k::species(s.q3d, n), q0 = cm1k::species(s.qa, n);
  const auto &lin = m_r.lin, &nl = m_r.nonlin;
  const int T = Rates::Thl, Q = Rates::Qt, X = Rates::ThlQt;
  with_scheme(5, m_c.advwenos, phys::nrkmax, [&](auto scheme) {
    constexpr Scheme S = decltype(scheme)::value;
    if (vapour) {
      const Products<2> p{{{qt, m_one, lin[Q], nl[Q], 1.0_r}, {thl, m_one, lin[X], nl[X], 1.0_r}}};
      scalar_kernel<S, 2>(a, weps, pdefweno, m_zero, q, p);
    } else {
      const Products<4> p{{{thl, alat, lin[T], nl[T], -1.0_r}, {qt, m_one, lin[Q], nl[Q], 1.0_r}, {thl, m_one, lin[X], nl[X], 1.0_r}, {qt, alat, lin[X], nl[X], -1.0_r}}};
      scalar_kernel<S, 4>(a, weps, pdefweno, m_zero, q, p);
    }
    limiter_kernel<S>(a, weps, pdefweno, dt, lev, q, q0, alat, !vapour, w);
  });
}

// numdiss_finish: epsilon = -D/rho0, chi = -2 D/rho0, of the covariance -D/rho0
void NumDiss::finish() {
  const auto rho0 = m_g.rho0;
  for (int n = 0; n < 4; ++n) {
    const auto lin = m_r.lin[n], nl = m_r.nonlin[n];
    const Real fac = n == Rates::Thl || n == Rates::Qt ? -2.0_r : -1.0_r;
    Kokkos::parallel_for("numdiss_finish", box3(1, m_g.b.ni, 1, m_g.b.nj, 1, m_g.b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
      lin(i, j, k) = fac*lin(i, j, k)/rho0(k);
      nl(i, j, k) = fac*nl(i, j, k)/rho0(k);
    });
  }
  m_halo.exchange();
  m_active = false;
}

const OpticalTurbulence::Name OpticalTurbulence::names[10] = {
    {"ct2", "theta_l structure parameter, total dissipation", "K^2 m^-2/3"},
    {"cq2", "q_t structure parameter, total dissipation", "kg^2/kg^2 m^-2/3"},
    {"ctq", "theta_l-q_t structure parameter, total dissipation", "K kg/kg m^-2/3"},
    {"cn2vis", "Cn2 at 0.55 micron, total (subgrid+numerical) dissipation", "m^-2/3"},
    {"cn2rf", "Cn2 radio refractivity, total (subgrid+numerical) dissip.", "m^-2/3"},
    {"cn2vis_sgs", "Cn2 at 0.55 micron, subgrid dissipation only", "m^-2/3"},
    {"cn2rf_sgs", "Cn2 radio refractivity, subgrid dissipation only", "m^-2/3"},
    {"ct2_sgs", "theta_l structure parameter, subgrid dissipation only", "K^2 m^-2/3"},
    {"cq2_sgs", "q_t structure parameter, subgrid dissipation only", "kg^2/kg^2 m^-2/3"},
    {"ctq_sgs", "theta_l-q_t structure parameter, subgrid dissipation only", "K kg/kg m^-2/3"}};

OpticalTurbulence NumDiss::optical(Model& m) const {
  const auto& s = m.state();
  const Constants k = m.constants();
  OpticalTurbulence o{m_r, m.fields().f3.at("dissten").a, s.tha, s.ppi, s.prs, {}, {}, m_g.th0, m_g.pi0, k.xlv, k.cp, k.eps, m_g.b.nk, m_c.nqv > 0, m_c.nqc > 0};
  if (o.moist) o.qv = cm1k::species(s.qa, m_c.nqv);
  if (o.cloud) o.qc = cm1k::species(s.qa, m_c.nqc);
  return o;
}

} // namespace cm1k
