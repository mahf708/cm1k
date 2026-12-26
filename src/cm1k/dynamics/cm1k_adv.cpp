// Port of adv.F (advs, advu, advv, advw), pdef.F and wsub (adv_routines.F).
// See cm1k_adv.hpp for what is supported.
#include "dynamics/cm1k_adv.hpp"
#include "dynamics/cm1k_flux.hpp"
#include "share/cm1k_constants.hpp"

#include <algorithm>
#include <stdexcept>
#include <type_traits>

namespace cm1k {

using flux::Pencil;
using flux::Scheme;
using flux::After;
using flux::Before;
using flux::max2;
using flux::min2;
using flux::hface;
using flux::vface;

void DynScratch::allocate(const Bounds& b) {
  w = FArray4("dyn_scratch", {b.ib, b.jb, b.kb, 1}, {b.ie, b.je, b.ke + 1, count});
  FArray3* const a[count] = {&w1, &w2, &w3, &w4, &w5, &w6, &w7, &w8};
  for (int n = 0; n < count; ++n) *a[n] = w.slice(n + 1);
}

namespace {
FArray1 theta_offset(const Grid& g) {
  const FArray1 off("thoff", {g.b.kb}, {g.b.ke});
  const auto th0 = g.th0;
  Kokkos::parallel_for("thoff", Kokkos::RangePolicy<ExeSpace>(g.b.kb, g.b.ke + 1), KOKKOS_LAMBDA(int k) {
    off(k) = th0(k)-phys::th0r;
  });
  return off;
}

// A profile continued linearly to one level above the top
Real above_top(const Grid& g, const FArray1& profile) {
  const auto a = profile.to_host(), zh = g.zh.to_host(), zf = g.zf.to_host();
  const int nk = g.b.nk;
  if (zh(nk) <= zh(nk - 1)) return 0.0_r;       // the grid is not set yet
  return a(nk)+(a(nk)-a(nk - 1))*(zf(nk + 1)-zf(nk))/(zh(nk)-zh(nk - 1));
}
} // namespace

Advection::Advection(const Config& c, const Decomp& d, const Grid& g, const Forcing& f, const DynScratch& w)
  : m_c(c), m_g(g), m_wprof(f.wprof), m_w(w),
    m_pdhalo("pdef", d, {HaloField{w.w2, Stagger::C, 2, kWE, 1, g.b.nk}, HaloField{w.w3, Stagger::C, 2, kSN, 1, g.b.nk}})
{
  if (g.b.nk < 5) throw std::runtime_error("cm1k advection: nk must be at least 5");
  m_thoff = theta_offset(g);
  m_above = {above_top(g, m_thoff), max2(0.0_r, above_top(g, g.qv0)), above_top(g, g.u0), above_top(g, g.v0)};
  m_count = Kokkos::View<int, Device>("limiter_count");
}

namespace {

// f(scheme of this RK stage) as a compile-time constant
template <typename F>
void with_scheme(int order, int advweno, int nrk, const F& f) {
  if (order == 4)                                                   f(std::integral_constant<Scheme, Scheme::Centred4>{});
  else if (order == 6)                                              f(std::integral_constant<Scheme, Scheme::Centred6>{});
  else if (advweno == 1 || (advweno == 2 && nrk == phys::nrkmax))   f(std::integral_constant<Scheme, Scheme::Weno5>{});
  else                                                              f(std::integral_constant<Scheme, Scheme::Upwind5>{});
}

// A scalar around a point: along x, y and z
struct Stencil {
  Pencil x, y, z;
  KOKKOS_FORCEINLINE_FUNCTION Stencil(const Real* p, int sj, int sk, int k, int lo, int hi)
    : x(p, 1), y(p, sj), z(p, sk, k, lo, hi) {}
};

// Mass redistribution of pdefx2/pdefy2/pdefz, written as a gather: the
// Fortran scatters from each negative point s to s-1, s and s+1 in
// increasing s order, so the target t receives (in this order) the
// contribution of source t-1, then t, then t+1. Starting from 0.0 and
// adding in the same order gives the same bits. Returns whether t changes.
template <typename Masses>
KOKKOS_FORCEINLINE_FUNCTION bool pdef_gather(const Masses& d, Real& mass) {
  bool flag = false;
  mass = 0.0_r;
  for (int n = -1; n <= 1; ++n) {   // source at offset n from the target
    const Real dn = d(n);
    if (dn < 0.0_r) {
      const Real foo1 = max2(0.0_r, d(n - 1));
      const Real foo2 = max2(0.0_r, d(n + 1));
      if (foo1 + foo2 > smeps) {
        const Real foo3 = max2(dn, -(foo1+foo2))/(foo1+foo2);
        if (n == -1) {        // target is the source's upper neighbour
          mass = mass+foo2*foo3;
          if (d(0) > smeps) flag = true;
        } else if (n == 0) {
          mass = mass-(foo1+foo2)*foo3;
          flag = true;
        } else {              // target is the source's lower neighbour
          mass = mass+foo1*foo3;
          if (d(0) > smeps) flag = true;
        }
      }
    }
  }
  return flag;
}

// Tendency by the large-scale subsidence profile wprof (wsub).
struct Subsidence {
  bool on, fix_top;
  int nk;
  Real rdz;
  FArray1 wprof, c1, c2, mh, rr0, rf0;
  Real above_top;       // the start profile, or that of lsnudge_tv.dat now, one level above the top; fix_top_subsidence

  // through the w level k at offset n from the pencil's point
  KOKKOS_FORCEINLINE_FUNCTION Real flux(int k, int n, const Pencil& a, Real weps) const {
    using flux::upstrpd;
    if (k <= 1 || k > nk) return 0.0_r;
    if (k < nk && wprof(k) <= 0.0_r)
      return rf0(k)*wprof(k)*upstrpd(a[n + 1], a[n], a[n - 1], weps);
    // as at the faces below; CM1's mean of the top two levels lets differences between them grow
    if (fix_top && k == nk && wprof(k) <= 0.0_r) return rf0(k)*wprof(k)*upstrpd(above_top, a[n], a[n - 1], weps);
    if (k == 2 || k == nk)
      return rf0(k)*wprof(k)*(c1(k)*a[n - 1]+c2(k)*a[n]);
    return rf0(k)*wprof(k)*upstrpd(a[n - 2], a[n - 1], a[n], weps);
  }
  KOKKOS_FORCEINLINE_FUNCTION Real operator()(int k, const Pencil& a, Real weps) const {
    // CM1 has no inflow at the lid
    if (fix_top && k == nk && wprof(k) <= 0.0_r) return -wprof(k)*(above_top-a[0])*rdz*mh(k);
    const Real div = (rf0(k + 1)*wprof(k + 1)-rf0(k)*wprof(k))*rdz*mh(k);
    return ( -(flux(k + 1, 1, a, weps)-flux(k, 0, a, weps))*rdz*mh(k)
             +a[0]*div )*rr0(k);
  }
};

Subsidence subsidence(const Config& c, const Grid& g, const FArray1& wprof, Real above_top) {
  return {c.dolsw, c.fix_top_subsidence != 0, g.b.nk, g.rdz, wprof, g.c1, g.c2, g.mh, g.rr0, g.rf0, above_top};
}

//------------------------------------------------------------------------------
// advs: flux divergences of a scalar at a point
//------------------------------------------------------------------------------

struct ScalarTransport {
  struct Terms { Real x, y, z; };

  MassFlux f;
  Subsidence sub;
  FArray1 c1, c2, rho0, rr0;
  bool pdef;            // the limiter follows; horizontal WENO fluxes are zero where the field is

  template <Scheme S>
  KOKKOS_FORCEINLINE_FUNCTION Terms terms(int k, const Stencil& s, const MassFlux::Faces& m, double weps, bool pdefweno) const {
    const int nk = f.nk;
    Terms t;
    t.x = -(hface<S>(m.xe, After{s.x}, weps, pdef)-hface<S>(m.xw, Before{s.x}, weps, pdef))*f.rdx;
    t.y = -(hface<S>(m.yn, After{s.y}, weps, pdef)-hface<S>(m.ys, Before{s.y}, weps, pdef))*f.rdy;
    const Pencil& z = s.z;
    Real above = 0.0_r, below = 0.0_r;
    if (k < nk) above = vface<S>(m.zt, After{z}, k, 1, nk, m.zt*(c1(k + 1)*z[0]+c2(k + 1)*z[1]), weps, pdefweno);
    if (k > 1)  below = vface<S>(m.zb, Before{z}, k - 1, 1, nk, m.zb*(c1(k)*z[-1]+c2(k)*z[0]), weps, pdefweno);
    if (k == 1)       t.z = -above*f.rdz*f.mh(1);
    else if (k == nk) t.z = +below*f.rdz*f.mh(nk);
    else              t.z = -(above-below)*f.rdz*f.mh(k);
    if (sub.on) t.z = t.z+sub(k, z, Real(weps))*rho0(k);      // so that the limiter includes it
    return t;
  }
  KOKKOS_FORCEINLINE_FUNCTION Real sum(Real ten, const Terms& t, Real s, Real div, int k) const {
    return ten+( (t.x+t.y)+t.z
                +s*div )*rr0(k);
  }
};

KOKKOS_FORCEINLINE_FUNCTION Real advanced(Real start, Real dt, Real ten) {
  const Real x = start+dt*ten;
  return Kokkos::fabs(x) < smeps ? 0.0_r : x;
}

template <Scheme S>
void theta_kernel(const Bounds& b, const ScalarTransport& a, Real dt, double weps, const FArray1& off, const FArray3& th3d,
                  const FArray3& tha, const FArray3& thten1, const FArray3& thterm, const FArray3& out) {
  Kokkos::parallel_for(S == Scheme::Weno5 ? "advance_theta_weno" : "advance_theta", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Stencil s(th3d.at(i, j, k), th3d.stride_j(), th3d.stride_k(), k, 1, a.f.nk);
    for (int n = 0; n < 7; ++n) {       // theta - th0r: less round-off in the differences
      s.x.v[n] = off(k)+s.x.v[n];
      s.y.v[n] = off(k)+s.y.v[n];
      s.z.v[n] = off(Kokkos::min(Kokkos::max(k+n-3, 1), a.f.nk))+s.z.v[n];
    }
    const auto m = a.f.faces(i, j, k);
    const Real ten = thten1(i, j, k)-a.f.velocity_divergence(i, j, k)*thterm(i, j, k);
    out(i, j, k) = advanced(tha(i, j, k), dt,
                            a.sum(ten, a.terms<S>(k, s, m, weps, false), s.x[0], a.f.divergence(m, k), k));
  });
}

// One water species: its new value without limiter corrections, and (a.pdef)
// the masses after each directional update, for the limiter (pdefx1, pdefy1,
// first part of pdefz).
struct Species {
  FArray3 q3d, qa, qten;
  double weps;
  bool pdefweno;                  // vertical WENO flux is zero where the field is zero
  FArray3 out, mx, my, mz;
  Kokkos::View<int*, Device> list;
  Kokkos::View<int, Device> count;        // of the list
  Levels lev;                             // the field is zero at all others

  KOKKOS_FORCEINLINE_FUNCTION Stencil stencil(int i, int j, int k, int nk) const {
    return Stencil(q3d.at(i, j, k), q3d.stride_j(), q3d.stride_k(), k, 1, nk);
  }
};

template <Scheme S, bool Pdef>
void species_kernel(const Bounds& b, const ScalarTransport& a, Real dt, const Species& q) {
  Kokkos::parallel_for(S == Scheme::Weno5 ? "advance_species_weno" : "advance_species", box3(1, b.ni, 1, b.nj, q.lev.k1, q.lev.k2), KOKKOS_LAMBDA(int i, int j, int k) {
    const auto m = a.f.faces(i, j, k);
    const Stencil s = q.stencil(i, j, k, a.f.nk);
    const Real sc = s.x[0], s0 = q.qa(i, j, k);
    const auto t = a.terms<S>(k, s, m, q.weps, q.pdefweno);
    q.out(i, j, k) = advanced(s0, dt, a.sum(q.qten(i, j, k), t, sc, a.f.divergence(m, k), k));
    if constexpr (Pdef) {
      const Real mass = a.rho0(k)*s0;
      q.mx(i, j, k) = mass+dt*( t.x+sc*(m.xe-m.xw)*a.f.rdx );
      q.my(i, j, k) = mass+dt*( t.y+sc*(m.yn-m.ys)*a.f.rdy );
      q.mz(i, j, k) = mass+dt*( t.z+sc*(m.zt-m.zb)*a.f.rdz*a.f.mh(k) );
    }
  });
}

// pdefx2, pdefy2, pdefz. Only points at or next to a negative mass can change.
// They are few: list them, then compute their fluxes again and correct them.
template <Scheme S>
void limiter_kernels(const Bounds& b, const ScalarTransport& a, Real dt, const Species& q) {
  const int k1 = q.lev.k1, k2 = q.lev.k2;   // the masses outside are zero and not stored
  const int ni = b.ni, nj = b.nj, nk = b.nk, sj = q.mx.stride_j(), sk = q.mx.stride_k();
  const auto found = q.count;
  Kokkos::deep_copy(ExeSpace(), found, 0);
  Kokkos::parallel_for("limiter_list", box3(1, ni, 1, nj, k1, k2), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real *const mx = q.mx.at(i, j, k), *const my = q.my.at(i, j, k), *const mz = q.mz.at(i, j, k);
    const Real low = min2(min2(min2(min2(mx[-1], mx[0]), mx[1]), min2(min2(my[-sj], my[0]), my[sj])),
                          min2(mz[0], min2(k > k1 ? mz[-sk] : 0.0_r, k < k2 ? mz[sk] : 0.0_r)));
    if (low < 0.0_r) q.list(Kokkos::atomic_fetch_add(&found(), 1)) = i-1+ni*(j-1+nj*(k-1));   // in any order
  });
  int count = 0;
  Kokkos::deep_copy(count, found);
  if (count == 0) return;
  const Real rdt = 1.0_r/dt;
  Kokkos::parallel_for("limiter", Kokkos::RangePolicy<ExeSpace, Kokkos::IndexType<int>>(0, count), KOKKOS_LAMBDA(int l) {
    const int n = q.list(l), i = n%ni+1, j = n/ni%nj+1, k = n/(ni*nj)+1;
    const Real *const mx = q.mx.at(i, j, k), *const my = q.my.at(i, j, k), *const mz = q.mz.at(i, j, k);
    Real dx, dy, dz;
    const bool cx = pdef_gather([&](int o) { return mx[o]; }, dx);
    const bool cy = pdef_gather([&](int o) { return my[o*sj]; }, dy);
    const bool cz = pdef_gather([&](int o) { return (k+o < k1 || k+o > k2) ? 0.0_r : mz[o*sk]; }, dz);
    if (!(cx || cy || cz)) return;
    const auto m = a.f.faces(i, j, k);
    const Stencil s = q.stencil(i, j, k, nk);
    const Real sc = s.x[0], s0 = q.qa(i, j, k), rho0 = a.rho0(k);
    auto t = a.terms<S>(k, s, m, q.weps, q.pdefweno);
    if (cx) t.x = (*mx+dx-rho0*s0)*rdt
                 -sc*(m.xe-m.xw)*a.f.rdx;
    if (cy) t.y = (*my+dy-rho0*s0)*rdt
                 -sc*(m.yn-m.ys)*a.f.rdy;
    if (cz) t.z = (*mz+dz-rho0*s0)*rdt
                 -sc*(m.zt-m.zb)*a.f.rdz*a.f.mh(k);
    q.out(i, j, k) = advanced(s0, dt, a.sum(q.qten(i, j, k), t, sc, a.f.divergence(m, k), k));
  });
}

ScalarTransport scalar_transport(const Config& c, const Grid& g, const FArray1& wprof, Real above_top, const MassFlux& f, bool pdef) {
  return {f, subsidence(c, g, wprof, above_top), g.c1, g.c2, g.rho0, g.rr0, pdef};
}

//------------------------------------------------------------------------------
// advu, advv, advw: a velocity component's tendency at a point
//------------------------------------------------------------------------------

struct VelocityTransport {
  MassFlux f;
  Subsidence sub;
  FArray1 c1, c2, mf, rr0, rrf0;
  double weps;

  // flux divergence between s levels, given the fluxes through the faces above and below
  KOKKOS_FORCEINLINE_FUNCTION Real vertical(int k, Real above, Real below) const {
    if (k == 1) return -above*f.rdz*f.mh(k);
    if (k == f.nk) return +below*f.rdz*f.mh(k);
    return -(above-below)*f.rdz*f.mh(k);
  }
  // through the w level kk between two s levels with the values lo and hi
  KOKKOS_FORCEINLINE_FUNCTION Real linear(int kk, Real wbar, Real lo, Real hi) const {
    const Real cc2 = c2(kk), cc1 = 1.0_r-cc2;
    return wbar*(cc1*lo+cc2*hi);
  }

  // u (Di = 1) or v (Di = 0), between the cells b = (i-1, j) or (i, j-1) and a = (i, j)
  template <Scheme S, int Di>
  KOKKOS_FORCEINLINE_FUNCTION Real horizontal(int i, int j, int k, const FArray3& vel, Real ten) const {
    constexpr int Dj = 1-Di;
    const int nk = f.nk;
    const Real* const p = vel.at(i, j, k);
    const Pencil x(p, 1), y(p, vel.stride_j()), z(p, vel.stride_k(), k, 1, nk);
    const auto a = f.faces(i, j, k), b = f.faces(i-Di, j-Dj, k);
    // a.xw is b.xe (u) and a.ys is b.yn (v)
    Real xe, xw, yn, ys;
    if constexpr (Di == 1) {
      xe = 0.5_r*(a.xw+a.xe); xw = 0.5_r*(b.xw+b.xe);
      yn = 0.5_r*(a.yn+b.yn); ys = 0.5_r*(a.ys+b.ys);
    } else {
      xe = 0.5_r*(a.xe+b.xe); xw = 0.5_r*(a.xw+b.xw);
      yn = 0.5_r*(a.ys+a.yn); ys = 0.5_r*(b.ys+b.yn);
    }
    const Real ax = -(hface<S>(xe, After{x}, weps)-hface<S>(xw, Before{x}, weps))*f.rdx;
    const Real ay = -(hface<S>(yn, After{y}, weps)-hface<S>(ys, Before{y}, weps))*f.rdy;
    Real above = 0.0_r, below = 0.0_r;
    if (k < nk) {
      const Real wbar = 0.5_r*(a.zt+b.zt);
      above = vface<S>(wbar, After{z}, k, 1, nk, linear(k + 1, wbar, z[0], z[1]), weps);
    }
    if (k > 1) {
      const Real wbar = 0.5_r*(a.zb+b.zb);
      below = vface<S>(wbar, Before{z}, k - 1, 1, nk, linear(k, wbar, z[-1], z[0]), weps);
    }
    const Real az = vertical(k, above, below);
    Real t = ten+( (ax+ay)+az
                  +x[0]*0.5_r*(f.divergence(a, k)+f.divergence(b, k)) )*rr0(k);
    if (sub.on) t = t+sub(k, z, Real(weps));
    return t;
  }

  // a field on w levels: w itself or TKE, k = 2..nk
  template <Scheme S>
  KOKKOS_FORCEINLINE_FUNCTION Real w(int i, int j, int k, const FArray3& vel, Real ten) const {
    const Real cc2 = c2(k), cc1 = 1.0_r-cc2;
    const Real* const p = vel.at(i, j, k);
    const Pencil x(p, 1), y(p, vel.stride_j()), z(p, vel.stride_k(), k, 1, f.nk + 1);
    const auto a = f.faces(i, j, k), b = f.faces(i, j, k - 1);
    const Real ax = -(hface<S>(cc2*a.xe+cc1*b.xe, After{x}, weps)-hface<S>(cc2*a.xw+cc1*b.xw, Before{x}, weps))*f.rdx;
    const Real ay = -(hface<S>(cc2*a.yn+cc1*b.yn, After{y}, weps)-hface<S>(cc2*a.ys+cc1*b.ys, Before{y}, weps))*f.rdy;
    // at s levels, between two w levels
    const Real wt = 0.5_r*(a.zb+a.zt), wb = 0.5_r*(b.zb+b.zt);
    const Real az = -(vface<S>(wt, After{z}, k, 1, f.nk + 1, wt*0.5_r*(z[0]+z[1]), weps)
                     -vface<S>(wb, Before{z}, k - 1, 1, f.nk + 1, wb*0.5_r*(z[-1]+z[0]), weps))*f.rdz*mf(k);
    return ten+( (ax+ay)+az
                +x[0]*(c2(k)*f.divergence(a, k)+c1(k)*f.divergence(b, k - 1)) )*rrf0(k);
  }
};

VelocityTransport velocity_transport(const Config& c, const Grid& g, const FArray1& wprof, Real above_top, const MassFlux& f) {
  return {f, subsidence(c, g, wprof, above_top), g.c1, g.c2, g.mf, g.rr0, g.rrf0, double(100.0_r*phys::epsilon)};
}

template <Scheme S>
void velocity_kernels(const Config& c, const Bounds& b, const VelocityTransport& a, const VelocityTransport& av, const State& s,
                      const Tendencies& t, const FArray3& buoy, const FArray3& uten, const FArray3& vten, const FArray3& wten) {
  const auto u3d = s.u3d, v3d = s.v3d, w3d = s.w3d, uten1 = t.uten1, vten1 = t.vten1, wten1 = t.wten1;
  const bool cor = c.icor == 1;
  const Real fcor = c.fcor, umove = c.umove, vmove = c.vmove;
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  Kokkos::parallel_for(S == Scheme::Weno5 ? "advance_u_weno" : "advance_u", box3(1, ni + 1, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Real ten = uten1(i, j, k);
    if (cor) ten = ten+fcor*( 0.25_r*( (v3d(i  , j, k)+v3d(i  , j + 1, k))
                                      +(v3d(i - 1, j, k)+v3d(i - 1, j + 1, k)) ) + vmove );
    uten(i, j, k) = a.horizontal<S, 1>(i, j, k, u3d, ten);
  });
  Kokkos::parallel_for(S == Scheme::Weno5 ? "advance_v_weno" : "advance_v", box3(1, ni, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Real ten = vten1(i, j, k);
    if (cor) ten = ten-fcor*( 0.25_r*( (u3d(i, j  , k)+u3d(i + 1, j  , k))
                                      +(u3d(i, j - 1, k)+u3d(i + 1, j - 1, k)) ) + umove );
    vten(i, j, k) = av.horizontal<S, 0>(i, j, k, v3d, ten);
  });
  Kokkos::parallel_for(S == Scheme::Weno5 ? "advance_w_weno" : "advance_w", box3(1, ni, 1, nj, 2, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    wten(i, j, k) = a.w<S>(i, j, k, w3d, wten1(i, j, k))+(a.c1(k)*buoy(i, j, k - 1)+a.c2(k)*buoy(i, j, k));
  });
}

template <Scheme S>
void tke_kernel(const Bounds& b, const VelocityTransport& a, Real dt, const FArray3& tke3d, const FArray3& tkea,
                const FArray3& tketen, const FArray3& out) {
  Kokkos::parallel_for(S == Scheme::Weno5 ? "advance_tke_weno" : "advance_tke", box3(1, b.ni, 1, b.nj, 2, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real t = tkea(i, j, k)+dt*a.w<S>(i, j, k, tke3d, tketen(i, j, k));
    out(i, j, k) = t < 1.0e-10_r ? 0.0_r : t;
  });
}

void copy(const Bounds& b, int k1, int k2, const FArray3& from, const FArray3& to) {
  Kokkos::parallel_for("advance_copy", box3(1, b.ni, 1, b.nj, k1, k2), KOKKOS_LAMBDA(int i, int j, int k) {
    to(i, j, k) = from(i, j, k);
  });
}

} // namespace

//------------------------------------------------------------------------------

void Advection::velocities(int nrk, const MassFlux& f, const State& s, const Tendencies& t, const FArray3& buoy,
                           const FArray3& uten, const FArray3& vten, const FArray3& wten) {
  const auto a = velocity_transport(m_c, m_g, m_wprof, m_above.u, f), av = velocity_transport(m_c, m_g, m_wprof, m_above.v, f);
  with_scheme(m_c.advordv, m_c.advwenov, nrk, [&](auto scheme) {
    velocity_kernels<decltype(scheme)::value>(m_c, m_g.b, a, av, s, t, buoy, uten, vten, wten);
  });
}

void Advection::theta(int nrk, Real dt, const MassFlux& f, const State& s, const Tendencies& t, const FArray3& thterm) {
  const auto a = scalar_transport(m_c, m_g, m_wprof, m_above.theta, f, false);
  const double weps = double(10.0_r*phys::epsilon);
  const auto& b = m_g.b;
  with_scheme(m_c.advords, m_c.advwenos, nrk, [&](auto scheme) {
    theta_kernel<decltype(scheme)::value>(b, a, dt, weps, m_thoff, s.th3d, s.tha, t.thten1, thterm, m_w.w1);
  });
  copy(b, 1, b.nk, m_w.w1, s.th3d);
}

void Advection::moisture(int nrk, Real dt, const MassFlux& f, const State& s, const Tendencies& t,
                         const std::vector<Levels>& levels) {
  const bool pdef = (nrk == phys::nrkmax);
  auto a = scalar_transport(m_c, m_g, m_wprof, 0.0_r, f, pdef);
  const auto& b = m_g.b;
  // a work array holds the list, with one int per owned point
  static_assert(sizeof(Real) >= sizeof(int));
  const Kokkos::View<int*, Device> list(reinterpret_cast<int*>(m_w.w5.data()), size_t(b.ni)*b.nj*b.nk);
  for (int n = 1; n <= m_c.numq; ++n) {
    const Levels lev = levels[n - 1];
    if (lev.empty()) continue;
    a.sub.above_top = n == m_c.nqv ? m_above.qv : 0.0_r;
    const Species q{species(s.q3d, n), species(s.qa, n), species(t.qten, n), double(m_c.qmag[n - 1]*phys::epsilon), n != m_c.nqv,
                    m_w.w1, m_w.w2, m_w.w3, m_w.w4, list, m_count, lev};
    const bool weno = m_c.weno_rain && (m_c.qname[n - 1] == "qr" || m_c.qname[n - 1] == "ncr");
    with_scheme(weno ? 5 : m_c.advords, weno ? 2 : m_c.advwenos, nrk, [&](auto scheme) {
      constexpr Scheme S = decltype(scheme)::value;
      if (!pdef) {
        species_kernel<S, false>(b, a, dt, q);
        return;
      }
      species_kernel<S, true>(b, a, dt, q);
      m_pdhalo.set_levels(0, lev.k1, lev.k2);
      m_pdhalo.set_levels(1, lev.k1, lev.k2);
      m_pdhalo.exchange();
      limiter_kernels<S>(b, a, dt, q);
    });
    copy(b, lev.k1, lev.k2, q.out, q.q3d);
  }
}

void Advection::tke(int nrk, Real dt, const MassFlux& f, const State& s, const Tendencies& t) {
  const auto a = velocity_transport(m_c, m_g, m_wprof, 0.0_r, f);     // no subsidence of TKE, as in CM1
  const auto& b = m_g.b;
  with_scheme(m_c.advords, m_c.advwenos, nrk, [&](auto scheme) {
    tke_kernel<decltype(scheme)::value>(b, a, dt, s.tke3d, s.tkea, t.tketen, m_w.w1);
  });
  copy(b, 2, b.nk, m_w.w1, s.tke3d);
}

} // namespace cm1k
