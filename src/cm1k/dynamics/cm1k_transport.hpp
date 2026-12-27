#ifndef CM1K_TRANSPORT_HPP
#define CM1K_TRANSPORT_HPP

// The transport of a field at one point: what the kernels of cm1k_adv.cpp evaluate everywhere at every stage, and the
// numerical dissipation (cm1k_numdiss.cpp) once more on a step that writes it.

#include "dynamics/cm1k_adv.hpp"
#include "dynamics/cm1k_flux.hpp"

#include <type_traits>

namespace cm1k {
namespace transport {

using flux::Pencil;
using flux::Scheme;
using flux::After;
using flux::Before;
using flux::max2;
using flux::min2;
using flux::hface;
using flux::vface;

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

inline Subsidence subsidence(const Config& c, const Grid& g, const FArray1& wprof, Real above_top) {
  return {c.dolsw, c.fix_top_subsidence != 0, g.b.nk, g.rdz, wprof, g.c1, g.c2, g.mh, g.rr0, g.rf0, above_top};
}

// advs: flux divergences of a scalar at a point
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

inline ScalarTransport scalar_transport(const Config& c, const Grid& g, const FArray1& wprof, Real above_top, const MassFlux& f, bool pdef) {
  return {f, subsidence(c, g, wprof, above_top), g.c1, g.c2, g.rho0, g.rr0, pdef};
}

// advu, advv, advw: a velocity component's tendency at a point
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

inline VelocityTransport velocity_transport(const Config& c, const Grid& g, const FArray1& wprof, Real above_top, const MassFlux& f) {
  return {f, subsidence(c, g, wprof, above_top), g.c1, g.c2, g.mf, g.rr0, g.rrf0, double(100.0_r*phys::epsilon)};
}

} // namespace transport
} // namespace cm1k

#endif
