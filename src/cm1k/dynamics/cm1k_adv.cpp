// Port of adv.F (advs, advu, advv, advw), pdef.F and wsub (adv_routines.F).
// See cm1k_adv.hpp for what is supported.
#include "dynamics/cm1k_adv.hpp"
#include "dynamics/cm1k_flux.hpp"
#include "share/cm1k_constants.hpp"

#include <algorithm>
#include <stdexcept>

namespace cm1k {

using flux::Pencil;
using flux::After;
using flux::Before;
using flux::max2;
using flux::hface;
using flux::vface;

void DynScratch::allocate(const Bounds& b) {
  w = FArray4("dyn_scratch", {b.ib, b.jb, b.kb, 1}, {b.ie, b.je, b.ke + 1, count});
  FArray3* const a[count] = {&w1, &w2, &w3, &w4, &w5, &w6, &w7, &w8};
  for (int n = 0; n < count; ++n) *a[n] = w.slice(n + 1);
}

namespace {
// work arrays of the limiter: the new values of nb species, then the masses
// after the update in x, y and z of each
KOKKOS_FORCEINLINE_FUNCTION int mass_slot(int nb, int m, int dir) { return nb+3*m+dir+1; }

FArray1 theta_offset(const Grid& g) {
  const FArray1 off("thoff", {g.b.kb}, {g.b.ke});
  const auto th0 = g.th0;
  Kokkos::parallel_for("thoff", Kokkos::RangePolicy<ExeSpace>(g.b.kb, g.b.ke + 1), KOKKOS_LAMBDA(int k) {
    off(k) = th0(k)-phys::th0r;
  });
  return off;
}
} // namespace

Advection::Advection(const Config& c, const Decomp& d, const Grid& g, const Forcing& f, const DynScratch& w)
  : m_c(c), m_g(g), m_wprof(f.wprof), m_w(w)
{
  static_assert(4*kBatch <= DynScratch::count);
  if (g.b.nk < 5) throw std::runtime_error("cm1k advection: nk must be at least 5");
  for (int nb = 1; nb <= kBatch; ++nb) {
    std::vector<HaloField> h;
    for (int m = 0; m < nb; ++m) {
      h.push_back(HaloField{w.w.slice(mass_slot(nb, m, 0)), Stagger::C, 2, kWE, 1, g.b.nk});
      h.push_back(HaloField{w.w.slice(mass_slot(nb, m, 1)), Stagger::C, 2, kSN, 1, g.b.nk});
    }
    m_pdhalo[nb - 1] = HaloExchange("pdef", d, std::move(h));
  }
  m_thoff = theta_offset(g);
}

namespace {

bool use_weno(int advweno, int nrk) { return advweno == 1 || (advweno == 2 && nrk == phys::nrkmax); }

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
  bool on;
  int nk;
  Real rdz;
  FArray1 wprof, c1, c2, mh, rr0, rf0;

  // through the w level k at offset n from the pencil's point
  KOKKOS_FORCEINLINE_FUNCTION Real flux(int k, int n, const Pencil& a, Real weps) const {
    using flux::upstrpd;
    if (k <= 1 || k > nk) return 0.0_r;
    if (k < nk && wprof(k) <= 0.0_r)
      return rf0(k)*wprof(k)*upstrpd(a[n + 1], a[n], a[n - 1], weps);
    if (k == 2 || k == nk)
      return rf0(k)*wprof(k)*(c1(k)*a[n - 1]+c2(k)*a[n]);
    return rf0(k)*wprof(k)*upstrpd(a[n - 2], a[n - 1], a[n], weps);
  }
  KOKKOS_FORCEINLINE_FUNCTION Real operator()(int k, const Pencil& a, Real weps) const {
    const Real div = (rf0(k + 1)*wprof(k + 1)-rf0(k)*wprof(k))*rdz*mh(k);
    return ( -(flux(k + 1, 1, a, weps)-flux(k, 0, a, weps))*rdz*mh(k)
             +a[0]*div )*rr0(k);
  }
};

Subsidence subsidence(const Config& c, const Grid& g, const FArray1& wprof) {
  return {c.dolsw, g.b.nk, g.rdz, wprof, g.c1, g.c2, g.mh, g.rr0, g.rf0};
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

  template <bool W>
  KOKKOS_FORCEINLINE_FUNCTION Terms terms(int k, const Stencil& s, const MassFlux::Faces& m, double weps, bool pdefweno) const {
    const int nk = f.nk;
    Terms t;
    t.x = -(hface<W>(m.xe, After{s.x}, weps, pdef)-hface<W>(m.xw, Before{s.x}, weps, pdef))*f.rdx;
    t.y = -(hface<W>(m.yn, After{s.y}, weps, pdef)-hface<W>(m.ys, Before{s.y}, weps, pdef))*f.rdy;
    const Pencil& z = s.z;
    Real above = 0.0_r, below = 0.0_r;
    if (k < nk) above = vface<W>(m.zt, After{z}, k, 1, nk, m.zt*(c1(k + 1)*z[0]+c2(k + 1)*z[1]), weps, pdefweno);
    if (k > 1)  below = vface<W>(m.zb, Before{z}, k - 1, 1, nk, m.zb*(c1(k)*z[-1]+c2(k)*z[0]), weps, pdefweno);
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

template <bool W>
void theta_kernel(const Bounds& b, const ScalarTransport& a, Real dt, double weps, const FArray1& off, const FArray3& th3d,
                  const FArray3& tha, const FArray3& thten1, const FArray3& thterm, const FArray3& out) {
  Kokkos::parallel_for(W ? "advance_theta_weno" : "advance_theta", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Stencil s(th3d.at(i, j, k), th3d.stride_j(), th3d.stride_k(), k, 1, a.f.nk);
    for (int n = 0; n < 7; ++n) {       // theta - th0r: less round-off in the differences
      s.x.v[n] = off(k)+s.x.v[n];
      s.y.v[n] = off(k)+s.y.v[n];
      s.z.v[n] = off(Kokkos::min(Kokkos::max(k+n-3, 1), a.f.nk))+s.z.v[n];
    }
    const auto m = a.f.faces(i, j, k);
    const Real ten = thten1(i, j, k)-a.f.velocity_divergence(i, j, k)*thterm(i, j, k);
    out(i, j, k) = advanced(tha(i, j, k), dt,
                            a.sum(ten, a.terms<W>(k, s, m, weps, false), s.x[0], a.f.divergence(m, k), k));
  });
}

// What differs between the species of a kernel
struct SpeciesOptions {
  int n;                // index
  double weps;
  bool pdefweno;        // vertical WENO flux is zero where the field is zero
};
template <size_t N> using Batch = Kokkos::Array<SpeciesOptions, N>;

// Species batch[0..nb-1] without limiter corrections into work arrays 1..nb,
// and (a.pdef) the masses after each directional update, for the limiter
// (pdefx1, pdefy1, first part of pdefz).
template <bool W, size_t N>
void moisture_kernel(const Bounds& b, const ScalarTransport& a, Real dt, const Batch<N>& batch, int nb, const FArray4& q3d,
                     const FArray4& qa, const FArray4& qten, const FArray4& w) {
  Kokkos::parallel_for(W ? "advance_moisture_weno" : "advance_moisture", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const auto m = a.f.faces(i, j, k);
    const Real div = a.f.divergence(m, k);
    for (int l = 0; l < nb; ++l) {
      const auto& o = batch[l];
      const Stencil s(q3d.at(i, j, k, o.n), q3d.stride_j(), q3d.stride_k(), k, 1, a.f.nk);
      const Real sc = s.x[0], s0 = qa(i, j, k, o.n);
      const auto t = a.terms<W>(k, s, m, o.weps, o.pdefweno);
      w(i, j, k, l + 1) = advanced(s0, dt, a.sum(qten(i, j, k, o.n), t, sc, div, k));
      if (a.pdef) {
        const Real mass = a.rho0(k)*s0;
        w(i, j, k, mass_slot(nb, l, 0)) = mass+dt*( t.x+sc*(m.xe-m.xw)*a.f.rdx );
        w(i, j, k, mass_slot(nb, l, 1)) = mass+dt*( t.y+sc*(m.yn-m.ys)*a.f.rdy );
        w(i, j, k, mass_slot(nb, l, 2)) = mass+dt*( t.z+sc*(m.zt-m.zb)*a.f.rdz*a.f.mh(k) );
      }
    }
  });
}

// pdefx2, pdefy2, pdefz: at the few points next to a negative mass, the fluxes
// again, with the limiter's corrections.
template <bool W, size_t N>
void limiter_kernel(const Bounds& b, const ScalarTransport& a, Real dt, const Batch<N>& batch, int nb, const FArray4& q3d,
                    const FArray4& qa, const FArray4& qten, const FArray4& w) {
  const Real rdt = 1.0_r/dt;
  Kokkos::parallel_for(W ? "advance_limiter_weno" : "advance_limiter", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    for (int l = 0; l < nb; ++l) {
      const Real* const mx = w.at(i, j, k, mass_slot(nb, l, 0));
      const Real* const my = w.at(i, j, k, mass_slot(nb, l, 1));
      const Real* const mz = w.at(i, j, k, mass_slot(nb, l, 2));
      const int sj = w.stride_j(), sk = w.stride_k(), nk = a.f.nk;
      Real dx, dy, dz;
      const bool cx = pdef_gather([&](int n) { return mx[n]; }, dx);
      const bool cy = pdef_gather([&](int n) { return my[n*sj]; }, dy);
      const bool cz = pdef_gather([&](int n) { return (k+n < 1 || k+n > nk) ? 0.0_r : mz[n*sk]; }, dz);
      if (!(cx || cy || cz)) continue;
      const auto& o = batch[l];
      const Stencil s(q3d.at(i, j, k, o.n), q3d.stride_j(), q3d.stride_k(), k, 1, nk);
      const auto m = a.f.faces(i, j, k);
      const Real sc = s.x[0], s0 = qa(i, j, k, o.n), rho0 = a.rho0(k);
      auto t = a.terms<W>(k, s, m, o.weps, o.pdefweno);
      if (cx) t.x = (*mx+dx-rho0*s0)*rdt
                   -sc*(m.xe-m.xw)*a.f.rdx;
      if (cy) t.y = (*my+dy-rho0*s0)*rdt
                   -sc*(m.yn-m.ys)*a.f.rdy;
      if (cz) t.z = (*mz+dz-rho0*s0)*rdt
                   -sc*(m.zt-m.zb)*a.f.rdz*a.f.mh(k);
      w(i, j, k, l + 1) = advanced(s0, dt, a.sum(qten(i, j, k, o.n), t, sc, a.f.divergence(m, k), k));
    }
  });
}

ScalarTransport scalar_transport(const Config& c, const Grid& g, const FArray1& wprof, const MassFlux& f, bool pdef) {
  return {f, subsidence(c, g, wprof), g.c1, g.c2, g.rho0, g.rr0, pdef};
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
  template <bool W, int Di>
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
    const Real ax = -(hface<W>(xe, After{x}, weps)-hface<W>(xw, Before{x}, weps))*f.rdx;
    const Real ay = -(hface<W>(yn, After{y}, weps)-hface<W>(ys, Before{y}, weps))*f.rdy;
    Real above = 0.0_r, below = 0.0_r;
    if (k < nk) {
      const Real wbar = 0.5_r*(a.zt+b.zt);
      above = vface<W>(wbar, After{z}, k, 1, nk, linear(k + 1, wbar, z[0], z[1]), weps);
    }
    if (k > 1) {
      const Real wbar = 0.5_r*(a.zb+b.zb);
      below = vface<W>(wbar, Before{z}, k - 1, 1, nk, linear(k, wbar, z[-1], z[0]), weps);
    }
    const Real az = vertical(k, above, below);
    Real t = ten+( (ax+ay)+az
                  +x[0]*0.5_r*(f.divergence(a, k)+f.divergence(b, k)) )*rr0(k);
    if (sub.on) t = t+sub(k, z, Real(weps));
    return t;
  }

  // a field on w levels: w itself or TKE, k = 2..nk
  template <bool W>
  KOKKOS_FORCEINLINE_FUNCTION Real w(int i, int j, int k, const FArray3& vel, Real ten) const {
    const Real cc2 = c2(k), cc1 = 1.0_r-cc2;
    const Real* const p = vel.at(i, j, k);
    const Pencil x(p, 1), y(p, vel.stride_j()), z(p, vel.stride_k(), k, 1, f.nk + 1);
    const auto a = f.faces(i, j, k), b = f.faces(i, j, k - 1);
    const Real ax = -(hface<W>(cc2*a.xe+cc1*b.xe, After{x}, weps)-hface<W>(cc2*a.xw+cc1*b.xw, Before{x}, weps))*f.rdx;
    const Real ay = -(hface<W>(cc2*a.yn+cc1*b.yn, After{y}, weps)-hface<W>(cc2*a.ys+cc1*b.ys, Before{y}, weps))*f.rdy;
    // at s levels, between two w levels
    const Real wt = 0.5_r*(a.zb+a.zt), wb = 0.5_r*(b.zb+b.zt);
    const Real az = -(vface<W>(wt, After{z}, k, 1, f.nk + 1, wt*0.5_r*(z[0]+z[1]), weps)
                     -vface<W>(wb, Before{z}, k - 1, 1, f.nk + 1, wb*0.5_r*(z[-1]+z[0]), weps))*f.rdz*mf(k);
    return ten+( (ax+ay)+az
                +x[0]*(c2(k)*f.divergence(a, k)+c1(k)*f.divergence(b, k - 1)) )*rrf0(k);
  }
};

VelocityTransport velocity_transport(const Config& c, const Grid& g, const FArray1& wprof, const MassFlux& f) {
  return {f, subsidence(c, g, wprof), g.c1, g.c2, g.mf, g.rr0, g.rrf0, double(100.0_r*phys::epsilon)};
}

template <bool W>
void velocity_kernels(const Config& c, const Bounds& b, const VelocityTransport& a, const State& s, const Tendencies& t,
                      const FArray3& buoy, const FArray3& uten, const FArray3& vten, const FArray3& wten) {
  const auto u3d = s.u3d, v3d = s.v3d, w3d = s.w3d, uten1 = t.uten1, vten1 = t.vten1, wten1 = t.wten1;
  const bool cor = c.icor == 1;
  const Real fcor = c.fcor, umove = c.umove, vmove = c.vmove;
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  Kokkos::parallel_for(W ? "advance_u_weno" : "advance_u", box3(1, ni + 1, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Real ten = uten1(i, j, k);
    if (cor) ten = ten+fcor*( 0.25_r*( (v3d(i  , j, k)+v3d(i  , j + 1, k))
                                      +(v3d(i - 1, j, k)+v3d(i - 1, j + 1, k)) ) + vmove );
    uten(i, j, k) = a.horizontal<W, 1>(i, j, k, u3d, ten);
  });
  Kokkos::parallel_for(W ? "advance_v_weno" : "advance_v", box3(1, ni, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Real ten = vten1(i, j, k);
    if (cor) ten = ten-fcor*( 0.25_r*( (u3d(i, j  , k)+u3d(i + 1, j  , k))
                                      +(u3d(i, j - 1, k)+u3d(i + 1, j - 1, k)) ) + umove );
    vten(i, j, k) = a.horizontal<W, 0>(i, j, k, v3d, ten);
  });
  Kokkos::parallel_for(W ? "advance_w_weno" : "advance_w", box3(1, ni, 1, nj, 2, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    wten(i, j, k) = a.w<W>(i, j, k, w3d, wten1(i, j, k))+(a.c1(k)*buoy(i, j, k - 1)+a.c2(k)*buoy(i, j, k));
  });
}

template <bool W>
void tke_kernel(const Bounds& b, const VelocityTransport& a, Real dt, const FArray3& tke3d, const FArray3& tkea,
                const FArray3& tketen, const FArray3& out) {
  Kokkos::parallel_for(W ? "advance_tke_weno" : "advance_tke", box3(1, b.ni, 1, b.nj, 2, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real t = tkea(i, j, k)+dt*a.w<W>(i, j, k, tke3d, tketen(i, j, k));
    out(i, j, k) = t < 1.0e-10_r ? 0.0_r : t;
  });
}

void copy(const Bounds& b, int k1, const FArray3& from, const FArray3& to) {
  Kokkos::parallel_for("advance_copy", box3(1, b.ni, 1, b.nj, k1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    to(i, j, k) = from(i, j, k);
  });
}

} // namespace

//------------------------------------------------------------------------------

void Advection::velocities(int nrk, const MassFlux& f, const State& s, const Tendencies& t, const FArray3& buoy,
                           const FArray3& uten, const FArray3& vten, const FArray3& wten) {
  const auto a = velocity_transport(m_c, m_g, m_wprof, f);
  if (use_weno(m_c.advwenov, nrk)) velocity_kernels<true>(m_c, m_g.b, a, s, t, buoy, uten, vten, wten);
  else                             velocity_kernels<false>(m_c, m_g.b, a, s, t, buoy, uten, vten, wten);
}

void Advection::theta(int nrk, Real dt, const MassFlux& f, const State& s, const Tendencies& t, const FArray3& thterm) {
  const auto a = scalar_transport(m_c, m_g, m_wprof, f, false);
  const double weps = double(10.0_r*phys::epsilon);
  const auto& b = m_g.b;
  if (use_weno(m_c.advwenos, nrk)) theta_kernel<true>(b, a, dt, weps, m_thoff, s.th3d, s.tha, t.thten1, thterm, m_w.w1);
  else                             theta_kernel<false>(b, a, dt, weps, m_thoff, s.th3d, s.tha, t.thten1, thterm, m_w.w1);
  copy(b, 1, m_w.w1, s.th3d);
}

void Advection::moisture(int nrk, Real dt, const MassFlux& f, const State& s, const Tendencies& t) {
  const bool weno = use_weno(m_c.advwenos, nrk), pdef = (nrk == phys::nrkmax);
  const auto a = scalar_transport(m_c, m_g, m_wprof, f, pdef);
  const auto& b = m_g.b;
  const auto& w = m_w.w;
  for (int n1 = 1; n1 <= m_c.numq; n1 += kBatch) {
    const int nb = std::min(kBatch, m_c.numq-n1+1);
    Batch<kBatch> batch{};
    for (int l = 0; l < nb; ++l) batch[l] = {n1+l, double(m_c.qmag[n1 + l - 1]*phys::epsilon), n1+l != m_c.nqv};
    if (weno) moisture_kernel<true>(b, a, dt, batch, nb, s.q3d, s.qa, t.qten, w);
    else      moisture_kernel<false>(b, a, dt, batch, nb, s.q3d, s.qa, t.qten, w);
    if (pdef) {
      m_pdhalo[nb - 1].exchange();
      if (weno) limiter_kernel<true>(b, a, dt, batch, nb, s.q3d, s.qa, t.qten, w);
      else      limiter_kernel<false>(b, a, dt, batch, nb, s.q3d, s.qa, t.qten, w);
    }
    for (int l = 0; l < nb; ++l) copy(b, 1, w.slice(l + 1), species(s.q3d, n1 + l));
  }
}

void Advection::tke(int nrk, Real dt, const MassFlux& f, const State& s, const Tendencies& t) {
  const auto a = velocity_transport(m_c, m_g, m_wprof, f);
  const auto& b = m_g.b;
  if (use_weno(m_c.advwenos, nrk)) tke_kernel<true>(b, a, dt, s.tke3d, s.tkea, t.tketen, m_w.w1);
  else                             tke_kernel<false>(b, a, dt, s.tke3d, s.tkea, t.tketen, m_w.w1);
  copy(b, 2, m_w.w1, s.tke3d);
}

} // namespace cm1k
