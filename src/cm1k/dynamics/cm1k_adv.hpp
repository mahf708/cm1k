#ifndef CM1K_ADV_HPP
#define CM1K_ADV_HPP

#include "share/cm1k_constants.hpp"
#include "share/cm1k_state.hpp"

namespace cm1k {

// 3-d work arrays (ib:ie,jb:je,kb:ke+1), shared by advection, the acoustic
// solver and the sub-grid scheme, which never run at the same time. w1 to w8
// are w(:,:,:,1) to w(:,:,:,8).
struct DynScratch {
  static constexpr int count = 8;
  FArray4 w;
  FArray3 w1, w2, w3, w4, w5, w6, w7, w8;
  void allocate(const Bounds& b);
};

// Velocities that advect a field, as density times velocity. The fluxes (rru,
// rrv, rrw in the Fortran) and their divergence (divx) are computed where they
// are used: that costs a GPU less than reading them from memory.
struct MassFlux {
  FArray3 u, v, w;
  FArray1 rho0, rf0, mh;
  Real rdx = 0, rdy = 0, rdz = 0;
  int nk = 0;

  struct Faces { Real xw, xe, ys, yn, zb, zt; };

  KOKKOS_FORCEINLINE_FUNCTION Real x(int i, int j, int k) const { return rho0(k)*u(i, j, k); }
  KOKKOS_FORCEINLINE_FUNCTION Real y(int i, int j, int k) const { return rho0(k)*v(i, j, k); }
  KOKKOS_FORCEINLINE_FUNCTION Real z(int i, int j, int k) const { return (k == 1 || k == nk + 1) ? 0.0_r : rf0(k)*w(i, j, k); }
  KOKKOS_FORCEINLINE_FUNCTION Faces faces(int i, int j, int k) const {
    return {x(i, j, k), x(i + 1, j, k), y(i, j, k), y(i, j + 1, k), z(i, j, k), z(i, j, k + 1)};
  }
  KOKKOS_FORCEINLINE_FUNCTION Real divergence(const Faces& f, int k) const {
    Real d = ( (f.xe-f.xw)*rdx
              +(f.yn-f.ys)*rdy )
              +(f.zt-f.zb)*rdz*mh(k);
    if (Kokkos::fabs(d) < smeps) d = 0.0_r;
    return d;
  }
  KOKKOS_FORCEINLINE_FUNCTION Real divergence(int i, int j, int k) const { return divergence(faces(i, j, k), k); }
  // of the velocity itself
  KOKKOS_FORCEINLINE_FUNCTION Real velocity_divergence(int i, int j, int k) const {
    return divergence(Faces{u(i, j, k), u(i + 1, j, k), v(i, j, k), v(i, j + 1, k),
                            k == 1 ? 0.0_r : w(i, j, k), k == nk ? 0.0_r : w(i, j, k + 1)}, k);
  }
};

// Port of adv.F (advs, advu, advv, advw) and pdef.F for doubly periodic
// domains without terrain: 5th-order upwind fluxes, or WENO5 on every RK stage
// (advweno = 1) or on the last one (advweno = 2); positive-definite limiter
// (pdscheme = 1); large-scale subsidence (wsub).
//
// On a GPU memory traffic limits all of this, so each point computes the
// fluxes through all its faces, twice per face in all, and nothing but the
// result is stored. The operations on each value and their order are the
// Fortran's. Advected fields need a 3-point halo.
class Advection {
public:
  Advection() = default;
  Advection(const Config& c, const Decomp& d, const Grid& g, const Forcing& f, const DynScratch& w);

  // Velocity tendencies of an RK stage: those of solve1 (t.uten1, ...),
  // Coriolis force, advection, subsidence (u and v), buoyancy (w).
  void velocities(int nrk, const MassFlux& f, const State& s, const Tendencies& t, const FArray3& buoy,
                  const FArray3& uten, const FArray3& vten, const FArray3& wten);

  // New values of an RK stage in s.th3d, s.q3d and s.tke3d (levels 2 to nk).
  void theta(int nrk, Real dt, const MassFlux& f, const State& s, const Tendencies& t, const FArray3& thterm);
  void moisture(int nrk, Real dt, const MassFlux& f, const State& s, const Tendencies& t);
  void tke(int nrk, Real dt, const MassFlux& f, const State& s, const Tendencies& t);

private:
  static constexpr int kBatch = 2;      // species per kernel: each needs up to 4 work arrays
  Config m_c;
  Grid m_g;
  FArray1 m_wprof, m_thoff;
  DynScratch m_w;
  HaloExchange m_pdhalo[kBatch];        // for 1, 2, .. species
};

} // namespace cm1k

#endif
