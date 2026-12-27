#ifndef CM1K_ADV_HPP
#define CM1K_ADV_HPP

#include "share/cm1k_constants.hpp"
#include "share/cm1k_state.hpp"

#include <algorithm>
#include <vector>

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

  KOKKOS_FORCEINLINE_FUNCTION Faces faces(int i, int j, int k) const {
    const Real *const pu = u.at(i, j, k), *const pv = v.at(i, j, k), *const pw = w.at(i, j, k);
    const Real r = rho0(k);
    return {r*pu[0], r*pu[1], r*pv[0], r*pv[v.stride_j()],
            k == 1 ? 0.0_r : rf0(k)*pw[0], k == nk ? 0.0_r : rf0(k + 1)*pw[w.stride_k()]};
  }
  KOKKOS_FORCEINLINE_FUNCTION Real divergence(const Faces& f, int k) const {
    Real d = ( (f.xe-f.xw)*rdx
              +(f.yn-f.ys)*rdy )
              +(f.zt-f.zb)*rdz*mh(k);
    if (Kokkos::fabs(d) < smeps) d = 0.0_r;
    return d;
  }
  // of the velocity itself
  KOKKOS_FORCEINLINE_FUNCTION Real velocity_divergence(int i, int j, int k) const {
    const Real *const pu = u.at(i, j, k), *const pv = v.at(i, j, k), *const pw = w.at(i, j, k);
    return divergence(Faces{pu[0], pu[1], pv[0], pv[v.stride_j()],
                            k == 1 ? 0.0_r : pw[0], k == nk ? 0.0_r : pw[w.stride_k()]}, k);
  }
};

// Levels k1..k2; none if k2 < k1.
struct Levels {
  int k1 = 1, k2 = 0;
  bool empty() const { return k2 < k1; }
  Levels wider(int n, int nk) const { return empty() ? *this : Levels{std::max(k1 - n, 1), std::min(k2 + n, nk)}; }
  Levels with(const Levels& o) const {
    return empty() ? o : o.empty() ? *this : Levels{std::min(k1, o.k1), std::max(k2, o.k2)};
  }
};

class NumDiss;

// Port of adv.F (advs, advu, advv, advw) and pdef.F for doubly periodic
// domains without terrain: 5th-order upwind fluxes, or WENO5 on every RK stage
// (advweno = 1) or on the last one (advweno = 2); centred fluxes of 4th or 6th
// order (hadvordrs = vadvordrs, hadvordrv = vadvordrv); positive-definite limiter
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
  // `levels[n-1]`: where species n can become different from zero in this stage, the same on
  // all ranks. The other levels are zero before and after and are left alone.
  void moisture(int nrk, Real dt, const MassFlux& f, const State& s, const Tendencies& t, const std::vector<Levels>& levels);
  void tke(int nrk, Real dt, const MassFlux& f, const State& s, const Tendencies& t);

  // Theta (K), vapour (kg/kg) and wind (of the grid) one level above the top, which subsidence brings in (fix_top_subsidence = 2)
  void set_above(Real theta, Real qv, Real u, Real v) { m_above = {theta-phys::th0r, qv, u, v}; }

  // Has the dissipation of the last RK stage computed on steps that write it; null: none
  void set_numdiss(NumDiss* n) { m_numdiss = n; }

private:
  bool diagnosing(int nrk) const;
  NumDiss* m_numdiss = nullptr;
  Config m_c;
  Grid m_g;
  FArray1 m_wprof, m_thoff;
  struct { Real theta, qv, u, v; } m_above;   // the start profile one level above the top (theta less th0r)
  Kokkos::View<int, Device> m_count;       // points that the limiter must look at
  DynScratch m_w;
  HaloExchange m_pdhalo;      // x halo of w2, y halo of w3 (2 points)
};

} // namespace cm1k

#endif
