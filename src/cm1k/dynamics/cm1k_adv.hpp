#ifndef CM1K_ADV_HPP
#define CM1K_ADV_HPP

#include "share/cm1k_state.hpp"

namespace cm1k {

// 3-d work arrays (ib:ie,jb:je,kb:ke+1), shared by advection and the acoustic
// solver, which never run at the same time.
struct DynScratch {
  FArray3 w1, w2, w3, w4, w5, w6, w7, w8;
  void allocate(const Bounds& b);
};

// Mass fluxes and their divergence that advect a field.
struct MassFlux {
  FArray3 rru, rrv, rrw, divx;
};

// Port of adv.F (advs, advu, advv, advw) and pdef.F for doubly periodic
// domains without terrain: 5th-order upwind fluxes, or WENO5 on every RK stage
// (advweno = 1) or on the last one (advweno = 2); positive-definite limiter
// (pdscheme = 1); large-scale subsidence (wsub).
//
// The advected field needs a 3-point halo. All routines add to the tendency.
class Advection {
public:
  Advection() = default;
  Advection(const Config& c, const Decomp& d, const Grid& g, const Forcing& f, const DynScratch& w);

  struct ScalarOpts {
    bool pdef = false;        // apply the positive-definite limiter
    bool pdefweno = false;    // vertical WENO flux is zero where the field is zero
    double weps = 0;          // WENO epsilon
  };
  // s0: value at the start of the step, s: value to advect
  void advs(int nrk, const ScalarOpts& o, Real dt, const MassFlux& f, const FArray3& s0, const FArray3& s,
            const FArray3& sten);
  void advu(int nrk, const MassFlux& f, const FArray3& u3d, const FArray3& uten);
  void advv(int nrk, const MassFlux& f, const FArray3& v3d, const FArray3& vten);
  // also for TKE, which lives on w levels (advweno = advwenos then)
  void advw(int nrk, const MassFlux& f, const FArray3& w3d, const FArray3& wten, int advweno);

  // subs(1:ix,1:jy,1:nk): tendency of a by the subsidence profile wprof
  void wsub(int ix, int jy, const FArray3& a, double weps);

private:
  Config m_c;
  Grid m_g;
  FArray1 m_wprof;
  FArray3 dumx, dumy, dumz, advx, advy, advz, subs, dumzs;
  HaloExchange m_pdhalo;      // x halo of dumx, y halo of dumy (2 points)
};

} // namespace cm1k

#endif
