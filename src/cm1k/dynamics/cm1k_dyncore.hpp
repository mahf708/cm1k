#ifndef CM1K_DYNCORE_HPP
#define CM1K_DYNCORE_HPP

#include "dynamics/cm1k_adv.hpp"
#include "dynamics/cm1k_sound.hpp"
#include "share/cm1k_constants.hpp"
#include "share/cm1k_state.hpp"

namespace cm1k {

// The dynamical core: solve1.F, solve2.F and solve3.F without the physics they
// call. RK3 (Wicker and Skamarock 2002) with acoustic sub-steps, for the
// moist Bryan-Fritsch equation set (eqtset = 2).
//
// One time step is
//   begin_tendencies()   solve1: zero or damping, large-scale pressure gradient
//     ... physics adds to Tendencies ...
//   end_tendencies()     solve1: pressure tendency that goes with them
//   advance()            solve2: the three RK stages; "3d" arrays at n+1
//     ... microphysics adjusts th3d, q3d, pp3d, rho, prs ...
//   finish()             solve3: halos, copy "3d" to "a", rr, rf
class Dyncore {
public:
  Dyncore(const Config& c, const Constants& k, const Decomp& d, const Grid& g, const Forcing& f,
          const State& s, const Tendencies& t);

  void begin_tendencies();
  void end_tendencies(Real dt);
  void advance(Real dt, int nsound);
  void finish(Real dt);

  // After State's "a" arrays, rho, ppx and tke are set on owned points: fill
  // halos, the "3d" arrays, rr and rf, and (reset_mass) the reference dry mass.
  void initialize(bool reset_mass);

  // total dry-air mass (in CM1's units, grid-cell sums) at t = 0, which
  // apmasscon = 1 restores at every step, and before the last correction
  double mass1() const { return m_mass1; }
  void set_mass1(double m) { m_mass1 = m; }
  double mass2() const { return m_mass2; }
  // rho summed over the domain now
  double dry_mass() const;

  // max over the domain of CM1's Courant number (cflmax) of the current state
  double courant(Real dt) const;

  // Work arrays that a Process may use inside add_tendencies and diagnose
  // (not in adjust). Their contents do not survive the call.
  const DynScratch& scratch() const { return m_w; }

  // The RK-stage pieces below are public only because nvcc requires it of
  // functions that contain device lambdas.
  void thermo_coefficients();
  void mass_fluxes();
  void averaged_mass_fluxes();
  void buoyancy_coriolis();
  void advance_theta(int nrk, Real dttmp);
  void advance_moisture(int nrk, Real dttmp);
  void advance_tke(int nrk, Real dttmp);
  void pressure_density();
  void hold_out_diabatic(Real dt);
  void conserve_mass();
  void w_boundaries(const FArray3& w);
  void specific_volume();

private:
  Config m_c;
  Constants m_k;
  Decomp m_d;
  Grid m_g;
  Forcing m_f;
  State m_s;
  Tendencies m_t;
  DynScratch m_w;
  MassFlux m_flux;
  FArray3 uten, vten, wten, thten, sadv, t11, t22, thterm, buoy;
  Advection m_adv;
  Sound m_sound;
  HaloExchange h_thv, h_uvw, h_pp, h_scal, h_tke, h_rho, h_ppx;
  double m_mass1 = 0, m_mass2 = 0;
};

} // namespace cm1k

#endif
