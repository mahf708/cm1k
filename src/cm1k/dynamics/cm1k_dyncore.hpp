#ifndef CM1K_DYNCORE_HPP
#define CM1K_DYNCORE_HPP

#include "dynamics/cm1k_adv.hpp"
#include "dynamics/cm1k_means.hpp"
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
  // (do_ps_tv moves it)
  double mass1() const { return m_mass1; }
  double mean_surface_pressure() const;   // Pa, exact sum: the same for any decomposition
  void set_mass1(double m) { m_mass1 = m; }
  double mass2() const { return m_mass2; }
  // rho summed over the domain now
  double dry_mass() const;

  // fix_water_mass, kg/m2 (domain means): what the dynamics has made and is still in the air, and what has been taken out
  double water_made() const { return m_water_made; }
  double water_removed() const { return m_water_removed; }
  void set_water_account(double made, double removed) { m_water_made = made; m_water_removed = removed; }

  // max over the domain of CM1's Courant number (cflmax) of the current state
  double courant(Real dt) const;   // largest sqrt(Cx^2+Cy^2+Cz^2); with cfl_sum = S > 0 not below (|Cx|+|Cy|+|Cz|)/S
  double courant_sum(Real dt) const;   // largest |Cx|+|Cy|+|Cz|

  // Domain means at the start of the step, set by begin_tendencies() with irdamp = 2 or nudging
  const DomainMeans& means() const { return m_means; }
  void set_above(Real theta, Real qv, Real u, Real v) { m_adv.set_above(theta, qv, u, v); }
  void set_numdiss(NumDiss* n) { m_adv.set_numdiss(n); }

  // Levels where species n (1..numq) of the "a" arrays is not zero on some rank
  const Levels& species_levels(int n) const { return m_now[n - 1]; }
  // Call it (on all ranks) after writing to the water species between two steps. initialize() and finish() do.
  void refresh_levels() { m_now = occupied_levels(0.0_r); }

  // Work arrays that a Process may use inside add_tendencies and diagnose
  // (not in adjust). Their contents do not survive the call.
  const DynScratch& scratch() const { return m_w; }
  // After advance(): velocities averaged over the acoustic steps of the last RK stage, on owned points
  const MassFlux& mean_velocity() const { return m_mean; }

  // The RK-stage pieces below are public only because nvcc requires it of
  // functions that contain device lambdas.
  void thermo_coefficients();
  void advance_tke(int nrk, Real dttmp);
  void pressure_density();
  void hold_out_diabatic(Real dt);
  void conserve_mass();
  struct Water { double all, vapour; };
  Water water(const FArray4& q, Real dt) const;
  void scale_vapour(double f);
  void conserve_water();
  void w_boundaries(const FArray3& w);
  void specific_volume();
  // Levels with a q3d that is not zero or (dt > 0) a tendency that can make it so, on any rank
  std::vector<Levels> occupied_levels(Real dt) const;

private:
  Config m_c;
  Constants m_k;
  Decomp m_d;
  Grid m_g;
  Forcing m_f;
  State m_s;
  Tendencies m_t;
  DynScratch m_w;
  DomainMeans m_means;
  MassFlux m_stage, m_mean;
  FArray3 uten, vten, wten, sadv, t11, t22, thterm, buoy;
  Advection m_adv;
  Sound m_sound;
  void set_scalar_levels(const std::vector<Levels>& l);
  std::vector<Levels> m_now;        // species_levels()
  std::vector<Levels> m_advanced;   // of q3d after advance(), which finish() must exchange
  HaloExchange h_thv, h_uvw, h_pp, h_scal, h_tke, h_rho, h_ppx;
  double m_mass1 = 0, m_mass2 = 0;
  double m_water_due = 0, m_water_made = 0, m_water_removed = 0;
};

} // namespace cm1k

#endif
