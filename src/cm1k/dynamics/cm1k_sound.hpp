#ifndef CM1K_SOUND_HPP
#define CM1K_SOUND_HPP

#include "dynamics/cm1k_adv.hpp"
#include "share/cm1k_state.hpp"

namespace cm1k {

// Number of acoustic steps per time step (misclibs.F dtsmall). psolver = 3 is
// vertically implicit, so only dx and dy limit it; dz > 0 stands for psolver = 2,
// which is explicit and limited by dz too. Above 192 steps it throws, or
// with `shortened` (adapt_dt = 1) returns 192 and the time step that allows it.
int acoustic_steps(Real dx, Real dy, double dbldt, double* shortened = nullptr, Real dz = 0);

// Port of sound.F (psolver = 3): the Klemp-Wilhelmson time-split acoustic
// steps of one RK stage, explicit in the horizontal and implicit in the
// vertical, with divergence damping (kdiv) and off-centering (alph).
// With Args::psolver = 2: sounde.F, explicit in the vertical too (no alph).
class Sound {
public:
  struct Args {
    int nrk = 1, nsound = 0, psolver = 3;
    Real dt = 0, alph = 0, kdiv = 0, cp = 0;
    // in: tendencies over the stage, total pi (piadv), theta_rho (thv),
    // ppterm = pi * R/cv-like factor, ppten
    FArray3 uten, vten, wten, piadv, thv, ppterm, ppten;
  };
  Sound() = default;
  Sound(const Decomp& d, const Grid& g, const DynScratch& w);

  // Advances s.u3d, v3d, w3d, pp3d. avg.u, v, w return the velocities averaged over
  // the small steps (owned points; w at levels 2..nk). On the last stage s.ppx
  // gets the divergence-damping term for the next time step. Reads u, v, w and
  // pi of the start of the time step from s.ua, va, wa, ppi.
  void run(const Args& a, const State& s, const MassFlux& avg);

  // public for nvcc (device lambdas)
  void run_explicit(const Args& a, const State& s, const MassFlux& avg, int nloop, Real dts);

private:
  Grid m_g;
  DynScratch m_w;
  FArray2 m_col;            // coefficients that depend on the level only
  HaloExchange m_ppd;
};

} // namespace cm1k

#endif
