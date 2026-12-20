#ifndef CM1K_SOUND_HPP
#define CM1K_SOUND_HPP

#include "dynamics/cm1k_adv.hpp"
#include "share/cm1k_state.hpp"

namespace cm1k {

// Number of acoustic steps per time step for psolver = 3 (misclibs.F dtsmall):
// vertically implicit, so only dx and dy limit it. Above 192 steps it throws, or
// with `shortened` (adapt_dt = 1) returns 192 and the time step that allows it.
int acoustic_steps(Real dx, Real dy, double dbldt, double* shortened = nullptr);

// Port of sound.F (psolver = 3): the Klemp-Wilhelmson time-split acoustic
// steps of one RK stage, explicit in the horizontal and implicit in the
// vertical, with divergence damping (kdiv) and off-centering (alph).
class Sound {
public:
  struct Args {
    int nrk = 1, nsound = 0;
    Real dt = 0, alph = 0, kdiv = 0, cp = 0;
    // in: tendencies over the stage, total pi (piadv), theta_rho (thv),
    // ppterm = pi * R/cv-like factor, ppten
    FArray3 uten, vten, wten, piadv, thv, ppterm, ppten;
  };
  Sound() = default;
  Sound(const Decomp& d, const Grid& g, const DynScratch& w);

  // Advances s.u3d, v3d, w3d, pp3d. avg returns the velocities averaged over
  // the small steps (not yet multiplied by density). On the last stage s.ppx
  // gets the divergence-damping term for the next time step.
  void run(const Args& a, const State& s, const MassFlux& avg);

private:
  Grid m_g;
  DynScratch m_w;
  HaloExchange m_ppd;
};

} // namespace cm1k

#endif
