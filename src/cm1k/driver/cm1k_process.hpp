#ifndef CM1K_PROCESS_HPP
#define CM1K_PROCESS_HPP

#include <string>

namespace cm1k {

class Model;
class RestartFields;

// A component that plugs into the time step (sub-grid turbulence, surface
// fluxes, microphysics, radiation, forcing, diagnostics). The model calls the
// hooks in the order the processes were added; the order of the hooks is the
// order of CM1's main loop:
//
//   prepare          start of the step, before the dynamics' own tendencies: update
//                    what depends on time only (forcing profiles).
//   add_tendencies   during solve1. State "a" arrays are at time n; docs/STATE.md
//                    lists which halo points are valid. Add to model.ten() (never overwrite): uten1, vten1,
//                    wten1, thten1, qten, tketen.
//   adjust           after the RK steps (mp_driver). Update th3d, q3d, pp3d,
//                    rho and prs on owned points; halos are exchanged later.
//                    Do not touch u3d, v3d, w3d, tke3d: their halo messages
//                    are in flight.
//   diagnose         end of step, from the state at n+1 (sfc_and_turb):
//                    eddy viscosities, surface fluxes, radiation, statistics.
//
// Faces on a rank boundary (u at ni+1, v at nj+1) belong to both ranks, and no
// exchange reconciles them: compute uten1 and vten1 there on both ranks, from
// the same inputs, so that the two copies stay identical.
//
// initialize runs once after the state has been set, before the first step.
//
// restart_fields declares what the process keeps from step to step (see
// io/cm1k_restart.hpp). On a restart the model calls initialize, which must
// allocate and register the fields, and then fills those declared as carried.
// Model::restoring() is true meanwhile: do not advance or reset them there.
// Processes are restored one after the other, so initialize may recompute
// derived fields from the state and from processes that were added before.
class Process {
public:
  virtual ~Process() = default;
  virtual std::string name() const = 0;
  // the role it fills: "sgs", "surface", "microphysics", "radiation", "output", or ""
  virtual std::string role() const { return ""; }
  virtual void initialize(Model&) {}
  virtual void prepare(Model&) {}
  virtual void add_tendencies(Model&) {}
  virtual void adjust(Model&) {}
  virtual void diagnose(Model&) {}
  virtual void restart_fields(RestartFields&) {}
};

} // namespace cm1k

#endif
