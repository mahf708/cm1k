#ifndef CM1K_PROCESS_HPP
#define CM1K_PROCESS_HPP

#include <string>

namespace cm1k {

class DumpWriter;
class Model;

// A component that plugs into the time step (sub-grid turbulence, surface
// fluxes, microphysics, radiation, forcing, diagnostics). The model calls the
// hooks in the order the processes were added; the order of the hooks is the
// order of CM1's main loop:
//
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
// initialize runs once after the state has been set, before the first step. If
// model.restart_dump() is not null the run continues from that dump: read back
// there what write_restart has written, so that a restart gives the same bits.
class Process {
public:
  virtual ~Process() = default;
  virtual std::string name() const = 0;
  // the role it fills: "sgs", "surface", "microphysics", "radiation", or ""
  virtual std::string role() const { return ""; }
  virtual void initialize(Model&) {}
  virtual void add_tendencies(Model&) {}
  virtual void adjust(Model&) {}
  virtual void diagnose(Model&) {}
  virtual void write_restart(DumpWriter&) const {}
};

} // namespace cm1k

#endif
