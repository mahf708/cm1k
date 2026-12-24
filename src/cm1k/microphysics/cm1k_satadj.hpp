#ifndef CM1K_SATADJ_HPP
#define CM1K_SATADJ_HPP

#include "driver/cm1k_process.hpp"

namespace cm1k {

// ptype = 6 without fallout (v_t = 0): vapour and liquid only, adjusted to saturation in every step
// (mp_driver.F, ptype = 6; satadj in kessler.F with eqtset = 2). No rain. Used by DYCOMS-II RF01.
class SaturationAdjustment : public Process {
public:
  std::string name() const override { return "saturation_adjustment"; }
  std::string role() const override { return "microphysics"; }
  void adjust(Model& m) override;
};

} // namespace cm1k

#endif
