#ifndef CM1K_SIMPLERAD_HPP
#define CM1K_SIMPLERAD_HPP

#include "driver/cm1k_process.hpp"
#include "share/cm1k_farray.hpp"

namespace cm1k {

// Longwave cooling of the stratocumulus cases DYCOMS-II RF01 and RF02 (testcase 4 and 5), from the
// liquid water of the column only: Stevens et al. (2005), eq. 3; simplerad in testcase_simple_phys.F.
// F(z) = f0 exp(-Q(z,top)) + f1 exp(-Q(0,z)) + rhoi cp D (0.25 (z-zi)^(4/3) + zi (z-zi)^(1/3)) above zi,
// Q = 85 m2/kg times the liquid water path, zi: where total water crosses 8 g/kg.
//
// Registers "frad" (W/m2, at w levels, upward) and "zir" (zi, m), as of the start of the last step.
// The heating is -dF/dz/(cp rhoi) with the fixed density rhoi = 1.12 kg/m3, and goes to theta without the
// Exner function, both as in the Fortran.
class SimpleRadiation : public Process {
public:
  static constexpr Real qcrit = 0.008_r, f0 = 70.0_r, f1 = 22.0_r, kappa = 85.0_r, alphaz = 1.0_r, rhoi = 1.12_r, bigd = 3.75e-6_r;
  std::string name() const override { return "simple_radiation"; }
  std::string role() const override { return "radiation"; }
  void initialize(Model& m) override;
  void add_tendencies(Model& m) override;
  void restart_fields(RestartFields& r) override;

private:
  FArray3 m_frad;
  FArray2 m_zir;
};

} // namespace cm1k

#endif
