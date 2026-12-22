#ifndef CM1K_SOUNDING_HPP
#define CM1K_SOUNDING_HPP

#include "cm1k_types.hpp"

#include <string>
#include <vector>

namespace cm1k {

struct Constants;

// The file input_sounding, as base.F reads it for isnd = 7 and 16: surface pressure (hPa), theta (K) and
// water (g/kg) in the first line, then height (m), theta (K), water (g/kg), u and v (m/s).
// Level 0 is the surface, with the wind extrapolated from the two levels above.
struct InputSounding {
  std::vector<Real> z, thl, qt, u, v;   // qt in kg/kg
  bool thetal_qt = true;                // thl and qt are theta_l and total water (isnd = 16, or isnd = 7 with
                                        // snd_thl_qt = 1); false: theta and water vapour (isnd = 7)
  Real p_sfc = 0;                       // Pa
  bool empty() const { return z.empty(); }
  int levels() const { return int(z.size()); }
  double checksum() const;              // a whole number below 2^52; 0 if empty
  // Throws if the file cannot be used: fewer than two levels above the surface,
  // something that is not a number, or heights that do not increase
  // In a theta and vapour file the first level may be at z = 0, a second value for the ground: the lowest
  // layer then has no depth, and the wind of the ground is that of this level.
  static InputSounding read(const std::string& path, bool thetal_qt = true);
};

// A theta and vapour sounding on its own levels: hydrostatic pressure (Pa), temperature (K), vapour (kg/kg;
// 0.1% relative humidity where the file has less than 1e-12) and relative humidity
struct SoundingLevels {
  std::vector<Real> p, t, qv, rh;
  Real pi_sfc = 0, thv_sfc = 0;
  static SoundingLevels of(const InputSounding& s, const Constants& c);
};

} // namespace cm1k

#endif
