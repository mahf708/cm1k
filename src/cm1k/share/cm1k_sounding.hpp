#ifndef CM1K_SOUNDING_HPP
#define CM1K_SOUNDING_HPP

#include "cm1k_types.hpp"

#include <string>
#include <vector>

namespace cm1k {

// The file input_sounding, as base.F reads it for isnd = 7 (theta and vapour) and 16 (theta_l and total water): surface pressure (hPa), theta (K) and
// water (g/kg) in the first line, then height (m), theta_l (K), total water (g/kg), u and v (m/s).
// Level 0 is the surface, with the wind extrapolated from the two levels above.
struct InputSounding {
  std::vector<Real> z, thl, qt, u, v;   // qt in kg/kg
  Real p_sfc = 0;                       // Pa
  bool empty() const { return z.empty(); }
  int levels() const { return int(z.size()); }
  double checksum() const;              // a whole number below 2^52; 0 if empty
  // Throws if the file cannot be used: fewer than two levels above the surface,
  // something that is not a number, or heights that do not increase
  // With `surface_twice` the first level may be at z = 0, a second value for the ground (isnd = 7): the
  // lowest layer then has no depth, and the wind of the ground is that of this level.
  static InputSounding read(const std::string& path, bool surface_twice = false);
};

} // namespace cm1k

#endif
