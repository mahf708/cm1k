#ifndef CM1K_DIAG_HPP
#define CM1K_DIAG_HPP

#include "driver/cm1k_model.hpp"

#include <vector>

namespace cm1k {

// Domain extremes and integrals, named as in CM1's statistics file
// (statpack.F). Collective.
struct Stats {
  double umax, umin, vmax, vmin, wmax, wmin;   // m/s, at the velocity points
  double thpmax, thpmin;                       // theta minus base state, K
  double ppimax, ppimin;                       // Exner function minus base state
  double qvmax, qvmin;                         // kg/kg
  double cflmax;                               // as calccflquick; infinite if a velocity is NaN
  double mass_error;                           // dry mass / initial dry mass - 1
};
Stats domain_stats(Model& m);

// Horizontal means, named as in CM1's domain diagnostics (domaindiag.F) where
// the definition is the same. Index k-1 for level k. Collective.
struct Profiles {
  std::vector<double> u, v, th, qv, prs, rho;     // means at scalar levels, 1..nk
  std::vector<double> upup_zh, vpvp_zh;           // variances of u, v averaged to scalar points, 1..nk
  // at w levels 1..nk (zero at k = 1)
  std::vector<double> wpwp_zf;                    // variance of w
  // resolved fluxes <w'x'> with x interpolated linearly to w levels; CM1's own
  // ufr, thfr and qvfr use the flux of its advection scheme instead
  std::vector<double> upwp_lin, vpwp_lin, wpthp_lin, wpqvp_lin;
};
Profiles horizontal_profiles(const Model& m);

} // namespace cm1k

#endif
