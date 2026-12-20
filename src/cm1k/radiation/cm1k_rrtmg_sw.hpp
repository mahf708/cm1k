#ifndef CM1K_RRTMG_SW_HPP
#define CM1K_RRTMG_SW_HPP

#include "radiation/cm1k_rrtmg_common.hpp"
#include "radiation/cm1k_rrtmg_sw_tables.hpp"

namespace cm1k::rrtmg {

// Results, at the points (i(c), j(c)) of the columns; W/m2, positive in the
// direction of the name; all zero where the sun is below the horizon.
struct SwOutput {
  FArray3 swten, swtenc;                                         // heating of layers 1:nk [K/s]; swtenc is optional
  FArray2 swupt, swuptc, swdnt, swdntc;                          // up, down at the top of the atmosphere
  FArray2 swupb, swupbc, swdnb, swdnbc;                          // ... at the surface
  FArray2 gsw, swcf;                                             // net at the surface; effect of clouds on net at the top
  FArray2 swddir, swddni, swddif;                                // at the surface: direct, direct normal, diffuse
  FArray2 swdownc, swddnic, swddirc;                             // clear sky: down, direct normal, direct
};

// RRTMG_SWRAD (module_ra_rrtmg_sw.F of cm1-ucla) for a block of columns, as the
// model calls it: McICA with maximum-random overlap, cloud radii from the
// microphysics, no aerosol, one layer between the model top and space.
class ShortwaveScheme {
public:
  ShortwaveScheme(const SwTables& t, const Profiles& p, int nk, Real co2, bool full_sun = false, bool limit_direct = false)
    : m_t(t), m_p(p), m_nk(nk), m_co2(co2), m_full_sun(full_sun), m_limit_direct(limit_direct) {}
  void set_profiles(const Profiles& p) { m_p = p; }
  size_t scratch_bytes(int ncol) const;
  // solcon: solar flux at the top of the atmosphere [W/m2]. Returns 0 or an Error.
  int run(const Columns& x, const Clouds& clouds, Real solcon, char* scratch, int ncol, const SwOutput& out) const;

private:
  SwTables m_t;
  Profiles m_p;
  int m_nk;
  Real m_co2;
  bool m_full_sun, m_limit_direct;
};

} // namespace cm1k::rrtmg

#endif
