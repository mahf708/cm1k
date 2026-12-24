#ifndef CM1K_RRTMG_LW_HPP
#define CM1K_RRTMG_LW_HPP

#include "radiation/cm1k_rrtmg_common.hpp"
#include "radiation/cm1k_rrtmg_lw_tables.hpp"

namespace cm1k::rrtmg {

// Results, at the points (i(c), j(c)) of the columns; W/m2, positive in the
// direction of the name. Clear-sky heating is optional (leave it unallocated).
struct LwOutput {
  FArray3 lwten, lwtenc;                                         // heating of layers 1:nk [K/s], all sky and clear sky
  FArray2 lwupt, lwuptc, lwdnt, lwdntc;                          // up, down at the top of the atmosphere
  FArray2 lwupb, lwupbc, lwdnb, lwdnbc;                          // ... at the surface
  FArray2 glw, olr, lwcf;                                        // lwdnb, lwupt, lwuptc - lwupt
};

// RRTMG_LWRAD (module_ra_rrtmg_lw.F of cm1-ucla) for a block of columns, as the
// model calls it: McICA with maximum-random overlap, cloud radii from the
// microphysics, no aerosol. Splits each column into one kernel for the state of
// the gas and the clouds, one per spectral band and one for the heating rates.
class LongwaveScheme {
public:
  // nlayers: the model's nk layers and layers of about 4 hPa above them
  LongwaveScheme(const LwTables& t, const Profiles& p, int nk, int nlayers, Real co2, Real ch4 = kCh4, Real n2o = kN2o)
    : m_t(t), m_p(p), m_nk(nk), m_nl(nlayers), m_co2(co2), m_ch4(ch4), m_n2o(n2o) {}
  void set_profiles(const Profiles& p) { m_p = p; }
  size_t scratch_bytes(int ncol) const;
  // Returns 0 or an Error
  int run(const Columns& x, const Clouds& clouds, char* scratch, int ncol, const LwOutput& out) const;

private:
  LwTables m_t;
  Profiles m_p;
  int m_nk, m_nl;
  Real m_co2, m_ch4, m_n2o;
};

// rrtmg_lwinit: nlayers for the pressure p_top [Pa] at the model top
int lw_nlayers(int nk, Real p_top);

} // namespace cm1k::rrtmg

#endif
