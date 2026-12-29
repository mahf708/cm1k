#ifndef CM1K_RRTMG_HPP
#define CM1K_RRTMG_HPP

#include "radiation/cm1k_rrtmg_lw.hpp"
#include "radiation/cm1k_rrtmg_sw.hpp"

#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace cm1k::rrtmg {

// RRTMG longwave and shortwave radiation for the owned columns (1:ni, 1:nj) of
// this rank. It needs far more memory per column than the dynamics, so it
// works through the domain in blocks of columns: for each block it asks the
// caller to fill the inputs, then writes the heating rates and fluxes.
class Rrtmg {
public:
  struct Options {
    int ni = 0, nj = 0, nk = 0;
    Real g = 0;
    Real p_top = 0;                        // base-state pressure at the model top [Pa]
    int year = 2000;                       // sets the CO2 concentration
    Real co2_ppm = -1, ch4_ppm = -1, n2o_ppm = -1;   // by volume; negative: that of the year for CO2, RRTMG's in CM1 for the others
    std::string data_dir;                  // of RRTMG_LW_DATA and RRTMG_SW_DATA (read_data_file)
    size_t scratch_bytes = size_t(4) << 30;   // device memory for the work arrays during a call
    int ncol = 0;                          // columns in a block; 0: as many as scratch_bytes holds
    // Sunlight in five of the 14 bands enters RRTMG at the first layer above
    // 96 hPa. The shortwave has one layer above the model, centred at half the
    // pressure of the model top, so with a top below the 191 hPa level there is
    // no such layer, and the Fortran loses the light of those bands (7.2%).
    // true: they get it. No effect with a higher top.
    bool full_sun = false;
    bool rcemip_ozone = false;             // the ozone profile of RCEMIP (Profiles::ozone)
    bool no_cfc = false;                   // no CCl4 and CFCs in the longwave
    bool dry_paths = false;                // cloud water paths q*rho*dz (cm1-ucla 6bb2236) instead of q*dp/g, 1+qv times as much
    bool clear_sky = false;                // also the clear-sky heating, for `done` of run()
  };
  // Fills x for columns 0 <= c < x.n, the points (x.i(c), x.j(c)), in a device kernel
  using Loader = std::function<void(const Columns& x)>;
  using Seeds = Columns::Seeds;

  // Collective: one rank reads the data files.
  Rrtmg(const Options& o, const Decomp& d);

  // The sounding the run started from (hPa with decreasing pressure, K, kg/kg).
  // Where it reaches above the model top it replaces the mean atmosphere and
  // the constant humidity used there otherwise.
  // p_o3, o3: ozone (hPa, mass mixing ratio) for the whole atmosphere, in layers around these pressures, instead of RRTMG's annual mean.
  void set_background(const std::vector<Real>& p, const std::vector<Real>& t, const std::vector<Real>& q,
                      const std::vector<Real>& p_o3 = {}, const std::vector<Real>& o3 = {});

  // solcon: solar flux at the top of the atmosphere [W/m2]. Throws where the
  // Fortran stops. done(x) is called after each block, with the clear-sky heating.
  void run(Real solcon, const Loader& load, const LwOutput& lw, const SwOutput& sw, const Loader& done = {}, const Seeds& seeds = {}) const;

  int nlayers() const { return m_nlayers; }      // of the longwave
  int block_columns() const { return m_ncol; }   // less if a call found too little memory
  size_t scratch_bytes(int ncol) const;

private:
  Options m_o;
  std::shared_ptr<const LwTableData> m_lw_tables;
  std::shared_ptr<const SwTableData> m_sw_tables;
  Kokkos::View<Real*, Device> m_profile_data;
  Profiles m_profiles;
  std::unique_ptr<LongwaveScheme> m_lw;
  std::unique_ptr<ShortwaveScheme> m_sw;
  int m_nlayers = 0, m_rank = 0;
  mutable int m_ncol = 0;
};

} // namespace cm1k::rrtmg

#endif
