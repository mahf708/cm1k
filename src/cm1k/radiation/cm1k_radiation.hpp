#ifndef CM1K_RADIATION_HPP
#define CM1K_RADIATION_HPP

#include "driver/cm1k_process.hpp"
#include "radiation/cm1k_rrtmg.hpp"
#include "share/cm1k_config.hpp"
#include "share/cm1k_constants.hpp"

#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace cm1k {

// Where the sun is, as radiation_driver.F computes it
struct Sun {
  Real julian = 0;      // day of the year, with fraction; 0 on January 1st at 0 UTC
  Real declin = 0;      // declination [rad]
  Real solcon = 0;      // solar flux at the top of the atmosphere [W/m2]
  Real coszen = 0;      // cosine of the zenith angle, half a radiation interval ahead
};
Sun sun_at(const Config::Radiation& o, int testcase, double mtime, Real dtrad);

// The options with ctrlat and ctrlon at the middle of the radiation interval, where coszen is taken (do_sun_tv;
// at the last time of the file after it)
Config::Radiation at_position(Config::Radiation o, double mtime, Real dtrad);

// The atmosphere above the model top for RRTMG, from the input_sounding of the
// run (rad_background_from_sounding): starts at the top scalar level, height ztm
// and Exner function pitop, and goes on with the sounding's levels above it.
// Throws if there are none or the result is not physical.
struct Background {
  std::vector<Real> p, t, q;     // hPa, K, kg/kg; bottom first
  int saturated = 0;             // levels where condensate was taken out
};
Background background_above(const InputSounding& s, const Constants& c, Real ztm, Real pitop);

// radopt = 2 in the time step (radiation_driver.F and its use in solve1.F):
// RRTMG at the start and then every dtrad seconds, at the end of the step, from
// the new state and the microphysics' effective radii. The heating is added to
// the theta tendency of every step until the next call.
//
// Registers, with the Fortran's names, the heating swten and lwten (K/s, at
// constant volume: what thten1 gets times the Exner function and cp/cv) and the
// 2-d fluxes of rrtmg::LwOutput and SwOutput. Nothing has a valid halo.
class Radiation : public Process {
public:
  std::string name() const override { return "rrtmg"; }
  std::string role() const override { return "radiation"; }
  void initialize(Model& m) override;
  void add_tendencies(Model& m) override;
  void diagnose(Model& m) override;
  void restart_fields(RestartFields& r) override;

  // Reads the tables, allocates and registers; initialize() also gets the heating
  void setup(Model& m);
  // Horizontal means of the last call, by level, in the registered columns
  // swtenc_mean, lwtenc_mean (clear-sky heating, K/s) and cldfra_mean; only if
  // there is profile output (diagfrq > 0)
  std::vector<std::pair<const char*, FArray1>> means() const { return {{"swtenc", m_mean[0]}, {"lwtenc", m_mean[1]}, {"cldfra", m_mean[2]}}; }

  // Calls RRTMG now
  void call(Model& m);
  // The inputs of RRTMG for a block of columns (but not x.coszen)
  void load(const Model& m, const rrtmg::Columns& x) const;

  const rrtmg::LwOutput& longwave() const { return m_lw; }
  const rrtmg::SwOutput& shortwave() const { return m_sw; }
  double next_call() const { return m_radtim; }
  double seconds() const { return m_seconds; }     // spent in call(), this rank
  int calls() const { return m_calls; }
  int block_columns() const { return m_scheme->block_columns(); }
  // What the user should know about these options, empty if nothing
  std::vector<std::string> warnings(const Model& m) const;

  // Time of the first call after step nstep, from the steps since t = 0
  static double next_call_after(int nstep, double mtime, Real dt, Real dtrad);

private:
  void update_above(const Model& m);     // do_rad_tv
  std::vector<std::pair<const char*, FArray2*>> fluxes();
  std::unique_ptr<rrtmg::Rrtmg> m_scheme;
  rrtmg::LwOutput m_lw;
  rrtmg::SwOutput m_sw;
  Real m_dtrad = 0;
  double m_longest = 0;     // the longest step at a call so far, if above dtrad: the interval is never shorter again
  bool m_adaptive = false;
  double m_radtim = 0, m_seconds = 0;
  int m_calls = 0;
  int m_saturated = 0;      // Background::saturated
  FArray3 m_cldfra;         // output_radten_cldfra = 1
  FArray1 m_mean[3];
};

} // namespace cm1k

#endif
