#ifndef CM1K_TIME_VARYING_HPP
#define CM1K_TIME_VARYING_HPP

#include "driver/cm1k_process.hpp"
#include "share/cm1k_types.hpp"

#include <array>
#include <vector>

namespace cm1k {

struct ProfileFile;

// Large-scale forcing (do_lsforce_tv) and nudging (do_lsnudge_tv) from files with profiles at a series of
// times: lsforce_tv.F of CM1_ASR_CPs. The profiles are interpolated in height once, in double precision, and in
// time at the start of every step.
//
// Forcing: wls (m/s) becomes the subsidence wprof; thl_adv (K/s), qt_adv (kg/kg/s), u_adv and v_adv (m/s2) the
// tendencies thfrc, qvfrc, ufrc and vfrc, which LargeScaleForcing adds; ug and vg (m/s, relative to the ground)
// the geostrophic wind, minus the velocity of the grid.
// Nudging: adds -rate (<X> - target) to theta (K), qv (kg/kg), u and v (m/s, relative to the ground), the same
// at all points of a level; <X> is the domain mean at the start of the step.
// Radiative heating (do_radheat_tv, not in CM1): the temperature tendency dtdt (K/s) of radheat_tv.dat, divided by
// the Exner function of the base state, becomes thfrc.
//
// Surface pressure (do_ps_tv, not in CM1): the walls and the lid keep the dry mass, so a column that the forcing warms gains
// pressure, while real air flows out of it. Here the dry mass that apmasscon = 1 restores follows the domain mean of the
// surface pressure to the values of ps_tv.dat, within about 10 minutes. The correction is uniform in the Exner function: it
// changes neither theta nor the hydrostatic balance. The mass is in the restart files (mass1).
//
// Nothing else goes to the restart files: the profiles depend on the time and the files only.
class TimeVaryingForcing : public Process {
public:
  using Profile = std::vector<Real>;                    // [k - 1]
  std::string name() const override { return "time_varying_forcing"; }
  std::string role() const override { return "time_varying_forcing"; }
  void initialize(Model& m) override;                   // throws if the files do not cover the levels or the run
  void prepare(Model& m) override;
  void add_tendencies(Model& m) override;

  void update_forcing(Model& m, double mtime);          // Model::forcing() at time mtime
  // q: 0 theta, 1 qv, 2 u, 3 v. Tendency and target of the last step (at the start: none, and the target then)
  const Profile& tendency(int q) const { return m_tendency[std::size_t(q)]; }
  const Profile& target(int q) const { return m_target[std::size_t(q)]; }
  const std::vector<double>& rate(int q) const { return m_rate[std::size_t(q)]; }

private:
  void update_targets(const Model& m, double mtime);
  void update_above(Model& m, double mtime);
  void update_mass(Model& m);
  void update_heating(Model& m, double mtime);
  // [k - 1 + levels*(column + columns*time)]
  std::vector<double> m_forcing, m_targets, m_heating;
  std::array<std::vector<double>, 4> m_rate;
  std::array<Profile, 4> m_tendency, m_target;
  double m_max_rate = 0;
  std::vector<double> m_above;     // fix_top_subsidence = 2: th, qv, u, v one level above the top, [q + 4*time]
};

} // namespace cm1k

#endif
