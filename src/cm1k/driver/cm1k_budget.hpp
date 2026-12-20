#ifndef CM1K_BUDGET_HPP
#define CM1K_BUDGET_HPP

#include "driver/cm1k_process.hpp"
#include "share/cm1k_farray.hpp"

#include <array>
#include <string>
#include <vector>

namespace cm1k {

struct Series;

// Budgets of theta, water vapour, u and v (horizontal means by level), and of
// the water and the energy of the whole domain. On with budgets = 1 in the
// namelist group &cm1k. It reads the model and changes nothing.
//
// Measured where the parts of the time step meet, so that the terms add up to
// the change of the state:
//   damp   Rayleigh damping; for u and v also the geostrophic forcing
//   rad, sgs, frc, other   what the radiation, the sub-grid scheme (with the
//          surface fluxes), the large-scale forcing and any other process added
//          to the tendencies
//   dyn    the rest of what the dynamics did: advection (with the scheme's
//          diffusion), divergence, pressure gradient, Coriolis force, subsidence, the
//          correction of the dry mass
//   mp     microphysics
// The tendencies act at the density of the beginning of the step; what its
// change makes of them (a millionth) is in dyn.
//
// Needs one sum over the ranks per step and a few kernels per level.
class Budget : public Process {
public:
  enum Term { Damp, Rad, Sgs, Frc, Other, Dyn, Mp, NTerm };
  enum Quantity { Theta, Qv, U, V, Water, Energy, NQuantity };   // the last two per m2

  std::string name() const override { return "budget"; }
  std::string role() const override { return "output"; }
  void initialize(Model& m) override;
  void restart_fields(RestartFields& r) override;

  // Called by Model::step. tendencies(): after `process` (empty: after
  // Dyncore::begin_tendencies) has added to the tendencies. state(): after the
  // dynamics (Dyn) and after the microphysics (Mp).
  void begin(Model& m);
  void tendencies(Model& m, const std::string& process);
  void state(Model& m, Term after);
  void end(Model& m);

  // Mean tendencies since the last call, for cm1out_diag.nc. `keep`: do not start over.
  std::vector<Series> profiles(const Model& m, bool keep = false);
  // Water (kg/m2) and energy (J/m2) that each term brought since the start of
  // the run, for cm1out_stats.nc
  std::vector<Series> totals(const Model& m) const;
  double total(Term t, Quantity q) const { return m_total[std::size_t(t)][std::size_t(q - Water)]; }
  double rain() const { return m_rain; }                // kg/m2 that fell out
  double rain_energy() const { return m_rain_energy; }  // J/m2 that the rain took along, if it was all liquid

  void sum_levels(Model& m, bool of_tendencies, std::vector<double>& out) const;   // public for nvcc
  std::array<double, 2> sum_rain(Model& m) const;

private:
  std::vector<double> m_state, m_next, m_tend, m_tend_next;   // level sums [k*NQuantity + q], this rank
  std::vector<double> m_step;                                 // [term][k][q], this step
  std::vector<double> m_mean;                                 // the same, time integral since the last output
  std::array<std::array<double, 2>, NTerm> m_total{};
  double m_rain = 0, m_rain_energy = 0, m_interval = 0;
  bool m_valid = false;                                       // m_state is the present state
  int m_nk = 0;
  double& step(Term t, int k, int q) { return m_step[(std::size_t(t)*std::size_t(m_nk) + std::size_t(k))*NQuantity + std::size_t(q)]; }
  double mean(Term t, int k, int q) const { return m_mean[(std::size_t(t)*std::size_t(m_nk) + std::size_t(k))*NQuantity + std::size_t(q)]; }
  // m_mean in the restart file: a double is the exact sum of three floats
  FArray1 m_part[3];
  void pack();
  void unpack();
  bool m_unpack = false;
};

} // namespace cm1k

#endif
