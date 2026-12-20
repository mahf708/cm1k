#ifndef CM1K_MORRISON_PROCESS_HPP
#define CM1K_MORRISON_PROCESS_HPP

#include "driver/cm1k_process.hpp"
#include "microphysics/cm1k_morrison.hpp"
#include "surface/cm1k_movesfc.hpp"

#include <memory>

namespace cm1k {

// ptype = 5 in the time step. Registers "rain" (accumulated surface rain, cm)
// and "prate" (kg/m2/s); on a moving grid (imove = 1, output_rain >= 1) also
// "rain2", the rain that fell on the ground now below each column; and, when radiation is on, the effective radii "effc",
// "effi", "effs" (micron for radopt = 1, metre for radopt = 2) and, for
// radopt = 1, "effr", "effg", "effis". With output_fallvel = 1 the fall speeds of
// the last step "vtc", "vtr", "vti", "vts", "vtg" (m/s).
class MorrisonProcess : public Process {
public:
  std::string name() const override { return "morrison"; }
  std::string role() const override { return "microphysics"; }
  void initialize(Model& m) override;
  void adjust(Model& m) override;
  void restart_fields(RestartFields& r) override;

  const morrison::Output& output() const { return m_out; }
  const morrison::Params& params() const { return m_scheme->params(); }

private:
  std::unique_ptr<morrison::Morrison> m_scheme;
  morrison::Output m_out;
  FArray1 m_dzq;
  SurfaceMover m_mover;                 // of rain2
};

} // namespace cm1k

#endif
