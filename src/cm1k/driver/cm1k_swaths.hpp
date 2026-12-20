#ifndef CM1K_SWATHS_HPP
#define CM1K_SWATHS_HPP

#include "driver/cm1k_process.hpp"
#include "share/cm1k_farray.hpp"
#include "surface/cm1k_movesfc.hpp"

#include <string>
#include <vector>

namespace cm1k {

// Running extremes since the start of the run ("swaths", end of solve3.F),
// one 2-d field for each switch output_sws ... output_shs of the namelist:
//   sws  wind speed at the lowest level, relative to the ground
//   svs  vertical vorticity at the lowest level (at corner i-1/2, j-1/2)
//   sps  pressure perturbation at the lowest level (the minimum)
//   srs, sgs  rain water, graupel or hail at the lowest level
//   sus  w at the first w level at or above 5 km
//   shs  updraft helicity between 2 and 5 km (Kain et al. 2008)
// With imove = 1 also sws2 ... shs2, which stay with the ground.
class Swaths : public Process {
public:
  std::string name() const override { return "swaths"; }
  std::string role() const override { return "output"; }
  void initialize(Model& m) override;
  void diagnose(Model& m) override;
  void restart_fields(RestartFields& r) override;

  // joins a(i, j) and the present value of `which`; public for nvcc
  void update(Model& m, const std::string& which, const FArray2& a, const FArray2& translated) const;

private:
  struct One { std::string name; FArray2 a, translated; SurfaceMover mover; Real lowest; };
  std::vector<One> m_f;
};

} // namespace cm1k

#endif
