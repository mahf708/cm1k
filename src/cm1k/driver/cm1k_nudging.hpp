#ifndef CM1K_NUDGING_HPP
#define CM1K_NUDGING_HPP

#include "driver/cm1k_process.hpp"
#include "share/cm1k_farray.hpp"

#include <vector>

namespace cm1k {

// do_lsnudge (lsnudge.F, solve1.F): the same tendency at all points of a level, which brings the domain mean of
// u, v, theta or the vapour (do_lsnudge_u, _v, _th, _qv) towards a profile on the time scale lsnudge_tau. With
// lsnudge_zmin (&cm1k) only levels with their centre above that height.
//
// solve3.F also moves the reference winds u0, v0 and ug, vg towards the profile. They act on the run only with
// irdamp = 1 and lspgrad = 2, which Config refuses together with the nudging of u or v, so that is left out here.
class Nudging : public Process {
public:
  std::string name() const override { return "large_scale_nudging"; }
  void initialize(Model& m) override;
  void add_tendencies(Model& m) override;

private:
  std::vector<Real> m_target[4];   // theta, vapour, u, v at the model levels
};

} // namespace cm1k

#endif
