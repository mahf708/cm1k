#ifndef CM1K_NUDGING_HPP
#define CM1K_NUDGING_HPP

#include "driver/cm1k_process.hpp"
#include "share/cm1k_farray.hpp"

namespace cm1k {

// do_lsnudge with do_lsnudge_qv (lsnudge.F, solve1.F): the same tendency at all
// points of a level, which brings the domain mean of the vapour towards a
// profile on the time scale lsnudge_tau. With lsnudge_zmin (&cm1k) only levels
// with their centre above that height.
class Nudging : public Process {
public:
  std::string name() const override { return "large_scale_nudging"; }
  void initialize(Model& m) override;
  void add_tendencies(Model& m) override;

private:
  FArray<1, HostSpace> m_target;   // at the model levels
  FArray1 m_tend;
};

} // namespace cm1k

#endif
