#ifndef CM1K_MEANS_HPP
#define CM1K_MEANS_HPP

#include "share/cm1k_comm.hpp"
#include "share/cm1k_config.hpp"
#include "share/cm1k_state.hpp"

#include <vector>

namespace cm1k {

// Domain means of the "a" arrays at the scalar levels 1..nk (testcase_simple_phys.F, get_avg_uvtq): u and v
// relative to the grid, full theta, water vapour.
//
// The Fortran adds terms of working precision in double precision, in the order of the points, so its last bit
// can depend on the number of ranks. Here the sums are exact (ExactSum), so that the means, and with them the
// run, do not depend on the ranks or the device. In single precision both round to the same mean, except
// where the exact mean lies within the Fortran's round-off (about 1e-14) of the midpoint of two numbers.
class DomainMeans {
public:
  FArray1 u, v, th, qv;                              // on the device
  std::vector<Real> u_host, v_host, th_host, qv_host;   // [k - 1]
  void compute(const Config& c, const Decomp& d, const Grid& g, const State& s);
};

} // namespace cm1k

#endif
