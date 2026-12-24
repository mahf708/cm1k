#ifndef CM1K_MOVESFC_HPP
#define CM1K_MOVESFC_HPP

#include "share/cm1k_comm.hpp"
#include "share/cm1k_farray.hpp"

#include <initializer_list>

namespace cm1k {

class Model;

// movesfc (adv_routines.F). On a moving grid (imove = 1) the ground moves at
// (-umove, -vmove) over the grid: upwind WENO5 and three RK stages, in sub-steps
// with a Courant number of at most 1 (with 4th-order advection of all fields the
// Fortran, which then has narrower halos, takes WENO3). Moves up to 3 fields together; their
// halos are neither used nor set.
class SurfaceMover {
public:
  static constexpr int max_fields = 3;
  // weps[n]: the WENO epsilon of field n over the machine epsilon
  SurfaceMover() = default;
  SurfaceMover(const Model& m, std::initializer_list<Real> weps);
  bool active() const { return m_n > 0; }
  // lowest: no value below this
  void move(const Model& m, std::initializer_list<FArray2> fields, Real lowest = 0.0_r);

private:
  int m_n = 0;
  Kokkos::Array<double, max_fields> m_weps{};
  FArray3 m_start, m_stage, m_next;      // one level for each field
  HaloExchange m_halo;
};

} // namespace cm1k

#endif
