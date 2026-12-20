#include "surface/cm1k_movesfc.hpp"

#include "driver/cm1k_model.hpp"
#include "dynamics/cm1k_flux.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cm1k {

SurfaceMover::SurfaceMover(const Model& m, std::initializer_list<Real> weps) : m_n(int(weps.size())) {
  if (m_n < 1 || m_n > max_fields) throw std::runtime_error("cm1k: SurfaceMover moves 1 to 3 fields");
  std::transform(weps.begin(), weps.end(), m_weps.data(), [](Real x) { return double(x*phys::epsilon); });
  const auto& b = m.grid().b;
  auto a = [&](const char* n) { return FArray3(n, {b.ib, b.jb, 1}, {b.ie, b.je, m_n}); };
  m_start = a("sfc_start"); m_stage = a("sfc_stage"); m_next = a("sfc_next");
  m_halo = HaloExchange("surface_move", m.decomp(), {HaloField{m_stage, Stagger::C, 3, kFaces, 1, m_n}});
}

void SurfaceMover::move(const Model& m, std::initializer_list<FArray2> fields, Real lowest) {
  if (int(fields.size()) != m_n) throw std::runtime_error("cm1k: SurfaceMover was made for another number of fields");
  const auto& b = m.grid().b;
  const int ni = b.ni, nj = b.nj;
  const Real umove = m.config().umove, vmove = m.config().vmove, dt = m.dt();
  const Real rdx = m.grid().rdx, rdy = m.grid().rdy;
  // the Fortran uses the smallest spacing of xf and yf; the grid is uniform here
  const Real cmove = dt*( std::fabs(umove)/m.grid().dx + std::fabs(vmove)/m.grid().dy );
  constexpr Real cfl_move = 1.0_r;      // constants.F
  if (!(cmove <= 50.0_r*cfl_move))
    throw std::runtime_error("cm1k: the surface moves by " + std::to_string(cmove) + " grid spacings in one step; check umove, vmove and dt");
  const int nsub = cmove > cfl_move ? int(std::ceil(cmove/cfl_move)) : 1;
  const Real dtsub = dt/Real(nsub);

  const int nf = m_n;
  const auto start = m_start, stage = m_stage, next = m_next;
  const auto weps = m_weps;
  Kokkos::Array<FArray2, max_fields> a;
  std::copy(fields.begin(), fields.end(), a.data());
  const bool in_x = std::fabs(umove) > 0.01_r, in_y = std::fabs(vmove) > 0.01_r;
  Kokkos::parallel_for("sfc_move_in", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) {
    for (int n = 1; n <= nf; ++n) stage(i, j, n) = start(i, j, n) = a[n - 1](i, j);
  });
  for (int isub = 1; isub <= nsub; ++isub) {
    for (int nrk = 1; nrk <= 3; ++nrk) {
      const Real tem = dtsub/Real(4 - nrk);
      m_halo.exchange();
      Kokkos::parallel_for("sfc_move", box3(1, ni, 1, nj, 1, nf), KOKKOS_LAMBDA(int i, int j, int n) {
        const auto& s = stage;
        const double eps = weps[n - 1];
        auto west = [&](int f) {        // value at the face between f-1 and f
          return umove >= 0.0_r ? flux::weno5(s(f + 2, j, n), s(f + 1, j, n), s(f, j, n), s(f - 1, j, n), s(f - 2, j, n), eps)
                                : flux::weno5(s(f - 3, j, n), s(f - 2, j, n), s(f - 1, j, n), s(f, j, n), s(f + 1, j, n), eps);
        };
        auto south = [&](int f) {
          return vmove >= 0.0_r ? flux::weno5(s(i, f + 2, n), s(i, f + 1, n), s(i, f, n), s(i, f - 1, n), s(i, f - 2, n), eps)
                                : flux::weno5(s(i, f - 3, n), s(i, f - 2, n), s(i, f - 1, n), s(i, f, n), s(i, f + 1, n), eps);
        };
        const Real ddx = in_x ? west(i + 1)-west(i) : 0.0_r;
        const Real ddy = in_y ? south(j + 1)-south(j) : 0.0_r;
        next(i, j, n) = Kokkos::fmax( lowest, start(i, j, n)+tem*( umove*ddx*rdx+vmove*ddy*rdy ) );
      });
      Kokkos::parallel_for("sfc_move_stage", box3(1, ni, 1, nj, 1, nf), KOKKOS_LAMBDA(int i, int j, int n) {
        stage(i, j, n) = next(i, j, n);
        if (nrk == 3) start(i, j, n) = next(i, j, n);
      });
    }
  }
  Kokkos::parallel_for("sfc_move_out", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) {
    for (int n = 1; n <= nf; ++n) a[n - 1](i, j) = start(i, j, n);
  });
}

} // namespace cm1k
