#ifndef CM1K_SIMILARITY_HPP
#define CM1K_SIMILARITY_HPP

#include "share/cm1k_constants.hpp"
#include "share/cm1k_libm.hpp"

namespace cm1k {

// stabil_funcs (sfcphys.F), Hogstrom (1988): integrated stability functions of momentum and heat at zeta = z/L
struct Psi { Real m, h; };
KOKKOS_INLINE_FUNCTION Psi stability(Real zeta) {
  if (zeta < -1.0e-6_r) {
    const Real x = Kokkos::sqrt(Kokkos::sqrt(1.0_r-19.3_r*zeta)), y = Kokkos::sqrt(1.0_r-12.0_r*zeta);
    return {2.0_r*libm::log(0.5_r*(1.0_r+x)) + libm::log(0.5_r*(1.0_r+x*x)) - 2.0_r*libm::atan(x) + 1.570796327_r, 2.0_r*libm::log(0.5_r*(1.0_r+y))};
  }
  if (zeta > 1.0e-6_r) return {-4.8_r*zeta, -7.8_r*zeta};
  return {0.0_r, 0.0_r};
}

// The friction velocity that satisfies u = k wspd/(lnz-psi_m(z/L)) for a given buoyancy flux, by bisection; flux: k g/thv0 times
// that flux, za: height of the wind, lnz = ln(za/z0). In stable air the larger of two solutions; if there is none, the smallest u
// for which the profile exists with any wind.
KOKKOS_INLINE_FUNCTION Real friction_velocity(Real wspd, Real lnz, Real za, Real flux) {
  constexpr Real ustmin = 1.0e-6_r;
  const Real neutral = wspd*phys::karman/lnz;
  Real lo = ustmin, hi = 100.0_r*neutral;                  // from the limit on psi_m, 0.99 lnz
  if (flux < 0.0_r) {
    lo = libm::pow(-9.6_r*za*flux/lnz, 0.33333333_r);      // the minimum of u (lnz + a/u3), at (2 a/lnz)^(1/3)
    hi = Kokkos::fmax( neutral, lo );
  }
  for (int n = 0; n < 40; ++n) {
    const Real mid = 0.5_r*(lo+hi), psim = stability(-za*flux/(mid*mid*mid)).m;
    if (wspd*phys::karman/(lnz-Kokkos::fmin( psim, 0.99_r*lnz )) >= mid) lo = mid; else hi = mid;
  }
  return Kokkos::fmax( 0.5_r*(lo+hi), ustmin );
}

} // namespace cm1k

#endif
