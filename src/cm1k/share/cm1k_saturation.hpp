#ifndef CM1K_SATURATION_HPP
#define CM1K_SATURATION_HPP

#include "cm1k_math.hpp"

namespace cm1k {

// Saturation mixing ratio over liquid (Bolton 1980) and over ice (Tao et al.
// 1989): rslf and rsif of cm1libs.F for every ptype except 4.
// p in Pa, t in K, eps = Rd/Rv.
KOKKOS_INLINE_FUNCTION Real rslf(Real p, Real t, Real eps) {
  Real es = 611.2_r*libm::exp( 17.67_r*( t-273.15_r )/( t-29.65_r ) );
  es = Kokkos::fmin(es, p*0.5_r);
  return eps*es/(p-es);
}
KOKKOS_INLINE_FUNCTION Real rsif(Real p, Real t, Real eps) {
  Real es = 611.2_r*libm::exp( 21.8745584_r*( t-273.15_r )/( t-7.66_r ) );
  es = Kokkos::fmin(es, p*0.5_r);
  return eps*es/(p-es);
}

} // namespace cm1k

#endif
