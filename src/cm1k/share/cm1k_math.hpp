#ifndef CM1K_MATH_HPP
#define CM1K_MATH_HPP

#include "cm1k_libm.hpp"

namespace cm1k {

// x**y where x is expected to be positive and normal (pressure and Exner
// function); in single precision the same bits on every device, see libm.
KOKKOS_INLINE_FUNCTION float pow_pos(float x, float y) { return libm::pow(x, y); }
KOKKOS_INLINE_FUNCTION double pow_pos(double x, double y) { return libm::pow(x, y); }

} // namespace cm1k

#endif
