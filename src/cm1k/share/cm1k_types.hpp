#ifndef CM1K_TYPES_HPP
#define CM1K_TYPES_HPP

#include <ekat_kokkos_types.hpp>
#include <Kokkos_Core.hpp>

namespace cm1k {

// Working precision. The production Fortran (cm1-ucla) runs in single
// precision; double is used to validate against a double-precision oracle.
// Set with -DCM1K_DOUBLE_PRECISION=ON/OFF.
#ifdef CM1K_DOUBLE_PRECISION
using Real = double;
#else
using Real = float;
#endif

// Real literals at working precision, e.g. 0.6_r: Fortran's `0.6` is a
// default real, so a plain C++ double literal would promote a single-precision
// expression to double and change its round-off.
consteval Real operator""_r(long double v) { return Real(v); }

// Domain sums that CM1 does in double even in a single-precision build
// (e.g. the dry-mass correction, apmasscon = 1) use this type.
using SumReal = double;

using KT        = ekat::KokkosTypes<ekat::DefaultDevice>;
using ExeSpace  = KT::ExeSpace;
using MemSpace  = KT::MemSpace;
using Device    = KT::Device;
using HostSpace = Kokkos::HostSpace;

// Fortran-ordered (i fastest) device views: CM1 stores a(i,j,k) with i
// fastest, and LayoutLeft keeps that memory order, so Fortran dumps load
// without transposition.
template <typename DT>
using LView = Kokkos::View<DT, Kokkos::LayoutLeft, Device>;

// Loops over an inclusive Fortran index box, i fastest.
using Policy3 = Kokkos::MDRangePolicy<ExeSpace, Kokkos::Rank<3, Kokkos::Iterate::Left, Kokkos::Iterate::Left>, Kokkos::IndexType<int>>;
using Policy2 = Kokkos::MDRangePolicy<ExeSpace, Kokkos::Rank<2, Kokkos::Iterate::Left, Kokkos::Iterate::Left>, Kokkos::IndexType<int>>;

inline Policy3 box3(int i1, int i2, int j1, int j2, int k1, int k2) {
#ifdef KOKKOS_ENABLE_HIP
  // long in i: faster on an MI250X than Kokkos' own 32 x 2 x 4 (docs/reports/09_frontier.md)
  return Policy3({i1, j1, k1}, {i2 + 1, j2 + 1, k2 + 1}, {128, 2, 1});
#elif defined(KOKKOS_ENABLE_CUDA)
  return Policy3({i1, j1, k1}, {i2 + 1, j2 + 1, k2 + 1}, {64, 4, 1});   // A100; docs/reports/11_a100_speed.md
#else
  return Policy3({i1, j1, k1}, {i2 + 1, j2 + 1, k2 + 1});
#endif
}
// The same loop with Kokkos' own tiles, for boxes that are a few points wide, such as halos.
inline Policy3 slab3(int i1, int i2, int j1, int j2, int k1, int k2) {
  return Policy3({i1, j1, k1}, {i2 + 1, j2 + 1, k2 + 1});
}
inline Policy2 box2(int i1, int i2, int j1, int j2) {
#ifdef KOKKOS_ENABLE_HIP
  return Policy2({i1, j1}, {i2 + 1, j2 + 1}, {256, 1});   // as above; Kokkos: 64 x 4
#elif defined(KOKKOS_ENABLE_CUDA)
  return Policy2({i1, j1}, {i2 + 1, j2 + 1}, {64, 2});
#else
  return Policy2({i1, j1}, {i2 + 1, j2 + 1});
#endif
}

} // namespace cm1k

#endif
