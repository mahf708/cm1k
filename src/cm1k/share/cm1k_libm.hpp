#ifndef CM1K_LIBM_HPP
#define CM1K_LIBM_HPP

#include "cm1k_types.hpp"

#include <cstdint>

namespace cm1k::libm {

// exp, log and pow that return the same bits on the CPU, on the GPU and in the
// Fortran.
//
// Single precision: the algorithms and tables of glibc's expf, logf and powf
// (from Arm Optimized Routines, pl/math; Copyright (c) 2017-2018 Arm Limited,
// MIT licence). They work in double inside, so a GPU without a special
// rounding mode reproduces the CPU result. Arguments outside the main path
// (x <= 0, subnormal, inf, nan, overflow) go to the library. Compared with
// glibc 2.38 on an AMD Milan: exp differs for 2 of all 2^32 floats, log for
// none, pow for 5 of 4.9e9 pairs (16 exponents), each in the last bit.
// Double precision: the math library of the execution space. A GPU then
// differs from the CPU in the last bit.

namespace impl {
struct InvLog { double invc, log2c, lnc; };
// The tables are local to functions because device code cannot read a constexpr array of namespace scope.
// c near the centre of 16 intervals of [0.7, 1.4): 1/c, log2(c), ln(c)
KOKKOS_INLINE_FUNCTION InvLog inv_log(int i) {
  static constexpr InvLog t[16] = {
    {0x1.661ec79f8f3bep+0, -0x1.efec65b963019p-2, -0x1.57bf7808caadep-2},
    {0x1.571ed4aaf883dp+0, -0x1.b0b6832d4fca4p-2, -0x1.2bef0a7c06ddbp-2},
    {0x1.49539f0f010bp+0,  -0x1.7418b0a1fb77bp-2, -0x1.01eae7f513a67p-2},
    {0x1.3c995b0b80385p+0, -0x1.39de91a6dcf7bp-2, -0x1.b31d8a68224e9p-3},
    {0x1.30d190c8864a5p+0, -0x1.01d9bf3f2b631p-2, -0x1.6574f0ac07758p-3},
    {0x1.25e227b0b8eap+0,  -0x1.97c1d1b3b7afp-3,  -0x1.1aa2bc79c81p-3},
    {0x1.1bb4a4a1a343fp+0, -0x1.2f9e393af3c9fp-3, -0x1.a4e76ce8c0e5ep-4},
    {0x1.12358f08ae5bap+0, -0x1.960cbbf788d5cp-4, -0x1.1973c5a611cccp-4},
    {0x1.0953f419900a7p+0, -0x1.a6f9db6475fcep-5, -0x1.252f438e10c1ep-5},
    {0x1p+0, 0x0p+0, 0x0p+0},
    {0x1.e608cfd9a47acp-1, 0x1.338ca9f24f53dp-4,  0x1.aa5aa5df25984p-5},
    {0x1.ca4b31f026aap-1,  0x1.476a9543891bap-3,  0x1.c5e53aa362eb4p-4},
    {0x1.b2036576afce6p-1, 0x1.e840b4ac4e4d2p-3,  0x1.526e57720db08p-3},
    {0x1.9c2d163a1aa2dp-1, 0x1.40645f0c6651cp-2,  0x1.bc2860d22477p-3},
    {0x1.886e6037841edp-1, 0x1.88e9c2c1b9ff8p-2,  0x1.1058bc8a07ee1p-2},
    {0x1.767dcf5534862p-1, 0x1.ce0a44eb17bccp-2,  0x1.4043057b6ee09p-2}};
  return t[i];
}
// bits of 2**(i/32) minus i << 47
KOKKOS_INLINE_FUNCTION std::uint64_t exp2_bits(std::uint64_t i) {
  static constexpr std::uint64_t t[32] = {
    0x3ff0000000000000, 0x3fefd9b0d3158574, 0x3fefb5586cf9890f, 0x3fef9301d0125b51,
    0x3fef72b83c7d517b, 0x3fef54873168b9aa, 0x3fef387a6e756238, 0x3fef1e9df51fdee1,
    0x3fef06fe0a31b715, 0x3feef1a7373aa9cb, 0x3feedea64c123422, 0x3feece086061892d,
    0x3feebfdad5362a27, 0x3feeb42b569d4f82, 0x3feeab07dd485429, 0x3feea47eb03a5585,
    0x3feea09e667f3bcd, 0x3fee9f75e8ec5f74, 0x3feea11473eb0187, 0x3feea589994cce13,
    0x3feeace5422aa0db, 0x3feeb737b0cdc5e5, 0x3feec49182a3f090, 0x3feed503b23e255d,
    0x3feee89f995ad3ad, 0x3feeff76f2fb5e47, 0x3fef199bdd85529c, 0x3fef3720dcef9069,
    0x3fef5818dcfba487, 0x3fef7c97337b9b5f, 0x3fefa4afa2a490da, 0x3fefd0765b6e4540};
  return t[i];
}

KOKKOS_INLINE_FUNCTION bool positive_normal(float x) { return x >= 1.17549435e-38f && x <= 3.40282347e38f; }

// x = 2**k * z, z in [0.7, 1.4); returns k, z and the table interval
struct Reduced { int i, k; double z; };
KOKKOS_INLINE_FUNCTION Reduced reduce(float x) {
  const std::uint32_t ix = Kokkos::bit_cast<std::uint32_t>(x);
  const std::uint32_t tmp = ix - 0x3f330000u, top = tmp & 0xff800000u;
  return {int((tmp >> 19) % 16u), std::int32_t(top) >> 23, double(Kokkos::bit_cast<float>(ix - top))};
}
} // namespace impl

KOKKOS_INLINE_FUNCTION float exp(float x) {
  if (!(x > -0x1.9fe368p6f && x < 0x1.62e42ep6f)) return Kokkos::exp(x);
  const double z = (0x1.71547652b82fep+0 * 32) * double(x);
  double kd = z + 0x1.8p+52;
  const std::uint64_t ki = Kokkos::bit_cast<std::uint64_t>(kd);
  kd -= 0x1.8p+52;
  const double r = z - kd;
  const double s = Kokkos::bit_cast<double>(impl::exp2_bits(ki % 32) + (ki << 47));
  const double a = (0x1.c6af84b912394p-5 / 32 / 32 / 32) * r + 0x1.ebfce50fac4f3p-3 / 32 / 32;
  double y = (0x1.62e42ff0c52d6p-1 / 32) * r + 1.0;
  y = a * (r * r) + y;
  return float(y * s);
}

KOKKOS_INLINE_FUNCTION float log(float x) {
  if (!impl::positive_normal(x)) return Kokkos::log(x);
  const auto m = impl::reduce(x);
  const auto c = impl::inv_log(m.i);
  const double r = m.z * c.invc - 1.0;
  const double y0 = c.lnc + double(m.k) * 0x1.62e42fefa39efp-1;
  const double r2 = r * r;
  double y = 0x1.5575b0be00b6ap-2 * r + -0x1.ffffef20a4123p-2;
  y = -0x1.00ea348b88334p-2 * r2 + y;
  return float(y * r2 + (y0 + r));
}

KOKKOS_INLINE_FUNCTION float pow(float x, float y) {
  if (!impl::positive_normal(x)) return Kokkos::pow(x, y);
  const auto m = impl::reduce(x);
  const auto c = impl::inv_log(m.i);
  const double r = m.z * c.invc - 1.0;
  const double y0 = c.log2c + double(m.k);
  const double r2 = r * r, r4 = r2 * r2;
  double yy = 0x1.27616c9496e0bp-2 * r + -0x1.71969a075c67ap-2;
  const double p = 0x1.ec70a6ca7baddp-2 * r + -0x1.7154748bef6c8p-1;
  double q = 0x1.71547652ab82bp0 * r + y0;
  q = p * r2 + q;
  yy = yy * r4 + q;
  const double xd = double(y) * yy;           // y*log2(x)
  if (!(xd > -126.0 && xd < 126.0)) return Kokkos::pow(x, y);
  double kd = xd + 0x1.8p+52 / 32;            // rounds to a multiple of 1/32
  const std::uint64_t ki = Kokkos::bit_cast<std::uint64_t>(kd);
  kd -= 0x1.8p+52 / 32;
  const double s = xd - kd;
  const double scale = Kokkos::bit_cast<double>(impl::exp2_bits(ki % 32) + (ki << 47));
  const double a = 0x1.c6af84b912394p-5 * s + 0x1.ebfce50fac4f3p-3;
  double e = 0x1.62e42ff0c52d6p-1 * s + 1.0;
  e = a * (s * s) + e;
  return float(e * scale);
}

KOKKOS_INLINE_FUNCTION double exp(double x) { return Kokkos::exp(x); }
KOKKOS_INLINE_FUNCTION double log(double x) { return Kokkos::log(x); }
KOKKOS_INLINE_FUNCTION double pow(double x, double y) { return Kokkos::pow(x, y); }

} // namespace cm1k::libm

#endif
