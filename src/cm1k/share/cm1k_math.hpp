#ifndef CM1K_MATH_HPP
#define CM1K_MATH_HPP

#include "cm1k_types.hpp"

#include <cstdint>

namespace cm1k {

// x**y where x is expected to be positive and normal and the result within the
// normal range (pressure and Exner function). Other x go to the library.
//
// Single precision: the algorithm and tables of glibc's powf (from Arm
// Optimized Routines, pl/math powf.c, powf_log2_data.c and exp2f_data.c;
// Copyright (c) 2017-2018 Arm Limited, MIT licence), so that a GPU, whose own
// pow rounds differently in the last bit, gives the same bits as the CPU and
// as the Fortran. log2(x) and 2**z are evaluated in double, without
// the special cases. Checked against glibc 2.38 for every float x in
// [4.9e-4, 2048): no difference for the exponents CM1 uses (rd/cv, cp/rd).
// Double precision: the math library of the execution space.
KOKKOS_INLINE_FUNCTION float pow_pos(float x, float y) {
  if (!(x >= 1.17549435e-38f && x < 3.4e38f)) return Kokkos::pow(x, y);
  struct LogC { double invc, logc; };
  static constexpr LogC kLog[16] = {
    {0x1.661ec79f8f3bep+0, -0x1.efec65b963019p-2}, {0x1.571ed4aaf883dp+0, -0x1.b0b6832d4fca4p-2},
    {0x1.49539f0f010bp+0,  -0x1.7418b0a1fb77bp-2}, {0x1.3c995b0b80385p+0, -0x1.39de91a6dcf7bp-2},
    {0x1.30d190c8864a5p+0, -0x1.01d9bf3f2b631p-2}, {0x1.25e227b0b8eap+0,  -0x1.97c1d1b3b7afp-3},
    {0x1.1bb4a4a1a343fp+0, -0x1.2f9e393af3c9fp-3}, {0x1.12358f08ae5bap+0, -0x1.960cbbf788d5cp-4},
    {0x1.0953f419900a7p+0, -0x1.a6f9db6475fcep-5}, {0x1p+0, 0x0p+0},
    {0x1.e608cfd9a47acp-1, 0x1.338ca9f24f53dp-4},  {0x1.ca4b31f026aap-1, 0x1.476a9543891bap-3},
    {0x1.b2036576afce6p-1, 0x1.e840b4ac4e4d2p-3},  {0x1.9c2d163a1aa2dp-1, 0x1.40645f0c6651cp-2},
    {0x1.886e6037841edp-1, 0x1.88e9c2c1b9ff8p-2},  {0x1.767dcf5534862p-1, 0x1.ce0a44eb17bccp-2}};
  // bits of 2**(i/32) minus i << 47
  static constexpr std::uint64_t kExp[32] = {
    0x3ff0000000000000, 0x3fefd9b0d3158574, 0x3fefb5586cf9890f, 0x3fef9301d0125b51,
    0x3fef72b83c7d517b, 0x3fef54873168b9aa, 0x3fef387a6e756238, 0x3fef1e9df51fdee1,
    0x3fef06fe0a31b715, 0x3feef1a7373aa9cb, 0x3feedea64c123422, 0x3feece086061892d,
    0x3feebfdad5362a27, 0x3feeb42b569d4f82, 0x3feeab07dd485429, 0x3feea47eb03a5585,
    0x3feea09e667f3bcd, 0x3fee9f75e8ec5f74, 0x3feea11473eb0187, 0x3feea589994cce13,
    0x3feeace5422aa0db, 0x3feeb737b0cdc5e5, 0x3feec49182a3f090, 0x3feed503b23e255d,
    0x3feee89f995ad3ad, 0x3feeff76f2fb5e47, 0x3fef199bdd85529c, 0x3fef3720dcef9069,
    0x3fef5818dcfba487, 0x3fef7c97337b9b5f, 0x3fefa4afa2a490da, 0x3fefd0765b6e4540};

  // log2(x), relative error about 2**-26.6
  const std::uint32_t ix = Kokkos::bit_cast<std::uint32_t>(x);
  const std::uint32_t tmp = ix - 0x3f330000u;
  const int i = int((tmp >> 19) % 16u);
  const std::uint32_t top = tmp & 0xff800000u;
  const double z = double(Kokkos::bit_cast<float>(ix - top));
  const int k = std::int32_t(top) >> 23;
  const double r = z * kLog[i].invc - 1.0;
  const double y0 = kLog[i].logc + double(k);
  const double r2 = r * r;
  double yy = 0x1.27616c9496e0bp-2 * r + -0x1.71969a075c67ap-2;
  const double p = 0x1.ec70a6ca7baddp-2 * r + -0x1.7154748bef6c8p-1;
  const double r4 = r2 * r2;
  double q = 0x1.71547652ab82bp0 * r + y0;
  q = p * r2 + q;
  yy = yy * r4 + q;

  // 2**(y*log2(x))
  const double xd = double(y) * yy;
  constexpr double shift = 0x1.8p+52 / 32;
  double kd = xd + shift;                   // rounds to a multiple of 1/32
  const std::uint64_t ki = Kokkos::bit_cast<std::uint64_t>(kd);
  kd -= shift;
  const double s = xd - kd;
  const double scale = Kokkos::bit_cast<double>(kExp[ki % 32] + (ki << 47));
  const double a = 0x1.c6af84b912394p-5 * s + 0x1.ebfce50fac4f3p-3;
  const double s2 = s * s;
  double e = 0x1.62e42ff0c52d6p-1 * s + 1.0;
  e = a * s2 + e;
  return float(e * scale);
}

KOKKOS_INLINE_FUNCTION double pow_pos(double x, double y) { return Kokkos::pow(x, y); }

} // namespace cm1k

#endif
