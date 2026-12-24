#ifndef CM1K_LIBM_HPP
#define CM1K_LIBM_HPP

#include "cm1k_types.hpp"

#include <cstdint>
#include <cmath>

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
// Double precision: the same for glibc's exp, log and pow, in the variant that
// glibc picks on a CPU with fused multiply-add (any since 2013). The fma calls
// stand where its compiler put them. On the host the C library itself is
// called, so a CPU without fma differs from the GPU in the last bit.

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

// atan as in fdlibm (s_atanf.c), which glibc has up to 2.40. Newer versions round correctly and differ in the last bit now and then.
KOKKOS_INLINE_FUNCTION float atan(float x) {
  const float ax = Kokkos::fabs(x);
  if (!(ax < 0x1p25f)) return Kokkos::atan(x);
  if (ax < 0x1p-29f) return x;
  float hi = 0.0f, lo = 0.0f, r = x;
  const bool reduced = ax >= 0.4375f;
  if (reduced) {
    if (ax < 0.6875f) { hi = 4.6364760399e-01f; lo = 5.0121582440e-09f; r = (2.0f*ax-1.0f)/(2.0f+ax); }
    else if (ax < 1.1875f) { hi = 7.8539812565e-01f; lo = 3.7748947079e-08f; r = (ax-1.0f)/(ax+1.0f); }
    else if (ax < 2.4375f) { hi = 9.8279368877e-01f; lo = 3.4473217170e-08f; r = (ax-1.5f)/(1.0f+1.5f*ax); }
    else { hi = 1.5707962513e+00f; lo = 7.5497894159e-08f; r = -1.0f/ax; }
  }
  const float z = r*r, w = z*z;
  const float s1 = z*(3.3333334327e-01f+w*(1.4285714924e-01f+w*(9.0908870101e-02f+w*(6.6610731184e-02f+w*(4.9768779427e-02f+w*1.6285819933e-02f)))));
  const float s2 = w*(-2.0000000298e-01f+w*(-1.1111110449e-01f+w*(-7.6918758452e-02f+w*(-5.8335702866e-02f+w*-3.6531571299e-02f))));
  if (!reduced) return r-r*(s1+s2);
  const float y = hi-((r*(s1+s2)-lo)-r);
  return x < 0.0f ? -y : y;
}
KOKKOS_INLINE_FUNCTION double atan(double x) { return Kokkos::atan(x); }   // the bits of the device's library

namespace impl {
#include "cm1k_libm_dp.inc"

KOKKOS_INLINE_FUNCTION std::uint64_t bits(double x) { return Kokkos::bit_cast<std::uint64_t>(x); }
KOKKOS_INLINE_FUNCTION double from_bits(std::uint64_t i) { return Kokkos::bit_cast<double>(i); }
KOKKOS_INLINE_FUNCTION bool positive_normal(double x) { return x >= 2.2250738585072014e-308 && x <= 1.7976931348623157e308; }

// exp(x + tail) for 2**-54 <= |x| < 708: the result is a normal number.
KOKKOS_INLINE_FUNCTION double exp_main(double x, double xtail) {
  using Kokkos::fma;
  const double shift = 0x1.8p52;
  double kd = fma(0x1.71547652b82fep0 * 128, x, shift);
  const std::uint64_t ki = bits(kd);
  kd -= shift;
  double r = fma(kd, -0x1.62e42fefa0000p-8, x);
  r = fma(kd, -0x1.cf79abc9e3b3ap-47, r);
  r += xtail;
  const std::uint64_t* t = exp_table(int(ki % 128));
  const double scale = from_bits(t[1] + (ki << 45));
  const double r2 = r * r;
  const double a = fma(0x1.555555555543cp-3, r, 0x1.ffffffffffdbdp-2), b = fma(r, 0x1.1111167a4d017p-7, 0x1.55555cf172b91p-5);
  const double tmp = fma(r2 * r2, b, fma(a, r2, r + from_bits(t[0])));
  // Below -512 glibc takes a separate path: scaled by 2**1022, and the compiled code does not fuse the multiplication and addition.
  if (x <= -512.0) {
    const double big = from_bits(bits(scale) + (std::uint64_t(1022) << 52));
    return 0x1p-1022 * (big + big * tmp);
  }
  return fma(scale, tmp, scale);
}
KOKKOS_INLINE_FUNCTION bool exp_in_range(double x) { const double a = Kokkos::fabs(x); return a >= 0x1p-54 && a < 708.0; }

// The algorithms; what is outside their main path goes to the library.
KOKKOS_INLINE_FUNCTION double exp_fma(double x) { return exp_in_range(x) ? exp_main(x, 0.0) : Kokkos::exp(x); }

KOKKOS_INLINE_FUNCTION double log_fma(double x) {
  using Kokkos::fma;
  if (!positive_normal(x)) return Kokkos::log(x);
  if (x == 1.0) return 0.0;
  if (x >= 1.0 - 0x1p-4 && x < 1.0 + 0x1.09p-4) {
    const double r = x - 1.0, r2 = r * r, r3 = r * r2;
    const double a = fma(0x1.999999995dd0cp-3, r2, fma(-0x1.ffffffffffdcbp-3, r, 0x1.5555555555577p-2));
    const double b = fma(-0x1.fffffa4423d65p-4, r2, fma(0x1.24924a344de3p-3, r, -0x1.55555556745a7p-3));
    const double c = fma(-0x1.5521375d145cdp-4, r3, fma(r2, 0x1.78182f7afd085p-4, fma(-0x1.999eb43b068ffp-4, r, 0x1.c7184282ad6cap-4)));
    const double p = fma(fma(c, r3, b), r3, a);
    const double rhi = fma(-0x1p27, r, fma(r, 0x1p27, r)), rlo = r - rhi, sq = rhi * rhi;
    const double hi = fma(sq, -0.5, r);
    const double lo = fma(-0.5 * rlo, r + rhi, fma(sq, -0.5, r - hi));
    return hi + fma(p, r3, lo);
  }
  const std::uint64_t ix = bits(x), tmp = ix - 0x3fe6000000000000u;
  const auto c = log_table(int((tmp >> 45) % 128));
  const double kd = double(std::int32_t(std::int64_t(tmp) >> 52));
  const double z = from_bits(ix - (tmp & 0xfff0000000000000u));
  const double r = fma(z, c.invc, -1.0);
  const double w = fma(0x1.62e42fefa3800p-1, kd, c.logc), hi = r + w;
  const double lo = fma(kd, 0x1.ef35793c76730p-45, (w - hi) + r);
  const double r2 = r * r;
  const double a = fma(-0x1.fffffffeb459p-3, r, 0x1.555555551305bp-2), b = fma(r, -0x1.55575e506c89fp-3, 0x1.999b324f10111p-3);
  return fma(r * r2, fma(b, r2, a), fma(r2, -0x1.0000000000001p-1, lo)) + hi;
}

KOKKOS_INLINE_FUNCTION double pow_fma(double x, double y) {
  using Kokkos::fma;
  const double ay = Kokkos::fabs(y);
  if (!positive_normal(x) || !(ay >= 0x1p-65 && ay < 0x1p63)) return Kokkos::pow(x, y);
  // log(x) = hi + lo
  const std::uint64_t ix = bits(x), tmp = ix - 0x3fe6955500000000u;
  const auto c = pow_log_table(int((tmp >> 45) % 128));
  const double kd = double(std::int32_t(std::int64_t(tmp) >> 52));
  const double z = from_bits(ix - (tmp & 0xfff0000000000000u));
  const double r = fma(z, c.invc, -1.0);
  const double t1 = fma(0x1.62e42fefa3800p-1, kd, c.logc), t2 = t1 + r;
  const double lo1 = fma(0x1.ef35793c76730p-45, kd, c.logctail), lo2 = (t1 - t2) + r;
  const double ar = -0.5 * r, ar2 = r * ar, ar3 = r * ar2;
  const double h = t2 + ar2, lo3 = fma(ar, r, -ar2), lo4 = (t2 - h) + ar2;
  const double p3 = fma(r, -0x1.0002b8b263fc3p-3 * -8, 0x1.2495b9b4845e9p-3 * -8);
  const double p2 = fma(p3, ar2, fma(-0x1.555555529a47ap-3 * 4, r, 0x1.999999959554ep-3 * 4));
  const double p1 = fma(ar2, p2, fma(-0x1.0000000000006p-2 * -2, r, 0x1.555555555556p-2 * -2));
  const double l = fma(ar3, p1, lo1 + lo2 + lo3 + lo4);
  const double hi = h + l, lo = (h - hi) + l;
  // y * log(x) = ehi + elo
  const double ehi = y * hi, elo = fma(y, lo, fma(hi, y, -ehi));
  if (!exp_in_range(ehi)) return Kokkos::pow(x, y);
  return exp_main(ehi, elo);
}
} // namespace impl

KOKKOS_INLINE_FUNCTION double exp(double x) {
  KOKKOS_IF_ON_HOST((return std::exp(x);))
  KOKKOS_IF_ON_DEVICE((return impl::exp_fma(x);))
}
KOKKOS_INLINE_FUNCTION double log(double x) {
  KOKKOS_IF_ON_HOST((return std::log(x);))
  KOKKOS_IF_ON_DEVICE((return impl::log_fma(x);))
}
KOKKOS_INLINE_FUNCTION double pow(double x, double y) {
  KOKKOS_IF_ON_HOST((return std::pow(x, y);))
  KOKKOS_IF_ON_DEVICE((return impl::pow_fma(x, y);))
}

} // namespace cm1k::libm

#endif
