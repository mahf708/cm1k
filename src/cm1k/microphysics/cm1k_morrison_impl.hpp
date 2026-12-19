#ifndef CM1K_MORRISON_IMPL_HPP
#define CM1K_MORRISON_IMPL_HPP

// Device-callable pieces: morrison.F's GAMMA and satadj2. Internal to
// microphysics and its tests.
#include "microphysics/cm1k_morrison.hpp"
#include "share/cm1k_libm.hpp"

namespace cm1k::morrison::impl {

constexpr Real PI = 3.1415926535897932384626434_r;
constexpr Real XXX = 0.9189385332046727417803297_r;

KOKKOS_INLINE_FUNCTION Real fmax2(Real a, Real b) { return a > b ? a : b; }
KOKKOS_INLINE_FUNCTION Real fmin2(Real a, Real b) { return a < b ? a : b; }

// morrison.F GAMMA: W. J. Cody and L. Stoltz's rational approximations.
KOKKOS_INLINE_FUNCTION Real gamma(Real x) {
  constexpr Real ONE = 1.0_r, HALF = 0.5_r, TWELVE = 12.0_r, TWO = 2.0_r, ZERO = 0.0_r;
  constexpr Real XBIG = 35.040_r, XMININ = 1.18e-38_r, EPS = 1.19e-7_r, XINF = 3.4e38_r;
  const Real P[8] = {-1.71618513886549492533811e+0_r, 2.47656508055759199108314e+1_r,
                     -3.79804256470945635097577e+2_r, 6.29331155312818442661052e+2_r,
                     8.66966202790413211295064e+2_r, -3.14512729688483675254357e+4_r,
                     -3.61444134186911729807069e+4_r, 6.64561438202405440627855e+4_r};
  const Real Q[8] = {-3.08402300119738975254353e+1_r, 3.15350626979604161529144e+2_r,
                     -1.01515636749021914166146e+3_r, -3.10777167157231109440444e+3_r,
                     2.25381184209801510330112e+4_r, 4.75584627752788110767815e+3_r,
                     -1.34659959864969306392456e+5_r, -1.15132259675553483497211e+5_r};
  const Real C[7] = {-1.910444077728e-03_r, 8.4171387781295e-04_r, -5.952379913043012e-04_r,
                     7.93650793500350248e-04_r, -2.777777777777681622553e-03_r,
                     8.333333333333333331554247e-02_r, 5.7083835261e-03_r};
  bool parity = false;
  Real fact = ONE;
  int n = 0;
  Real y = x, y1, res, z;
  if (y <= ZERO) {
    // argument is negative
    y = -x;
    y1 = Kokkos::trunc(y);
    res = y - y1;
    if (res != ZERO) {
      if (y1 != Kokkos::trunc(y1 * HALF) * TWO) parity = true;
      fact = -PI / Kokkos::sin(PI * res);
      y = y + ONE;
    } else {
      return XINF;
    }
  }
  // argument is positive
  if (y < EPS) {
    if (y >= XMININ) {
      res = ONE / y;
    } else {
      return XINF;
    }
  } else if (y < TWELVE) {
    y1 = y;
    if (y < ONE) {
      z = y;
      y = y + ONE;
    } else {
      n = int(y) - 1;
      y = y - Real(n);
      z = y - ONE;
    }
    Real xnum = ZERO, xden = ONE;
    for (int i = 0; i < 8; ++i) {
      xnum = (xnum + P[i]) * z;
      xden = xden * z + Q[i];
    }
    res = xnum / xden + ONE;
    if (y1 < y) {
      res = res / y1;
    } else if (y1 > y) {
      for (int i = 1; i <= n; ++i) {
        res = res * y;
        y = y + ONE;
      }
    }
  } else {
    if (y <= XBIG) {
      const Real ysq = y * y;
      Real sum = C[6];
      for (int i = 0; i < 6; ++i) sum = sum / ysq + C[i];
      sum = sum / y - y + XXX;
      sum = sum + (y - HALF) * libm::log(y);
      res = libm::exp(sum);
    } else {
      return XINF;
    }
  }
  if (parity) res = -res;
  if (fact != ONE) res = fact / res;
  return res;
}

// es over liquid (Bolton-type formula used throughout morrison.F), capped at prs/2
KOKKOS_INLINE_FUNCTION Real esl_fn(Real prs, Real t) {
  return fmin2(prs * 0.5_r, 611.2_r * libm::exp(17.67_r * (t - 273.15_r) / (t - 29.65_r)));
}

// morrison.F satadj2; returns iflag (1: no convergence in 100 iterations,
// where the Fortran calls stopcm1). Uses the module's constants and QSMALL.
KOKKOS_INLINE_FUNCTION int satadj2(const Params& p, Real& tnew, Real& prs, Real& qvnew, Real& qcnew,
                                   Real qrnew, Real qinew, Real qsnew, Real qgnew, Real rho, int eqtset,
                                   Real tsmall) {
  int iflag = 0;
  if (eqtset == 2) {
    const Real converge = 2.0_r * tsmall;
    Real esl = esl_fn(prs, tnew);
    Real qvs = p.ep_2 * esl / (prs - esl);
    if (qcnew > p.qsmall || qvnew > qvs) {
      const Real ql = fmax2(0.0_r, qcnew + qrnew);
      const Real qi = fmax2(0.0_r, qinew + qsnew + qgnew);
      const Real cvml = p.cv + p.cvv * qvnew + p.cpl * ql + p.cpi * qi;
      const Real lhv = p.lv1 - p.lv2 * tnew;
      const Real t1 = (lhv - p.rv * tnew) / cvml;
      const Real d1 = t1 * 17.67_r * 243.5_r;
      int n = 0;
      Real tlast = tnew;
      bool doit = true;
      while (doit) {
        n = n + 1;
        const Real tm = tnew - 29.65_r;
        Real dqv = (qvs - qvnew) / (1.0_r + d1 * qvs / (tm * tm));
        dqv = fmin2(dqv, qcnew);
        if ((qvnew + dqv) < 1.0e-20_r) dqv = 1.0e-20_r - qvnew;
        qvnew = qvnew + dqv;
        qcnew = qcnew - dqv;
        tnew = tnew - dqv * t1;
        prs = rho * (p.r + p.rv * qvnew) * tnew;
        doit = false;
        if (Kokkos::fabs(tnew - tlast) > converge) {
          tlast = tnew;
          esl = esl_fn(prs, tnew);
          qvs = p.ep_2 * esl / (prs - esl);
          doit = true;
        }
        if (n == 100) {
          iflag = 1;
          doit = false;
        }
      }
    }
  } else {
    const Real esl = esl_fn(prs, tnew);
    const Real qvs = p.ep_2 * esl / (prs - esl);
    const Real lhv = p.lv1 - p.lv2 * tnew;
    const Real tm = tnew - 29.65_r;
    Real dqv = (qvs - qvnew) / (1.0_r + lhv * qvs * 17.67_r * 243.5_r / (p.cp * (tm * tm)));
    if ((qvnew + dqv) < 1.0e-20_r) dqv = 1.0e-20_r - qvnew;
    dqv = fmin2(dqv, fmax2(0.0_r, qcnew));
    qvnew = qvnew + dqv;
    qcnew = qcnew - dqv;
    tnew = tnew - dqv * lhv / (p.cp * (1.0_r + 0.887_r * qvnew));
  }
  return iflag;
}

} // namespace cm1k::morrison::impl

#endif
