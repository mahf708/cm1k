#ifndef CM1K_CONSTANTS_HPP
#define CM1K_CONSTANTS_HPP

#include "cm1k_types.hpp"

#include <algorithm>
#include <cmath>

namespace cm1k {

// Port of constants.F. Parameters are compile-time; the rest depend on
// `testcase` (set_constants) and live in a small trivially-copyable struct
// that kernels capture by value.
namespace phys {
constexpr Real pi      = Real(3.1415926535897932384626433);
constexpr Real th0r    = 300.0_r;
constexpr Real to      = 273.15_r;
constexpr Real p00     = 1.0e5_r;
constexpr Real rp00    = 1.0_r / p00;
constexpr Real c_m     = 0.10_r;
constexpr Real c_l     = 0.8165_r;
constexpr Real ri_c    = 0.25_r;
constexpr Real epsilon = 1.0e-18_r;
constexpr Real karman  = 0.40_r;
constexpr int  nrkmax  = 3;
} // namespace phys

// Round-off thresholds set in cm1.F; they depend on the precision.
#ifdef CM1K_DOUBLE_PRECISION
constexpr Real smeps = 1.0e-60_r, tsmall = 0.000000000001_r, qsmall = 1.0e-24_r;
#else
constexpr Real smeps = 1.0e-30_r, tsmall = 0.0001_r, qsmall = 1.0e-14_r;
#endif

struct Constants {
  Real g, rd, rv, cp, cpinv, cv, cpv, cvv, rcp,
       cpdcv, rovcp, rddcp, rddcv, rddrv, cvdrd, cpdrd, eps, reps, repsm1,
       cpt, cvt, pnum, xlv, lathv, xls, lvdcp, condc, cpl, cpi, lv1, lv2, ls1, ls2,
       rhow, c_e1, c_e2, c_s, rcs, earth_radius, govtwo;

  // Same operation order as set_constants in constants.F.
  static Constants make(int testcase) {
    using namespace phys;
    Constants c{};
    c.g = 9.81_r; c.cpv = 1870.0_r; c.xls = 2834000.0_r; c.earth_radius = 6370000.0_r;
    if (testcase == 4) {
      c.rd = 287.0_r; c.cp = 1015.0_r; c.xlv = 2.47e6_r;
    } else if (testcase == 5) {
      c.rd = 287.0_r; c.cp = 1004.0_r; c.xlv = 2.50e6_r;
    } else {
      c.rd = 287.04_r; c.cp = 1005.7_r; c.xlv = 2501000.0_r;
    }
    c.govtwo = 0.5_r * c.g;
    c.rv     = 461.5_r;
    c.cpinv  = 1.0_r / c.cp;
    c.cv     = c.cp - c.rd;
    c.cvv    = c.cpv - c.rv;
    c.rcp    = 1.0_r / c.cp;
    c.cpdcv  = c.cp / c.cv;
    c.rovcp  = c.rd / c.cp;
    c.rddcp  = c.rd / c.cp;
    c.rddcv  = c.rd / c.cv;
    c.rddrv  = c.rd / c.rv;
    c.cvdrd  = c.cv / c.rd;
    c.cpdrd  = c.cp / c.rd;
    c.eps    = c.rd / c.rv;
    c.reps   = c.rv / c.rd;
    c.repsm1 = c.rv / c.rd - 1.0_r;
    c.cpt    = (c.cpv / c.cp) - 1.0_r;
    c.cvt    = (c.cvv / c.cv) - 1.0_r;
    c.pnum   = (c.cp * c.rv) - (c.cpv * c.rd);
    c.lathv  = c.xlv;
    c.lvdcp  = c.xlv / c.cp;
    c.condc  = c.xlv * c.xlv / (c.rv * c.cp);
    c.cpl    = 4190.0_r;
    c.cpi    = 2106.0_r;
    c.lv1    = c.xlv + (c.cpl - c.cpv) * to;
    c.lv2    = c.cpl - c.cpv;
    c.ls1    = c.xls + (c.cpi - c.cpv) * to;
    c.ls2    = c.cpi - c.cpv;
    c.rhow   = 1.0e3_r;
    if (testcase == 4 || testcase == 5) { c.lv1 = c.xlv; c.lv2 = 0.0_r; }
    c.c_e1 = c_m * c_l * c_l * (1.0_r / ri_c - 1.0_r);
    c.c_e2 = std::max(0.0_r, c_m * pi * pi - c.c_e1);
    c.c_s  = std::pow(c_m * c_m * c_m / (c.c_e1 + c.c_e2), 0.25_r);
    c.rcs  = 1.0_r / c.c_s;
    return c;
  }
};

} // namespace cm1k

#endif
