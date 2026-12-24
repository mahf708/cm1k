#ifndef CM1K_FLUX_HPP
#define CM1K_FLUX_HPP

// Face interpolation of adv_routines.F: the 5th-order upwind flux (flx5), its
// lower-order form near the bottom and top (flx3), WENO5, the positive-definite
// upstream scheme (upstrpd) and the centred fluxes (flx4, flx6). Operation order and the
// precision of every intermediate follow the Fortran.

#include "share/cm1k_farray.hpp"

namespace cm1k {
namespace flux {

// Upwind5: hadvordr = vadvordr = 5; Weno5: a stage with WENO; Centred4, Centred6: 4 and 6
enum class Scheme { Upwind5, Weno5, Centred4, Centred6 };

KOKKOS_FORCEINLINE_FUNCTION Real max2(Real a, Real b) { return (a > b) ? a : b; }
KOKKOS_FORCEINLINE_FUNCTION Real min2(Real a, Real b) { return (a < b) ? a : b; }

KOKKOS_FORCEINLINE_FUNCTION Real flx3(Real s1, Real s2, Real s3) {
  return ((-1.0_r/6.0_r)*s1
         +( 5.0_r/6.0_r)*s2
         +( 2.0_r/6.0_r)*s3);
}
KOKKOS_FORCEINLINE_FUNCTION Real flx5(Real s1, Real s2, Real s3, Real s4, Real s5) {
  return ((  2.0_r/60.0_r)*s1
         +(-13.0_r/60.0_r)*s2
         +( 47.0_r/60.0_r)*s3
         +( 27.0_r/60.0_r)*s4
         +( -3.0_r/60.0_r)*s5);
}
KOKKOS_FORCEINLINE_FUNCTION Real flx4(Real s1, Real s2, Real s3, Real s4) {
  return ((7.0_r/12.0_r)*(s3+s2)
         -(1.0_r/12.0_r)*(s4+s1));
}
KOKKOS_FORCEINLINE_FUNCTION Real flx6(Real s1, Real s2, Real s3, Real s4, Real s5, Real s6) {
  return ((37.0_r/60.0_r)*(s4+s3)
         +(-8.0_r/60.0_r)*(s5+s2)
         +( 1.0_r/60.0_r)*(s6+s1));
}

// 5th-order WENO (Jiang and Shu 1996) with the weights of Borges et al.
// (2008). In the Fortran the smoothness indicators are evaluated in the
// working precision and stored in double, and the weights are double.
KOKKOS_FORCEINLINE_FUNCTION Real weno5(Real s1, Real s2, Real s3, Real s4, Real s5, double weps) {
  const Real t1 = s1 -2.0_r*s2 +s3, u1 = s1 -4.0_r*s2 +3.0_r*s3;
  const Real t2 = s2 -2.0_r*s3 +s4, u2 = s2 -s4;
  const Real t3 = s3 -2.0_r*s4 +s5, u3 = 3.0_r*s3 -4.0_r*s4 +s5;
  const double b1 = (13.0_r/12.0_r)*(t1*t1) + 0.25_r*(u1*u1);
  const double b2 = (13.0_r/12.0_r)*(t2*t2) + 0.25_r*(u2*u2);
  const double b3 = (13.0_r/12.0_r)*(t3*t3) + 0.25_r*(u3*u3);
  const double d13 = Kokkos::fabs(b1-b3);
  const double r1 = d13/(b1+weps), r2 = d13/(b2+weps), r3 = d13/(b3+weps);
  const double q1 = r1 < 1.0e30 ? r1 : 1.0e30;
  const double q2 = r2 < 1.0e30 ? r2 : 1.0e30;
  const double q3 = r3 < 1.0e30 ? r3 : 1.0e30;
  const double w1 = double(0.1_r)*(1.0+q1*q1);
  const double w2 = double(0.6_r)*(1.0+q2*q2);
  const double w3 = double(0.3_r)*(1.0+q3*q3);
  const Real p1 = ( 2.0_r/6.0_r)*s1 + (-7.0_r/6.0_r)*s2 + (11.0_r/6.0_r)*s3;
  const Real p2 = (-1.0_r/6.0_r)*s2 + ( 5.0_r/6.0_r)*s3 + ( 2.0_r/6.0_r)*s4;
  const Real p3 = ( 2.0_r/6.0_r)*s3 + ( 5.0_r/6.0_r)*s4 + (-1.0_r/6.0_r)*s5;
  return Real(( w1*p1+w2*p2+w3*p3 )/( w1+w2+w3 ));
}

// Positive-definite upstream scheme (Beets and Koren 1996).
KOKKOS_FORCEINLINE_FUNCTION Real upstrpd(Real s1, Real s2, Real s3, Real weps) {
  const Real dd = s2-s1;
  const Real rr = (s3-s2)/(Kokkos::copysign(weps, dd)+dd);
  const Real phi = max2(0.0_r, min2(rr, min2((1.0_r/6.0_r)+(2.0_r/6.0_r)*rr, 1.0_r)));
  return s2 + phi*(s2-s1);
}

// The seven values of a field along a grid line around a point, read once for
// the fluxes through the two faces of its cell. Levels outside lo..hi (which no
// flux uses) repeat the last one inside.
struct Pencil {
  Real v[7];
  KOKKOS_FORCEINLINE_FUNCTION Pencil(const Real* p, int stride) {
    for (int n = 0; n < 7; ++n) v[n] = p[(n - 3)*stride];
  }
  KOKKOS_FORCEINLINE_FUNCTION Pencil(const Real* p, int stride, int lev, int lo, int hi) {
    for (int n = 0; n < 7; ++n) v[n] = p[(Kokkos::min(Kokkos::max(lev + n - 3, lo), hi) - lev)*stride];
  }
  KOKKOS_FORCEINLINE_FUNCTION Real operator[](int n) const { return v[n + 3]; }
};
// Values around a face: l(0) is the cell before the face (smaller index), l(1)
// the cell after it. Face 0 is the one after the pencil's point, -1 before it.
template <int Face>
struct Line {
  const Pencil& p;
  KOKKOS_FORCEINLINE_FUNCTION Real operator()(int n) const { return p[n + Face]; }
};
using After = Line<0>;
using Before = Line<-1>;

// Upwind-ordered stencil: s1..s5 with s3 the upwind cell.
struct Stencil5 { Real s1, s2, s3, s4, s5; };
template <typename L>
KOKKOS_FORCEINLINE_FUNCTION Stencil5 upwind5(bool pos, const L& l) {
  return pos ? Stencil5{l(-2), l(-1), l(0), l(1), l(2)} : Stencil5{l(3), l(2), l(1), l(0), l(-1)};
}
template <typename L>
KOKKOS_FORCEINLINE_FUNCTION Real upstr3(bool pos, const L& l, Real weps) {
  return pos ? upstrpd(l(-1), l(0), l(1), weps) : upstrpd(l(2), l(1), l(0), weps);
}
KOKKOS_FORCEINLINE_FUNCTION Real absmax(const Stencil5& s) {
  using Kokkos::fabs;
  return max2(max2(max2(max2(fabs(s.s1), fabs(s.s2)), fabs(s.s3)), fabs(s.s4)), fabs(s.s5));
}

template <typename L> KOKKOS_FORCEINLINE_FUNCTION Real centred4(const L& l) { return flx4(l(-1), l(0), l(1), l(2)); }
template <typename L> KOKKOS_FORCEINLINE_FUNCTION Real centred6(const L& l) { return flx6(l(-2), l(-1), l(0), l(1), l(2), l(3)); }

// Flux through a horizontal face (hadv_flx4, 5 and 6, hadv_weno5). With skip_zero
// (pdef = 1) the WENO flux is zero where the field is below weps.
template <Scheme S, typename L>
KOKKOS_FORCEINLINE_FUNCTION Real hface(Real vel, const L& l, double weps, bool skip_zero = false) {
  if constexpr (S == Scheme::Centred4) {
    return vel*centred4(l);
  } else if constexpr (S == Scheme::Centred6) {
    return vel*centred6(l);
  } else {
    const Stencil5 s = upwind5(vel >= 0.0_r, l);
    if constexpr (S == Scheme::Weno5) {
      if (skip_zero && !(absmax(s) > Real(weps))) return 0.0_r;
      return vel*weno5(s.s1, s.s2, s.s3, s.s4, s.s5, weps);
    } else {
      return vel*flx5(s.s1, s.s2, s.s3, s.s4, s.s5);
    }
  }
}

// Vertical face between levels lev (l(0)) and lev+1, 5th order, reduced to 3rd
// order and then to linear interpolation where the stencil would leave
// lo..hi (vadv_flx5, vadv_lwr_flx_*). `lin` is the linear interpolation.
template <typename L>
KOKKOS_FORCEINLINE_FUNCTION Real vface_flx5(Real vel, const L& l, int lev, int lo, int hi, Real lin) {
  const bool pos = (vel >= 0.0_r);
  const int up = pos ? lev : lev + 1;                // upwind level
  const int room = Kokkos::min(up - lo, hi - up);
  if (room >= 2) {
    const Stencil5 s = upwind5(pos, l);
    return vel*flx5(s.s1, s.s2, s.s3, s.s4, s.s5);
  }
  if (room == 1) return pos ? vel*flx3(l(-1), l(0), l(1)) : vel*flx3(l(2), l(1), l(0));
  return lin;
}

// Same for WENO5 (vadv_weno5, vadv_lwr_weno_*): upstrpd next to the linear
// faces. At the two upper faces the Fortran tests `vel > 0` instead of
// `vel >= 0`; only the sign of a zero flux depends on it.
template <typename L>
KOKKOS_FORCEINLINE_FUNCTION Real vface_weno5(Real vel, const L& l, int lev, int lo, int hi, Real lin,
                                             double weps, bool skip_zero = false) {
  const bool pos = (vel >= 0.0_r);
  const int up = pos ? lev : lev + 1;
  const int room = Kokkos::min(up - lo, hi - up);
  if (room >= 2) {
    const Stencil5 s = upwind5(pos, l);
    if (skip_zero && !(absmax(s) > Real(weps))) return 0.0_r;
    return vel*weno5(s.s1, s.s2, s.s3, s.s4, s.s5, weps);
  }
  if (room == 1) return vel*upstr3(pos, l, Real(weps));
  return lin;
}

// Centred, 4th or 6th order: next to the linear faces 4th order in both
// (vadv_flx4, vadv_flx6, vadv_lwr_flx_4, vadv_lwr_flx_2).
template <Scheme S, typename L>
KOKKOS_FORCEINLINE_FUNCTION Real vface_centred(Real vel, const L& l, int lev, int lo, int hi, Real lin) {
  const int room = Kokkos::min(lev - lo, hi - lev - 1);
  if (S == Scheme::Centred6 && room >= 2) return vel*centred6(l);
  if (room >= 1) return vel*centred4(l);
  return lin;
}

template <Scheme S, typename L>
KOKKOS_FORCEINLINE_FUNCTION Real vface(Real vel, const L& l, int lev, int lo, int hi, Real lin, double weps, bool skip_zero = false) {
  if constexpr (S == Scheme::Weno5) return vface_weno5(vel, l, lev, lo, hi, lin, weps, skip_zero);
  else if constexpr (S == Scheme::Upwind5) return vface_flx5(vel, l, lev, lo, hi, lin);
  else return vface_centred<S>(vel, l, lev, lo, hi, lin);
}

} // namespace flux
} // namespace cm1k

#endif
