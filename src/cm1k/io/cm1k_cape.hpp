#ifndef CM1K_CAPE_HPP
#define CM1K_CAPE_HPP

#include "share/cm1k_farray.hpp"
#include "share/cm1k_libm.hpp"

namespace cm1k {

// CAPE and CIN [J/kg] and the heights [m] of the LCL and LFC for a parcel with
// the mean properties of the lowest 500 m that rises pseudoadiabatically
// (getcape.F by G. Bryan, source = 3, adiabat = 1). -1: no such level.
struct Parcel500 {
  Real cape = 0, cin = 0, lcl = -1, lfc = -1;

  // level(k, p, t, q), k = 1..nk (1 is the surface): pressure [Pa], temperature [K], vapour [kg/kg]
  template <typename F> KOKKOS_FUNCTION static Parcel500 rise(int nk, const F& level) {
    constexpr Real g = 9.81_r, cp = 1005.7_r, rd = 287.04_r, rv = 461.5_r, xlv = 2501000.0_r, cpv = 1875.0_r, cpl = 4190.0_r;
    constexpr Real lv2 = cpl-cpv, lv1 = xlv+lv2*273.15_r, reps = rv/rd, eps = rd/rv, rddcp = rd/cp, cpdg = cp/g;
    constexpr Real depth = 500.0_r, step = 200.0_r;
    struct Air { Real p, pi, th, thv, q, z; };
    auto at = [&](int k, const Air* below) {
      Air a{};
      Real t;
      level(k, a.p, t, a.q);
      a.q = Kokkos::fmax(a.q, 1.0e-10_r);
      a.pi = libm::pow(a.p*1.0e-5_r, rddcp);
      a.th = t/a.pi;
      a.thv = a.th*(1.0_r+reps*a.q)/(1.0_r+a.q);
      a.z = below ? below->z-cpdg*0.5_r*(a.thv+below->thv)*(a.pi-below->pi) : 0.0_r;
      return a;
    };
    auto saturation = [&](Real p, Real t) {
      const Real es = Kokkos::fmin(611.2_r*libm::exp(17.67_r*(t-273.15_r)/(t-29.65_r)), p*0.5_r);
      return eps*es/(p-es);
    };

    // the parcel: a mean over the mixed layer
    Parcel500 r;
    const Air first = at(1, nullptr);
    double avgth = 0, avgqv = 0;
    Air a = first, b = at(2, &a);
    if (b.z > depth) { avgth = first.th; avgqv = first.q; }
    else {
      int k = 2;
      while (b.z <= depth && k < nk) {
        avgth += 0.5*double(b.z-a.z)*(b.th+a.th);
        avgqv += 0.5*double(b.z-a.z)*(b.q+a.q);
        a = b; ++k; b = at(k, &a);
      }
      if (b.z < depth) return r;                 // the whole model is in the layer
      const Real w = (depth-a.z)/(b.z-a.z), th = a.th+(b.th-a.th)*w, q = a.q+(b.q-a.q)*w;
      avgth = (avgth+0.5*double(depth-a.z)*(th+a.th))/depth;
      avgqv = (avgqv+0.5*double(depth-a.z)*(q+a.q))/depth;
    }

    Real th2 = Real(avgth), qv2 = Real(avgqv), pi2 = first.pi, p2 = first.p, t2 = th2*pi2, ql2 = 0, qt = qv2, narea = 0;
    Real b2 = g*(th2*(1.0_r+reps*qv2)/(1.0_r+qv2)-first.thv)/first.thv;
    Air under = first;
    for (int k = 2; k <= nk; ++k) {
      const Air here = at(k, &under);
      const Real b1 = b2;
      Real dp = under.p-here.p;
      const int nloop = dp < step ? 1 : 1+int(dp/step);
      dp = dp/Real(nloop);
      for (int n = 1; n <= nloop; ++n) {
        const Real p1 = p2, t1 = t2, th1 = th2, qv1 = qv2, ql1 = ql2;
        p2 = p2-dp;
        pi2 = libm::pow(p2*1.0e-5_r, rddcp);
        const Real dlnp = libm::log(p2/p1);
        Real last = th1;
        for (int it = 1;; ++it) {
          t2 = last*pi2;
          qv2 = Kokkos::fmin(qt, saturation(p2, t2));
          ql2 = Kokkos::fmax(qt-qv2, 0.0_r);
          const Real tbar = 0.5_r*(t1+t2), qvbar = 0.5_r*(qv1+qv2), qlbar = 0.5_r*(ql1+ql2), lhv = lv1-lv2*tbar;
          const Real rm = rd+rv*qvbar, cpm = cp+cpv*qvbar+cpl*qlbar;
          th2 = th1*libm::exp(lhv*(ql2-ql1)/(cpm*tbar)+(rm/cpm-rd/cp)*dlnp);
          if (it > 100) { r.cape = r.cin = 0; return r; }       // as the Fortran, which keeps the heights
          if (!(Kokkos::fabs(th2-last) > 0.0002_r)) break;
          last = last+0.3_r*(th2-last);
        }
        if (ql2 >= 1.0e-10_r && r.lcl < 0.0_r) r.lcl = under.z+(here.z-under.z)*Real(n)/Real(nloop);
        qt = qv2;                                // the water falls out
        ql2 = 0.0_r;
      }
      b2 = g*(th2*(1.0_r+reps*qv2)/(1.0_r+qv2)-here.thv)/here.thv;
      const Real dz = here.z-under.z;
      if (r.lcl > 0.0_r && r.lfc < 0.0_r && b2 > 0.0_r) r.lfc = b1 > 0.0_r ? r.lcl : under.z+dz*(0.0_r-b1)/(b2-b1);
      Real parea = 0.0_r;
      if (b2 >= 0.0_r && b1 < 0.0_r) {
        const Real frac = b2/(b2-b1);
        parea = 0.5_r*b2*dz*frac;
        r.cin = r.cin+narea-0.5_r*b1*dz*(1.0_r-frac);
        narea = 0.0_r;
      } else if (b2 < 0.0_r && b1 > 0.0_r) {
        const Real frac = b1/(b1-b2);
        parea = 0.5_r*b1*dz*frac;
        narea = -0.5_r*b2*dz*(1.0_r-frac);
      } else if (b2 < 0.0_r) {
        narea = narea-0.5_r*dz*(b1+b2);
      } else {
        parea = 0.5_r*dz*(b1+b2);
        narea = 0.0_r;
      }
      r.cape = r.cape+Kokkos::fmax(0.0_r, parea);
      if (here.p <= 10000.0_r && b2 < 0.0_r) break;
      under = here;
    }
    return r;
  }
};

} // namespace cm1k

#endif
