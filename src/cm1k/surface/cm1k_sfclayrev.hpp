#ifndef CM1K_SFCLAYREV_HPP
#define CM1K_SFCLAYREV_HPP

// The revised MM5 surface layer of WRF (Jimenez et al. 2012) as CM1 runs it
// over water with isftcflx = 0: sfclayrev.F, SFCLAYREV1D for one column.
// Scalar roughness lengths follow Fairall et al. (2003).

#include "share/cm1k_farray.hpp"
#include "share/cm1k_math.hpp"

namespace cm1k::sfclayrev {

// Integrated similarity functions, z/L = x. Tabulated every 0.01 up to
// |x| = 10 (psim_stab etc. in the Fortran), evaluated beyond.
KOKKOS_INLINE_FUNCTION Real psim_stable_full(Real x) {
  return -6.1_r*libm::log(x+libm::pow(1.0_r+libm::pow(x, 2.5_r), 1.0_r/2.5_r));
}
KOKKOS_INLINE_FUNCTION Real psih_stable_full(Real x) {
  return -5.3_r*libm::log(x+libm::pow(1.0_r+libm::pow(x, 1.1_r), 1.0_r/1.1_r));
}
// convective part: ym = (1 - c x)**0.33
KOKKOS_INLINE_FUNCTION Real psi_conv(Real ym) {
  const Real s3 = Kokkos::sqrt(3.0_r);
  return (3.0_r/2.0_r)*libm::log((ym*ym+ym+1.0_r)/3.0_r)-s3*Kokkos::atan((2.0_r*ym+1.0_r)/s3)+4.0_r*Kokkos::atan(1.0_r)/s3;
}
KOKKOS_INLINE_FUNCTION Real psim_unstable_full(Real z) {
  const Real x = libm::pow(1.0_r-16.0_r*z, 0.25_r);
  const Real psimk = 2.0_r*libm::log(0.5_r*(1.0_r+x))+libm::log(0.5_r*(1.0_r+x*x))-2.0_r*Kokkos::atan(x)+2.0_r*Kokkos::atan(1.0_r);
  const Real psimc = psi_conv(libm::pow(1.0_r-10.0_r*z, 0.33_r));
  return (psimk+z*z*psimc)/(1.0_r+z*z);
}
KOKKOS_INLINE_FUNCTION Real psih_unstable_full(Real z) {
  const Real y = Kokkos::sqrt(1.0_r-16.0_r*z);
  const Real psihk = 2.0_r*libm::log((1.0_r+y)/2.0_r);
  const Real psihc = psi_conv(libm::pow(1.0_r-34.0_r*z, 0.33_r));
  return (psihk+z*z*psihc)/(1.0_r+z*z);
}

struct Tables {
  FArray1 psim_stab, psih_stab, psim_unstab, psih_unstab;   // 0:1000

  void build();       // on the host, so every device uses the same bits

  KOKKOS_INLINE_FUNCTION static Real lookup(const FArray1& t, Real x100, int n) {
    return t(n)+(x100-Real(n))*(t(n+1)-t(n));
  }
  KOKKOS_INLINE_FUNCTION Real psim(bool stable, Real x) const {
    const Real x100 = stable ? x*100.0_r : -x*100.0_r;
    if (x100 < 999.0_r) return lookup(stable ? psim_stab : psim_unstab, x100, int(x100));
    return stable ? psim_stable_full(x) : psim_unstable_full(x);
  }
  KOKKOS_INLINE_FUNCTION Real psih(bool stable, Real x) const {
    const Real x100 = stable ? x*100.0_r : -x*100.0_r;
    if (x100 < 999.0_r) return lookup(stable ? psih_stab : psih_unstab, x100, int(x100));
    return stable ? psih_stable_full(x) : psih_unstable_full(x);
  }

  // Bulk Richardson number of z/L = zol minus ri. Changes zol to 0 if it has
  // the wrong sign, as the Fortran does through its dummy argument.
  KOKKOS_INLINE_FUNCTION Real zolri2(Real& zol, Real ri, Real z, Real z0) const {
    if (zol*ri < 0.0_r) zol = 0.0_r;
    const Real zol0 = zol*z0/z;                 // z0/L
    const Real zol3 = zol+zol0;                 // (z+z0)/L
    const bool stable = !(ri < 0.0_r);
    const Real ln = libm::log((z+z0)/z0);
    const Real psix = ln-(psim(stable, zol3)-psim(stable, zol0));
    const Real psih_ = ln-(psih(stable, zol3)-psih(stable, zol0));
    return zol*psih_/(psix*psix)-ri;
  }
  // z/L from the bulk Richardson number by the secant method
  KOKKOS_INLINE_FUNCTION Real zolri(Real ri, Real z, Real z0) const {
    Real x1 = ri < 0.0_r ? -5.0_r : 0.0_r, x2 = ri < 0.0_r ? 0.0_r : 5.0_r;
    Real fx1 = zolri2(x1, ri, z, z0), fx2 = zolri2(x2, ri, z, z0);
    Real zol = 0.0_r;
    // (the Fortran has no iteration limit)
    for (int n = 0; n < 1000 && Kokkos::fabs(x1-x2) > 0.01_r; ++n) {
      if (fx1 == fx2) break;
      if (Kokkos::fabs(fx2) < Kokkos::fabs(fx1)) {
        x1 = x1-fx1/(fx2-fx1)*(x2-x1);
        fx1 = zolri2(x1, ri, z, z0);
        zol = x1;
      } else {
        x2 = x2-fx2/(fx2-fx1)*(x2-x1);
        fx2 = zolri2(x2, ri, z, z0);
        zol = x2;
      }
    }
    return zol;
  }
};

struct Params {
  Real cp, g, rovcp, ep1, ep2, karman, p1000mb;
  Real vsgd;            // subgrid gustiness of coarse grids (Mahrt and Sun 1995)
  Real qsat_factor = 1; // saturation specific humidity over the sea relative to fresh water
  Real z0h;             // roughness length for heat and moisture; 0: that of the scheme
  Real min_wind = 0.1_r; // m/s, floor of the wind that makes the fluxes (0.1 in WRF)
  bool set_znt;         // keep znt instead of the Charnock relation
};

// Saturation mixing ratio over the sea from that over fresh water: `factor` acts on the specific humidity. 1 keeps the bits
KOKKOS_INLINE_FUNCTION Real salty(Real qvsat, Real factor) { return factor*qvsat/(1.0_r+(1.0_r-factor)*qvsat); }

struct Input {
  Real u, v, t, qv, p;  // lowest model level; winds relative to the ground
  Real dz8w;            // thickness of the lowest layer
  Real psfc, tsk, rho;  // pressure and (CM1) dry density at the surface, SST
};

struct Output {
  Real zol, psim, psih, fm, fh, gz1oz0, wspd, br;
  Real hfx, qfx, flqc, cpm, qsfc, u10, v10, th2, t2, q2, ck, cd, cda;
};

// znt, ust and mol are carried from step to step.
KOKKOS_INLINE_FUNCTION Output column(const Tables& f, const Params& c, const Input& a, Real& znt, Real& ust, Real& mol) {
  constexpr Real czo = 0.0185_r;
  Output o;
  const Real psfc = a.psfc/1000.0_r;            // cb
  const Real thgb = a.tsk*pow_pos(c.p1000mb/a.psfc, c.rovcp);
  const Real pl = a.p/1000.0_r;
  const Real thx = a.t*pow_pos(c.p1000mb*0.001_r/pl, c.rovcp);
  const Real qx = a.qv;
  const Real thvx = thx*(1.0_r+c.ep1*qx);
  const Real e1 = 0.6112_r*libm::exp(17.67_r*(a.tsk-273.15_r)/(a.tsk-29.65_r));
  const Real qsfc = salty(c.ep2*e1/(psfc-e1), c.qsat_factor);
  o.cpm = c.cp*(1.0_r+0.8_r*qx);
  const Real za = 0.5_r*a.dz8w;
  const Real govrth = c.g/thx;

  // bulk Richardson number
  o.gz1oz0 = libm::log((za+znt)/znt);
  const Real gz10oz0 = libm::log((10.0_r+znt)/znt);
  const Real tskv = thgb*(1.0_r+c.ep1*qsfc);
  const Real dthvdz = thvx-tskv;
  const Real dthvm = (-dthvdz >= 0.0_r) ? -dthvdz : 0.0_r;
  const Real vconv = Kokkos::sqrt(dthvm);
  Real wspd = Kokkos::sqrt(a.u*a.u+a.v*a.v);
  wspd = Kokkos::sqrt(wspd*wspd+vconv*vconv+c.vsgd*c.vsgd);
  wspd = Kokkos::fmax(wspd, c.min_wind);
  Real br = govrth*za*dthvdz/(wspd*wspd);
  if (mol < 0.0_r) br = Kokkos::fmin(br, 0.0_r);
  o.wspd = wspd;
  o.br = br;

  // stability parameter z/L
  Real zol = 0.0_r;
  if (br > 0.0_r) zol = f.zolri(Kokkos::fmin(br, 250.0_r), za, znt);
  if (br < 0.0_r) {
    if (ust < 0.001_r) zol = br*o.gz1oz0;
    else               zol = f.zolri(Kokkos::fmax(br, -250.0_r), za, znt);
  }
  o.zol = zol;
  Real psim = 0.0_r, psim10 = 0.0_r;
  if (br != 0.0_r) {
    const bool stable = br > 0.0_r;
    const Real zol0 = zol*znt/za;
    psim   = f.psim(stable, zol*(za+znt)/za)-f.psim(stable, zol0);
    psim10 = f.psim(stable, zol*(10.0_r+znt)/za)-f.psim(stable, zol0);
    if (!stable) {
      psim   = Kokkos::fmin(psim,   0.9_r*o.gz1oz0);
      psim10 = Kokkos::fmin(psim10, 0.9_r*gz10oz0);
    }
  }
  o.psim = psim;
  const Real dtg = thx-thgb;
  const Real psix = o.gz1oz0-psim, psix10 = gz10oz0-psim10;

  // roughness length for heat and moisture
  const Real visc = (1.32_r+0.009_r*(a.t-273.15_r))*1.0e-5_r;
  const Real restar = ust*znt/visc;
  Real z0t = 5.5e-5_r*pow_pos(restar, -0.60_r);
  z0t = Kokkos::fmin(z0t, 1.0e-4_r);
  z0t = Kokkos::fmax(z0t, 2.0e-9_r);
  if (c.z0h > 0.0_r) z0t = c.z0h;
  auto psih_to = [&](Real z) {                  // psih between z0t and z + z0t
    if (zol == 0.0_r) return 0.0_r;
    const bool stable = zol > 0.0_r;
    return f.psih(stable, zol*(z+z0t)/za)-f.psih(stable, zol*z0t/za);
  };
  o.psih = psih_to(za);
  const Real psit   = libm::log((za+z0t)/z0t)-o.psih;           // also for moisture: z0q = z0t
  const Real psit2  = libm::log((2.0_r+z0t)/z0t)-psih_to(2.0_r);
  const Real psiq10 = libm::log((10.0_r+z0t)/z0t)-psih_to(10.0_r);

  o.ck  = (c.karman/psix10)*(c.karman/psiq10);
  o.cd  = (c.karman/psix10)*(c.karman/psix10);
  o.cda = (c.karman/psix)*(c.karman/psix);

  // averaged with the old value to prevent oscillations
  ust = 0.5_r*ust+0.5_r*c.karman*wspd/psix;
  o.u10 = a.u*psix10/psix;
  o.v10 = a.v*psix10/psix;
  o.th2 = thgb+dtg*psit2/psit;
  o.q2 = qsfc+(qx-qsfc)*psit2/psit;
  o.t2 = o.th2*pow_pos(a.psfc/c.p1000mb, c.rovcp);
  mol = c.karman*dtg/psit;                      // theta* (Prandtl number 1)
  o.fm = psix;
  o.fh = psit;

  if (!c.set_znt) {
    znt = czo*ust*ust/c.g+0.11_r*1.5e-5_r/ust;
    znt = Kokkos::fmin(znt, 2.85e-3_r);
  }

  // surface fluxes (kg/m2/s and W/m2); no dew
  o.flqc = a.rho*ust*c.karman/psit;
  const Real flhc = (Kokkos::fabs(thx-thgb) > 1.0e-5_r) ? o.cpm*a.rho*ust*mol/(thx-thgb) : 0.0_r;
  o.qfx = Kokkos::fmax(o.flqc*(qsfc-qx), 0.0_r);
  o.hfx = flhc*(thgb-thx);
  // CM1 (slab.F, turb.F) replaces qsfc with the value that goes with the flux
  o.qsfc = (o.flqc != 0.0_r) ? qx+o.qfx/o.flqc : qx;
  return o;
}

} // namespace cm1k::sfclayrev

#endif
