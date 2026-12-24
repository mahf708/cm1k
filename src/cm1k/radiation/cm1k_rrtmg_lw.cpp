#include "radiation/cm1k_rrtmg_lw.hpp"

namespace cm1k::rrtmg {

namespace lw_impl {

using namespace lw;

struct Prepare {};
struct Finish {};

constexpr int kNg[nbndlw] = {ng1, ng2, ng3, ng4, ng5, ng6, ng7, ng8, ng9, ng10, ng11, ng12, ng13, ng14, ng15, ng16};
constexpr int ng_of(int band) { return kNg[band - 1]; }
constexpr int g_offset(int band) {      // g-points of the bands before this one
  int n = 0;
  for (int b = 1; b < band; ++b) n += kNg[b - 1];
  return n;
}
static_assert(g_offset(nbndlw) + ng16 == ngptlw);
// The size of a band. Device code takes the sizes from here: ng_of and
// g_offset are host functions.
template <int band> struct Band {
  static constexpr int ng = ng_of(band), first_g = g_offset(band);
};

// The kernels of a band: optical depths, then radiative transfer
template <int band> struct Gas {};
template <int band> struct Transfer {};
constexpr int kPass = 4;        // g-points that the transfer takes together

struct Longwave : LwTables {
  Columns x;
  Clouds cld;
  Subcolumns<ngptlw> sub;
  Profiles prof;
  LwOutput out;
  int nk = 0, nlayers = 0;
  Real co2 = 0, ch4 = 0, n2o = 0;

  CI0 ierr;
  // gas state: rrtmg_lw's inatm and setcoef
  CI0 ntrop;                                                    // layers below ~100 hPa (laytrop)
  C0 pwvcm;                                                     // precipitable water [cm]
  C1 pz, tz;                                                    // interfaces 0:nlayers
  C1 pavel, tavel, coldry;                                      // layers 1:nlayers, as all the following
  CI1 jp, jt, jt1, indself, indfor, indminor;
  C1 colh2o, colco2, colo3, coln2o, colco, colch4, colo2, colbrd;
  C1 selffac, selffrac, forfac, forfrac, minorfrac, scaleminor, scaleminorn2, fac00, fac01, fac10, fac11;
  C1 rat_h2oco2, rat_h2oco2_1, rat_h2oo3, rat_h2oo3_1, rat_h2on2o, rat_h2on2o_1, rat_h2och4, rat_h2och4_1,
     rat_n2oco2, rat_n2oco2_1, rat_o3co2, rat_o3co2_1;
  // one band
  C2 taug, fracs;                                               // (layer, g-point of the band)
  C1 odcld, abscld;                                             // cloud optical depth and absorptivity, layers 1:nk
  C1 planklay, planklev;                                        // layers 1:nlayers, interfaces 0:nlayers
  C1 urad, drad, clrurad, clrdrad;                              // radiances summed over the band, interfaces
  C2 cloudup;                                                   // emission of a cloudy layer (layer 1:nk, g-point of the pass)
  // fluxes summed over the bands, interfaces 0:nlayers
  C1 totuflux, totdflux, totuclfl, totdclfl;

  void layout(ColumnPool& pool) {
    const int nl = nlayers;
    sub.layout(pool, nk);
    for (CI0* a : {&ierr, &ntrop}) pool.add(*a);
    pool.add(pwvcm);
    for (C1* a : {&pz, &tz, &planklev, &urad, &drad, &clrurad, &clrdrad, &totuflux, &totdflux, &totuclfl, &totdclfl})
      pool.add(*a, 0, nl);
    for (CI1* a : {&jp, &jt, &jt1, &indself, &indfor, &indminor}) pool.add(*a, 1, nl);
    for (C1* a : {&pavel, &tavel, &coldry, &colh2o, &colco2, &colo3, &coln2o, &colco, &colch4, &colo2, &colbrd,
                  &selffac, &selffrac, &forfac, &forfrac, &minorfrac, &scaleminor, &scaleminorn2, &fac00, &fac01,
                  &fac10, &fac11, &rat_h2oco2, &rat_h2oco2_1, &rat_h2oo3, &rat_h2oo3_1, &rat_h2on2o, &rat_h2on2o_1,
                  &rat_h2och4, &rat_h2och4_1, &rat_n2oco2, &rat_n2oco2_1, &rat_o3co2, &rat_o3co2_1, &planklay})
      pool.add(*a, 1, nl);
    for (C1* a : {&odcld, &abscld}) pool.add(*a, 1, nk);
    for (C2* a : {&taug, &fracs}) pool.add(*a, 1, nl, 1, mg);
    pool.add(cloudup, 1, nk, 0, kPass - 1);
  }

  // Column amounts of CCl4, CFC-11, CFC-12 and CFC-22 (ix = 1..4)
  KOKKOS_FORCEINLINE_FUNCTION Real wx(int c, int ix, int lay) const {
    if (prof.no_cfc) return 0.0_r;
    const Real vmr = ix == 1 ? 0.093e-9_r : ix == 2 ? 0.251e-9_r : ix == 3 ? 0.538e-9_r : 0.169e-9_r;
    return coldry(c, lay)*vmr*1.0e-20_r;
  }

  // The gas state of a layer, read once for all g-points. Some members are
  // undefined below or above ntrop (see Prepare); the bands do not use them there.
  struct Layer {
    const int jp, jt, jt1, indself, indfor, indminor;
    const Real pavel, coldry, colh2o, colco2, colo3, coln2o, colco, colch4, colo2, colbrd, selffac, selffrac, forfac, forfrac,
        minorfrac, scaleminor, scaleminorn2, fac00, fac01, fac10, fac11, rat_h2oco2, rat_h2oco2_1, rat_h2oo3, rat_h2oo3_1,
        rat_h2on2o, rat_h2on2o_1, rat_h2och4, rat_h2och4_1, rat_n2oco2, rat_n2oco2_1, rat_o3co2, rat_o3co2_1;
    KOKKOS_FORCEINLINE_FUNCTION Layer(const Longwave& f, int c, int k)
      : jp(f.jp(c, k)), jt(f.jt(c, k)), jt1(f.jt1(c, k)), indself(f.indself(c, k)), indfor(f.indfor(c, k)),
        indminor(f.indminor(c, k)), pavel(f.pavel(c, k)), coldry(f.coldry(c, k)), colh2o(f.colh2o(c, k)),
        colco2(f.colco2(c, k)), colo3(f.colo3(c, k)), coln2o(f.coln2o(c, k)), colco(f.colco(c, k)), colch4(f.colch4(c, k)),
        colo2(f.colo2(c, k)), colbrd(f.colbrd(c, k)), selffac(f.selffac(c, k)), selffrac(f.selffrac(c, k)),
        forfac(f.forfac(c, k)), forfrac(f.forfrac(c, k)), minorfrac(f.minorfrac(c, k)), scaleminor(f.scaleminor(c, k)),
        scaleminorn2(f.scaleminorn2(c, k)), fac00(f.fac00(c, k)), fac01(f.fac01(c, k)), fac10(f.fac10(c, k)),
        fac11(f.fac11(c, k)), rat_h2oco2(f.rat_h2oco2(c, k)), rat_h2oco2_1(f.rat_h2oco2_1(c, k)),
        rat_h2oo3(f.rat_h2oo3(c, k)), rat_h2oo3_1(f.rat_h2oo3_1(c, k)), rat_h2on2o(f.rat_h2on2o(c, k)),
        rat_h2on2o_1(f.rat_h2on2o_1(c, k)), rat_h2och4(f.rat_h2och4(c, k)), rat_h2och4_1(f.rat_h2och4_1(c, k)),
        rat_n2oco2(f.rat_n2oco2(c, k)), rat_n2oco2_1(f.rat_n2oco2_1(c, k)), rat_o3co2(f.rat_o3co2(c, k)),
        rat_o3co2_1(f.rat_o3co2_1(c, k)) {}
  };

#include "radiation/cm1k_rrtmg_lw_gas.inc"

  //-------------------------------------------------------------------------
  // The column up to the top of the atmosphere, the gas amounts and the
  // interpolation in pressure and temperature (RRTMG_LWRAD, inatm, setcoef).
  KOKKOS_FUNCTION void operator()(Prepare, int c) const {
    ierr(c) = kOk;
    for (int k = 0; k <= nlayers; ++k) {
      totuflux(c, k) = 0.0_r;
      totdflux(c, k) = 0.0_r;
      totuclfl(c, k) = 0.0_r;
      totdclfl(c, k) = 0.0_r;
    }

    // pz(k), tz(k): interface above layer k
    const int kte = nk;
    for (int k = 1; k <= nk + 1; ++k) {
      pz(c, k - 1) = x.p8w(c, k)*0.01_r;
      tz(c, k - 1) = x.t8w(c, k);
    }
    for (int k = 1; k <= nk; ++k) {
      pavel(c, k) = x.p3d(c, k)*0.01_r;
      tavel(c, k) = x.t3d(c, k);
    }
    const Real minpres = 4.0_r, ptop = pz(c, kte);
    const Real deltap = (ptop - minpres)/(Real(nlayers) - Real(kte) - 1.0_r);
    for (int l = kte + 1; l <= nlayers; ++l) {
      pz(c, l) = l < nlayers ? pz(c, l - 1) - deltap : 0.0_r;
      pavel(c, l) = 0.5_r*(pz(c, l - 1) + pz(c, l));
    }
    const Real tshift = tz(c, kte - 1) - prof.mean_temp(pz(c, kte - 1));
    for (int l = kte + 1; l <= nlayers + 1; ++l) {       // interface l, below layer l
      if (prof.nbg > 0 && l >= kte + 2) tz(c, l - 1) = prof.bg_temp(pz(c, l - 1));
      else tz(c, l - 1) = prof.mean_temp(pz(c, l - 1)) + tshift;
      tavel(c, l - 1) = 0.5_r*(tz(c, l - 1) + tz(c, l - 2));
    }

    const Real stpfac = 296.0_r/1013.0_r;
    const Real h2o_top = Kokkos::max(Kokkos::max(0.0_r, x.qv(c, kte)), 1.0e-12_r)*kAmdw;
    Real amttl = 0.0_r, wvttl = 0.0_r;
    int laytrop = 0;
    bool broken = false;
    for (int lay = 1; lay <= nlayers; ++lay) {
      Real wkl1 = lay <= kte ? Kokkos::max(Kokkos::max(0.0_r, x.qv(c, lay)), 1.0e-12_r)*kAmdw
                  : prof.nbg > 0 ? prof.bg_qv(pavel(c, lay))*kAmdw : h2o_top;
      Real wkl2 = co2, wkl3 = prof.ozone(pz(c, lay - 1), pz(c, lay))*kAmdo, wkl4 = n2o, wkl5 = 0.0_r, wkl6 = ch4, wkl7 = kO2;
      const Real amm = (1.0_r - wkl1)*kAmd + wkl1*kAmw;
      const Real cold = (pz(c, lay - 1) - pz(c, lay))*1.0e3_r*avogad/(1.0e2_r*grav*amm*(1.0_r + wkl1));
      coldry(c, lay) = cold;
      const Real summol = 0.0_r + wkl2 + wkl3 + wkl4 + wkl5 + wkl6 + wkl7;
      const Real wbrodl = cold*(1.0_r - summol);
      wkl1 = cold*wkl1; wkl2 = cold*wkl2; wkl3 = cold*wkl3; wkl4 = cold*wkl4; wkl5 = cold*wkl5; wkl6 = cold*wkl6; wkl7 = cold*wkl7;
      amttl = amttl + cold + wkl1;
      wvttl = wvttl + wkl1;

      const Real p = pavel(c, lay), t = tavel(c, lay);
      const Real plog = libm::log(p);
      const int j = Kokkos::min(Kokkos::max(int(36.0_r - 5*(plog + 0.04_r)), 1), 58);
      const Real fp = 5.0_r*(preflog(j) - plog);
      const int it = Kokkos::min(Kokkos::max(int(3.0_r + (t - tref(j))/15.0_r), 1), 4);
      const Real ft = ((t - tref(j))/15.0_r) - Real(it - 3);
      const int it1 = Kokkos::min(Kokkos::max(int(3.0_r + (t - tref(j + 1))/15.0_r), 1), 4);
      const Real ft1 = ((t - tref(j + 1))/15.0_r) - Real(it1 - 3);
      jp(c, lay) = j; jt(c, lay) = it; jt1(c, lay) = it1;
      const Real water = wkl1/cold;
      const Real scalefac = p*stpfac/t;

      const Real h2o = 1.0e-20_r*wkl1;
      auto col = [&](Real w) { const Real a = 1.0e-20_r*w; return a == 0.0_r ? 1.0e-32_r*cold : a; };
      colh2o(c, lay) = h2o;
      colco2(c, lay) = col(wkl2);
      colo3(c, lay) = col(wkl3);
      coln2o(c, lay) = col(wkl4);
      colco(c, lay) = col(wkl5);
      colch4(c, lay) = col(wkl6);
      colo2(c, lay) = 1.0e-20_r*wkl7;
      colbrd(c, lay) = 1.0e-20_r*wbrodl;

      const Real forf = scalefac/(1.0_r + water);
      const Real selff = water*forf;
      scaleminor(c, lay) = p/t;
      scaleminorn2(c, lay) = (p/t)*(wbrodl/(cold + wkl1));
      Real factor = (t - 180.8_r)/7.2_r;
      const int im = Kokkos::min(18, Kokkos::max(1, int(factor)));
      indminor(c, lay) = im;
      minorfrac(c, lay) = factor - Real(im);
      rat_h2oco2(c, lay) = chi_mls(1, j)/chi_mls(2, j);
      rat_h2oco2_1(c, lay) = chi_mls(1, j + 1)/chi_mls(2, j + 1);
      if (plog > 4.56_r) {
        // the gas tables are chosen by the number of these layers: they must be the lowest ones
        if (laytrop != lay - 1) broken = true;
        laytrop = laytrop + 1;
        factor = (332.0_r - t)/36.0_r;
        const int ifor = Kokkos::min(2, Kokkos::max(1, int(factor)));
        indfor(c, lay) = ifor;
        forfrac(c, lay) = factor - Real(ifor);
        factor = (t - 188.0_r)/7.2_r;
        const int is = Kokkos::min(9, Kokkos::max(1, int(factor) - 7));
        indself(c, lay) = is;
        selffrac(c, lay) = factor - Real(is + 7);
        rat_h2oo3(c, lay) = chi_mls(1, j)/chi_mls(3, j);
        rat_h2oo3_1(c, lay) = chi_mls(1, j + 1)/chi_mls(3, j + 1);
        rat_h2on2o(c, lay) = chi_mls(1, j)/chi_mls(4, j);
        rat_h2on2o_1(c, lay) = chi_mls(1, j + 1)/chi_mls(4, j + 1);
        rat_h2och4(c, lay) = chi_mls(1, j)/chi_mls(6, j);
        rat_h2och4_1(c, lay) = chi_mls(1, j + 1)/chi_mls(6, j + 1);
        rat_n2oco2(c, lay) = chi_mls(4, j)/chi_mls(2, j);
        rat_n2oco2_1(c, lay) = chi_mls(4, j + 1)/chi_mls(2, j + 1);
      } else {
        indfor(c, lay) = 3;
        forfrac(c, lay) = (t - 188.0_r)/36.0_r - 1.0_r;
        rat_o3co2(c, lay) = chi_mls(3, j)/chi_mls(2, j);
        rat_o3co2_1(c, lay) = chi_mls(3, j + 1)/chi_mls(2, j + 1);
      }
      const Real compfp = 1.0_r - fp;
      fac10(c, lay) = compfp*ft;
      fac00(c, lay) = compfp*(1.0_r - ft);
      fac11(c, lay) = fp*ft1;
      fac01(c, lay) = fp*(1.0_r - ft1);
      selffac(c, lay) = h2o*selff;
      forfac(c, lay) = h2o*forf;
    }
    ntrop(c) = laytrop;
    const Real wvsh = (kAmw*wvttl)/(kAmd*amttl);
    pwvcm(c) = wvsh*(1.0e3_r*pz(c, 0))/(1.0e2_r*grav);

    Real pm[4];
    for (int k = 1; k <= 4; ++k) pm[k - 1] = pavel(c, k)*1.0e2_r;
    if (broken) ierr(c) = kTropopause;
    if (pm[0] < pm[1]) ierr(c) = kPressure;
    sub.generate(cld.cldf, nk, nlayers, x.seeds.by_index ? Kiss(x, c) : Kiss(pm[0], pm[1], pm[2], pm[3]), 150, c);
  }

  //-------------------------------------------------------------------------
  // cldprmc: optical depth of the clouds of layer k in a band
  KOKKOS_FUNCTION Real cloud_depth(int c, int k, int ib) const {
    const Real ciwp = cld.ciwp(c, k), clwp = cld.clwp(c, k), cswp = cld.cswp(c, k);
    if (!(ciwp + clwp + cswp >= 1.0e-20_r)) return 0.0_r;
    Real ice = 0.0_r, snow = 0.0_r, liquid = 0.0_r;
    if (ciwp + cswp != 0.0_r) {
      if (cld.reice(c, k) < 5.0_r || cld.reice(c, k) > 140.0_r) { ierr(c) = kIceRadius; return 0.0_r; }
      ice = IceIndex(cld.reice(c, k))(absice3, ib);
    }
    if (cswp > 0.0_r) {
      if (cld.resnow(c, k) < 5.0_r || cld.resnow(c, k) > 140.0_r) { ierr(c) = kSnowRadius; return 0.0_r; }
      snow = IceIndex(cld.resnow(c, k))(absice3, ib);
    }
    if (clwp != 0.0_r) {
      if (cld.reliq(c, k) < 2.5_r || cld.reliq(c, k) > 60.0_r) { ierr(c) = kLiquidRadius; return 0.0_r; }
      liquid = LiquidIndex(cld.reliq(c, k))(absliq1, ib);
    }
    return ciwp*ice + clwp*liquid + cswp*snow;
  }

  // Planck function of a band, integrated, at temperature t
  KOKKOS_FORCEINLINE_FUNCTION Real planck_band(Real t, int ib) const {
    const int i = Kokkos::min(Kokkos::max(int(t - 159.0_r), 1), 180);
    const Real f = t - 159.0_r - Real(i);
    const Real dbdt = totplnk(i + 1, ib) - totplnk(i, ib);
    return totplnk(i, ib) + f*dbdt;
  }

  template <int ib>
  KOKKOS_FORCEINLINE_FUNCTION void gas(int c) const {
    if constexpr (ib == 1) taugb1(c);
    else if constexpr (ib == 2) taugb2(c);
    else if constexpr (ib == 3) taugb3(c);
    else if constexpr (ib == 4) taugb4(c);
    else if constexpr (ib == 5) taugb5(c);
    else if constexpr (ib == 6) taugb6(c);
    else if constexpr (ib == 7) taugb7(c);
    else if constexpr (ib == 8) taugb8(c);
    else if constexpr (ib == 9) taugb9(c);
    else if constexpr (ib == 10) taugb10(c);
    else if constexpr (ib == 11) taugb11(c);
    else if constexpr (ib == 12) taugb12(c);
    else if constexpr (ib == 13) taugb13(c);
    else if constexpr (ib == 14) taugb14(c);
    else if constexpr (ib == 15) taugb15(c);
    else taugb16(c);
  }

  // taumol for band ib: taug and fracs at its g-points
  template <int ib>
  KOKKOS_FUNCTION void operator()(Gas<ib>, int c) const {
    if (ierr(c) == kOk) gas<ib>(c);
  }

  // rtrnmc for band ib: down and up through the column at each g-point with one
  // zenith angle (the diffusivity factor secdiff). A pass takes kPass g-points
  // together, which adds the radiances to the sums in the Fortran's order.
  template <int ib>
  KOKKOS_FUNCTION void operator()(Transfer<ib>, int c) const {
    if (ierr(c) != kOk) return;
    Real secdiff = 1.66_r;
    if (!(ib == 1 || ib == 4 || ib >= 10)) {
      secdiff = a0(ib) + a1(ib)*libm::exp(a2(ib)*pwvcm(c));
      if (secdiff > 1.80_r) secdiff = 1.80_r;
      if (secdiff < 1.50_r) secdiff = 1.50_r;
    }
    const Real semiss = x.emiss(c);
    const Real plankbnd = semiss*planck_band(x.tsk(c), ib);
    planklev(c, 0) = planck_band(tz(c, 0), ib);
    for (int lay = 1; lay <= nlayers; ++lay) {
      planklay(c, lay) = planck_band(tavel(c, lay), ib);
      planklev(c, lay) = planck_band(tz(c, lay), ib);
    }
    const int top = sub.top(c);
    for (int lay = 1; lay <= top; ++lay) {
      odcld(c, lay) = sub.any(c, lay) ? secdiff*cloud_depth(c, lay, ib) : 0.0_r;
      abscld(c, lay) = 1.0_r - libm::exp(-odcld(c, lay));
    }
    for (int lev = 0; lev <= nlayers; ++lev) {
      urad(c, lev) = 0.0_r;
      drad(c, lev) = 0.0_r;
      clrurad(c, lev) = 0.0_r;
      clrdrad(c, lev) = 0.0_r;
    }
    constexpr int ng = Band<ib>::ng;
    for (int first = 1; first <= ng; first += kPass)
      transfer<ng%kPass == 0>(c, Band<ib>::first_g, first, ng - first < kPass ? ng - first + 1 : kPass, top, secdiff, semiss, plankbnd);

    const Real dw = delwave(ib);
    for (int lev = nlayers; lev >= 0; --lev) {
      totuflux(c, lev) = totuflux(c, lev) + urad(c, lev)*wtdiff*dw;
      totdflux(c, lev) = totdflux(c, lev) + drad(c, lev)*wtdiff*dw;
      totuclfl(c, lev) = totuclfl(c, lev) + clrurad(c, lev)*wtdiff*dw;
      totdclfl(c, lev) = totdclfl(c, lev) + clrdrad(c, lev)*wtdiff*dw;
    }
  }

  // The n g-points from ig = first. On the way down the transmissivity of the
  // layers replaces taug and their emission upwards replaces fracs.
  template <bool full>
  KOKKOS_FORCEINLINE_FUNCTION void transfer(int c, int first_g, int first, int n, int top, Real secdiff, Real semiss,
                                            Real plankbnd) const {
    const int np = full ? kPass : n;
    Real rad[kPass], radclr[kPass], plfrac[kPass];              // radiance, all sky and clear sky
    for (int m = 0; m < np; ++m) rad[m] = radclr[m] = 0.0_r;
    Real below = planklev(c, nlayers);
    for (int lev = nlayers; lev >= 1; --lev) {
      const Real blay = planklay(c, lev);
      const Real dplankup = below - blay;
      below = planklev(c, lev - 1);
      const Real dplankdn = below - blay;
      const bool overcast = lev <= top && sub.any(c, lev);      // some g-point is cloudy in this layer
      const Real abscl = overcast ? abscld(c, lev) : 0.0_r, odcl = overcast ? odcld(c, lev) : 0.0_r;
      Real sum = drad(c, lev - 1), sumclr = lev <= top ? clrdrad(c, lev - 1) : 0.0_r;
      for (int m = 0; m < np; ++m) {
        const int ig = first + m;
        const Real frac = fracs(c, lev, ig);
        plfrac[m] = frac;
        Real odepth = secdiff*taug(c, lev, ig);
        if (odepth < 0.0_r) odepth = 0.0_r;
        Real atr, tfac;
        Real od = odepth;                                       // the optical depth that the cloud adds to
        if (odepth <= 0.06_r) {
          atr = odepth - 0.5_r*odepth*odepth;
          tfac = rec_6*odepth;
        } else {
          const int it = int(tblint*(odepth/(bpade + odepth)) + 0.5_r);
          if (overcast) od = tau_tbl(it);
          atr = 1.0_r - exp_tbl(it);
          tfac = tfn_tbl(it);
        }
        const Real bbd = frac*(blay + tfac*dplankdn);
        taug(c, lev, ig) = atr;
        fracs(c, lev, ig) = frac*(blay + tfac*dplankup);
        if (overcast) {
          const bool cloudy = sub.cloudy(c, lev, first_g + ig);
          const Real cldfmc = cloudy ? 1.0_r : 0.0_r, efclfrac = cloudy ? abscl : 0.0_r;
          const Real gassrc = odepth <= 0.06_r ? bbd*atr : atr*frac*(blay + tfac*dplankdn);
          const Real odtot = od + (cloudy ? odcl : 0.0_r);
          Real ato, tfactot;
          if (odepth + (cloudy ? odcl : 0.0_r) < 0.06_r) {
            ato = odtot - 0.5_r*odtot*odtot;
            tfactot = rec_6*odtot;
          } else {
            const int it = int(tblint*(odtot/(bpade + odtot)) + 0.5_r);
            ato = 1.0_r - exp_tbl(it);
            tfactot = tfn_tbl(it);
          }
          cloudup(c, lev, m) = frac*(blay + tfactot*dplankup)*ato;
          rad[m] = rad[m] - rad[m]*(atr + efclfrac*(1.0_r - atr)) + gassrc
                   + cldfmc*(frac*(blay + tfactot*dplankdn)*ato - gassrc);
        } else {
          rad[m] = rad[m] + (bbd - rad[m])*atr;
        }
        sum = sum + rad[m];
        if (lev <= top) {                                       // the clear-sky radiance differs below the highest cloud
          radclr[m] = radclr[m] + (bbd - radclr[m])*atr;
          sumclr = sumclr + radclr[m];
        } else {
          radclr[m] = rad[m];
        }
      }
      drad(c, lev - 1) = sum;
      clrdrad(c, lev - 1) = lev <= top ? sumclr : sum;
    }

    const Real reflect = 1.0_r - semiss;
    Real sum = urad(c, 0), sumclr = clrurad(c, 0);
    for (int m = 0; m < np; ++m) {
      const Real rad0 = plfrac[m]*plankbnd;
      rad[m] = rad0 + reflect*rad[m];
      radclr[m] = rad0 + reflect*radclr[m];
      sum = sum + rad[m];
      sumclr = sumclr + radclr[m];
    }
    urad(c, 0) = sum;
    clrurad(c, 0) = sumclr;
    for (int lev = 1; lev <= nlayers; ++lev) {
      const bool overcast = lev <= top && sub.any(c, lev);
      const Real abscl = overcast ? abscld(c, lev) : 0.0_r;
      sum = urad(c, lev);
      sumclr = top > 0 ? clrurad(c, lev) : 0.0_r;
      for (int m = 0; m < np; ++m) {
        const int ig = first + m;
        const Real atr = taug(c, lev, ig), emit = fracs(c, lev, ig);
        if (overcast) {
          const bool cloudy = sub.cloudy(c, lev, first_g + ig);
          const Real cldfmc = cloudy ? 1.0_r : 0.0_r, efclfrac = cloudy ? abscl : 0.0_r;
          const Real gassrc = emit*atr;
          rad[m] = rad[m] - rad[m]*(atr + efclfrac*(1.0_r - atr)) + gassrc + cldfmc*(cloudup(c, lev, m) - gassrc);
        } else {
          rad[m] = rad[m] + (emit - rad[m])*atr;
        }
        sum = sum + rad[m];
        if (top > 0) {
          radclr[m] = radclr[m] + (emit - radclr[m])*atr;
          sumclr = sumclr + radclr[m];
        }
      }
      urad(c, lev) = sum;
      clrurad(c, lev) = top > 0 ? sumclr : sum;
    }
  }

  //-------------------------------------------------------------------------
  // Fluxes and heating rates; error becomes the largest error code
  KOKKOS_FUNCTION void operator()(Finish, int c, int& error) const {
    error = Kokkos::max(error, ierr(c));
    if (ierr(c) != kOk) return;
    const int i = x.i(c), j = x.j(c), nl = nlayers;
    auto heating = [&](const C1& up, const C1& down, const auto& set) {
      Real below = up(c, 0)*fluxfac - down(c, 0)*fluxfac;
      for (int k = 1; k <= nk; ++k) {
        const Real above = up(c, k)*fluxfac - down(c, k)*fluxfac;
        set(k, heatfac*(below - above)/(pz(c, k - 1) - pz(c, k))/86400.0_r);
        below = above;
      }
    };
    heating(totuflux, totdflux, [&](int k, Real v) { out.lwten(i, j, k) = v; });
    if (out.lwtenc.is_allocated()) heating(totuclfl, totdclfl, [&](int k, Real v) { out.lwtenc(i, j, k) = v; });
    if (x.clear_sky) heating(totuclfl, totdclfl, [&](int k, Real v) { x.lwtenc(c, k) = v; });
    out.lwupt(i, j) = totuflux(c, nl)*fluxfac;
    out.lwuptc(i, j) = totuclfl(c, nl)*fluxfac;
    out.lwdnt(i, j) = totdflux(c, nl)*fluxfac;
    out.lwdntc(i, j) = totdclfl(c, nl)*fluxfac;
    out.lwupb(i, j) = totuflux(c, 0)*fluxfac;
    out.lwupbc(i, j) = totuclfl(c, 0)*fluxfac;
    out.lwdnb(i, j) = totdflux(c, 0)*fluxfac;
    out.lwdnbc(i, j) = totdclfl(c, 0)*fluxfac;
    out.glw(i, j) = out.lwdnb(i, j);
    out.olr(i, j) = out.lwupt(i, j);
    out.lwcf(i, j) = out.lwuptc(i, j) - out.lwupt(i, j);
  }
};

template <int ib>
void run_bands(const Longwave& f) {
  Kokkos::parallel_for("rrtmg_lw_gas", Kokkos::RangePolicy<ExeSpace, Gas<ib>, Kokkos::IndexType<int>>(0, f.x.n), f);
  Kokkos::parallel_for("rrtmg_lw_transfer", Kokkos::RangePolicy<ExeSpace, Transfer<ib>, Kokkos::IndexType<int>>(0, f.x.n), f);
  if constexpr (ib < nbndlw) run_bands<ib + 1>(f);
}

} // namespace lw_impl

int lw_nlayers(int nk, Real p_top) {
  // one layer down to 4 hPa and one above it, at least: with fewer (a top at less than 6 hPa) the Fortran divides by zero
  return std::max((nk + 1) + NINT(p_top*0.01_r/4.0_r) - 1, nk + 2);
}

size_t LongwaveScheme::scratch_bytes(int ncol) const {
  lw_impl::Longwave f;
  f.nk = m_nk;
  f.nlayers = m_nl;
  ColumnPool count(ncol, nullptr);
  f.layout(count);
  return count.bytes();
}

int LongwaveScheme::run(const Columns& x, const Clouds& clouds, char* scratch, int ncol, const LwOutput& out) const {
  lw_impl::Longwave f;
  static_cast<LwTables&>(f) = m_t;
  f.x = x;
  f.cld = clouds;
  f.prof = m_p;
  f.out = out;
  f.nk = m_nk;
  f.nlayers = m_nl;
  f.co2 = m_co2; f.ch4 = m_ch4; f.n2o = m_n2o;
  ColumnPool pool(ncol, scratch);
  f.layout(pool);
  Kokkos::parallel_for("rrtmg_lw_prepare", Kokkos::RangePolicy<ExeSpace, lw_impl::Prepare, Kokkos::IndexType<int>>(0, x.n), f);
  lw_impl::run_bands<1>(f);
  int error = 0;
  Kokkos::parallel_reduce("rrtmg_lw_finish", Kokkos::RangePolicy<ExeSpace, lw_impl::Finish, Kokkos::IndexType<int>>(0, x.n), f,
                          Kokkos::Max<int>(error));
  return error;
}

} // namespace cm1k::rrtmg
