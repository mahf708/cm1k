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
// The kernel of one band. Device code takes the sizes from here: ng_of and
// g_offset are host functions.
template <int band> struct Band {
  static constexpr int ng = ng_of(band), first_g = g_offset(band);
};

struct Longwave : LwTables {
  Columns x;
  Clouds cld;
  Subcolumns<ngptlw> sub;
  Profiles prof;
  LwOutput out;
  int nk = 0, nlayers = 0;
  Real co2 = 0;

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
  // one g-point
  C1 atrans, atot, bbugas, bbutot;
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
                  &rat_h2och4, &rat_h2och4_1, &rat_n2oco2, &rat_n2oco2_1, &rat_o3co2, &rat_o3co2_1, &planklay,
                  &atrans, &atot, &bbugas, &bbutot})
      pool.add(*a, 1, nl);
    for (C1* a : {&odcld, &abscld}) pool.add(*a, 1, nk);
    for (C2* a : {&taug, &fracs}) pool.add(*a, 1, nl, 1, mg);
  }

  // Column amounts of CCl4, CFC-11, CFC-12 and CFC-22 (ix = 1..4)
  KOKKOS_FORCEINLINE_FUNCTION Real wx(int c, int ix, int lay) const {
    const Real vmr = ix == 1 ? 0.093e-9_r : ix == 2 ? 0.251e-9_r : ix == 3 ? 0.538e-9_r : 0.169e-9_r;
    return coldry(c, lay)*vmr*1.0e-20_r;
  }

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
    for (int lay = 1; lay <= nlayers; ++lay) {
      Real wkl1 = lay <= kte ? Kokkos::max(Kokkos::max(0.0_r, x.qv(c, lay)), 1.0e-12_r)*kAmdw
                  : prof.nbg > 0 ? prof.bg_qv(pavel(c, lay))*kAmdw : h2o_top;
      Real wkl2 = co2, wkl3 = prof.ozone(pz(c, lay - 1), pz(c, lay))*kAmdo, wkl4 = kN2o, wkl5 = 0.0_r, wkl6 = kCh4, wkl7 = kO2;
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
    if (pm[0] < pm[1]) ierr(c) = kPressure;
    sub.generate(cld.cldf, nk, nlayers, Kiss(pm[0], pm[1], pm[2], pm[3]), 150, c);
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

  // taumol and rtrnmc for band ib: down and up through the column at each
  // g-point with one zenith angle (the diffusivity factor secdiff).
  template <int ib>
  KOKKOS_FUNCTION void operator()(Band<ib>, int c) const {
    if (ierr(c) != kOk) return;
    gas<ib>(c);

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

    for (int ig = 1; ig <= Band<ib>::ng; ++ig) {
      const int igc = Band<ib>::first_g + ig;
      Real radld = 0.0_r, radclrd = 0.0_r;       // downward radiance, all sky and clear sky
      for (int lev = nlayers; lev >= 1; --lev) {
        const Real plfrac = fracs(c, lev, ig);
        const Real blay = planklay(c, lev);
        const Real dplankup = planklev(c, lev) - blay;
        const Real dplankdn = planklev(c, lev - 1) - blay;
        Real odepth = secdiff*taug(c, lev, ig);
        if (odepth < 0.0_r) odepth = 0.0_r;
        Real bbd, atr;
        if (lev <= top && sub.any(c, lev)) {     // some g-point is cloudy in this layer
          const bool cloudy = sub.cloudy(c, lev, igc);
          const Real cldfmc = cloudy ? 1.0_r : 0.0_r, efclfrac = cloudy ? abscld(c, lev) : 0.0_r;
          const Real odc = cloudy ? odcld(c, lev) : 0.0_r;
          Real odtot = odepth + odc, gassrc, bbdtot, ato;
          if (odtot < 0.06_r) {
            atr = odepth - 0.5_r*odepth*odepth;
            const Real odepth_rec = rec_6*odepth;
            gassrc = plfrac*(blay + dplankdn*odepth_rec)*atr;
            ato = odtot - 0.5_r*odtot*odtot;
            const Real odtot_rec = rec_6*odtot;
            bbdtot = plfrac*(blay + dplankdn*odtot_rec);
            bbd = plfrac*(blay + dplankdn*odepth_rec);
            bbugas(c, lev) = plfrac*(blay + dplankup*odepth_rec);
            bbutot(c, lev) = plfrac*(blay + dplankup*odtot_rec);
          } else if (odepth <= 0.06_r) {
            atr = odepth - 0.5_r*odepth*odepth;
            const Real odepth_rec = rec_6*odepth;
            gassrc = plfrac*(blay + dplankdn*odepth_rec)*atr;
            const int ittot = int(tblint*(odtot/(bpade + odtot)) + 0.5_r);
            const Real tfactot = tfn_tbl(ittot);
            bbdtot = plfrac*(blay + tfactot*dplankdn);
            bbd = plfrac*(blay + dplankdn*odepth_rec);
            ato = 1.0_r - exp_tbl(ittot);
            bbugas(c, lev) = plfrac*(blay + dplankup*odepth_rec);
            bbutot(c, lev) = plfrac*(blay + tfactot*dplankup);
          } else {
            const int itgas = int(tblint*(odepth/(bpade + odepth)) + 0.5_r);
            odepth = tau_tbl(itgas);
            atr = 1.0_r - exp_tbl(itgas);
            const Real tfacgas = tfn_tbl(itgas);
            gassrc = atr*plfrac*(blay + tfacgas*dplankdn);
            odtot = odepth + odc;
            const int ittot = int(tblint*(odtot/(bpade + odtot)) + 0.5_r);
            const Real tfactot = tfn_tbl(ittot);
            bbdtot = plfrac*(blay + tfactot*dplankdn);
            bbd = plfrac*(blay + tfacgas*dplankdn);
            ato = 1.0_r - exp_tbl(ittot);
            bbugas(c, lev) = plfrac*(blay + tfacgas*dplankup);
            bbutot(c, lev) = plfrac*(blay + tfactot*dplankup);
          }
          atot(c, lev) = ato;
          radld = radld - radld*(atr + efclfrac*(1.0_r - atr)) + gassrc + cldfmc*(bbdtot*ato - gassrc);
        } else {
          if (odepth <= 0.06_r) {
            atr = odepth - 0.5_r*odepth*odepth;
            odepth = rec_6*odepth;
            bbd = plfrac*(blay + dplankdn*odepth);
            bbugas(c, lev) = plfrac*(blay + dplankup*odepth);
          } else {
            const int itr = int(tblint*(odepth/(bpade + odepth)) + 0.5_r);
            atr = 1.0_r - exp_tbl(itr);
            const Real tausfac = tfn_tbl(itr);
            bbd = plfrac*(blay + tausfac*dplankdn);
            bbugas(c, lev) = plfrac*(blay + tausfac*dplankup);
          }
          radld = radld + (bbd - radld)*atr;
        }
        atrans(c, lev) = atr;
        drad(c, lev - 1) = drad(c, lev - 1) + radld;
        if (lev <= top) {                        // the clear-sky radiance differs below the highest cloud
          radclrd = radclrd + (bbd - radclrd)*atr;
          clrdrad(c, lev - 1) = clrdrad(c, lev - 1) + radclrd;
        } else {
          radclrd = radld;
          clrdrad(c, lev - 1) = drad(c, lev - 1);
        }
      }

      const Real rad0 = fracs(c, 1, ig)*plankbnd;
      const Real reflect = 1.0_r - semiss;
      Real radlu = rad0 + reflect*radld, radclru = rad0 + reflect*radclrd;
      urad(c, 0) = urad(c, 0) + radlu;
      clrurad(c, 0) = clrurad(c, 0) + radclru;
      for (int lev = 1; lev <= nlayers; ++lev) {
        const Real atr = atrans(c, lev);
        if (lev <= top && sub.any(c, lev)) {
          const bool cloudy = sub.cloudy(c, lev, igc);
          const Real cldfmc = cloudy ? 1.0_r : 0.0_r, efclfrac = cloudy ? abscld(c, lev) : 0.0_r;
          const Real gassrc = bbugas(c, lev)*atr;
          radlu = radlu - radlu*(atr + efclfrac*(1.0_r - atr)) + gassrc + cldfmc*(bbutot(c, lev)*atot(c, lev) - gassrc);
        } else {
          radlu = radlu + (bbugas(c, lev) - radlu)*atr;
        }
        urad(c, lev) = urad(c, lev) + radlu;
        if (top > 0) {
          radclru = radclru + (bbugas(c, lev) - radclru)*atr;
          clrurad(c, lev) = clrurad(c, lev) + radclru;
        } else {
          radclru = radlu;
          clrurad(c, lev) = urad(c, lev);
        }
      }
    }

    const Real dw = delwave(ib);
    for (int lev = nlayers; lev >= 0; --lev) {
      totuflux(c, lev) = totuflux(c, lev) + urad(c, lev)*wtdiff*dw;
      totdflux(c, lev) = totdflux(c, lev) + drad(c, lev)*wtdiff*dw;
      totuclfl(c, lev) = totuclfl(c, lev) + clrurad(c, lev)*wtdiff*dw;
      totdclfl(c, lev) = totdclfl(c, lev) + clrdrad(c, lev)*wtdiff*dw;
    }
  }

  //-------------------------------------------------------------------------
  // Fluxes and heating rates; error becomes the largest error code
  KOKKOS_FUNCTION void operator()(Finish, int c, int& error) const {
    error = Kokkos::max(error, ierr(c));
    if (ierr(c) != kOk) return;
    const int i = x.i(c), j = x.j(c), nl = nlayers;
    auto heating = [&](const C1& up, const C1& down, const FArray3& ten) {
      Real below = up(c, 0)*fluxfac - down(c, 0)*fluxfac;
      for (int k = 1; k <= nk; ++k) {
        const Real above = up(c, k)*fluxfac - down(c, k)*fluxfac;
        ten(i, j, k) = heatfac*(below - above)/(pz(c, k - 1) - pz(c, k))/86400.0_r;
        below = above;
      }
    };
    heating(totuflux, totdflux, out.lwten);
    if (out.lwtenc.is_allocated()) heating(totuclfl, totdclfl, out.lwtenc);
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
  Kokkos::parallel_for("rrtmg_lw_band", Kokkos::RangePolicy<ExeSpace, Band<ib>, Kokkos::IndexType<int>>(0, f.x.n), f);
  if constexpr (ib < nbndlw) run_bands<ib + 1>(f);
}

} // namespace lw_impl

int lw_nlayers(int nk, Real p_top) {
  return (nk + 1) + NINT(p_top*0.01_r/4.0_r) - 1;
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
  f.co2 = m_co2;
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
