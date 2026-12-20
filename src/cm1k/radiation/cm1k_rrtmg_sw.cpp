#include "radiation/cm1k_rrtmg_sw.hpp"

namespace cm1k::rrtmg {

namespace sw_impl {

using namespace sw;

struct Prepare {};
struct Finish {};
struct Night {};

constexpr int kNg[nbndsw] = {ng16, ng17, ng18, ng19, ng20, ng21, ng22, ng23, ng24, ng25, ng26, ng27, ng28, ng29};
constexpr int ng_of(int band) { return kNg[band - jpb1]; }
constexpr int g_offset(int band) {      // g-points of the bands before this one
  int n = 0;
  for (int b = jpb1; b < band; ++b) n += kNg[b - jpb1];
  return n;
}
static_assert(g_offset(jpb2) + ng29 == ngptsw);
// The size of a band. Device code takes the sizes from here: ng_of and
// g_offset are host functions.
template <int band> struct Band {
  static constexpr int ng = ng_of(band), first_g = g_offset(band);
};

// The kernels of a band: optical depths, then radiative transfer
template <int band> struct Gas {};
template <int band> struct Transfer {};
constexpr int kPass = 4;        // g-points that the transfer takes together

// Reflectivity and transmissivity of a layer for direct (ref, tra) and diffuse
// (refd, trad) light
struct Reflect { Real ref, refd, tra, trad; };
// The same for the layers of a pass, (layer, g-point of the pass): the
// transmission dbt of the direct beam and the reflectivities rup and rupd, to
// direct and diffuse light, of everything below the top of the layer
struct TwoStream {
  C2 ref, refd, tra, trad, dbt, rup, rupd;
};

struct Shortwave : SwTables {
  Columns x;
  Clouds cld;
  Subcolumns<ngptsw> sub;
  Profiles prof;
  SwOutput out;
  int nk = 0, nlayers = 0;
  Real co2 = 0, solcon = 0;
  bool full_sun = false, limit_direct = false;                  // Rrtmg::Options

  CI0 ierr;
  // gas state: rrtmg_sw's inatm_sw and setcoef_sw
  CI0 ntrop;                                                    // layers below ~100 hPa (laytrop)
  C1 pz;                                                        // pressure at interfaces 0:nlayers
  CI1 jp, jt, jt1, indself, indfor;                             // layers 1:nlayers, as the following
  C1 colh2o, colco2, colo3, colch4, colo2, colmol, selffac, selffrac, forfac, forfrac, fac00, fac01, fac10, fac11;
  // one band
  C2 ztaug, ztaur;                                              // (layer, g-point of the band)
  C1 zsflxzen;                                                  // (g-point of the band)
  C1 taucmc, taormc, ssacmc, asmcmc;                            // clouds, layers 1:nk
  TwoStream clr, tot;                                           // one pass; tot has layers only where a g-point is cloudy
  // fluxes summed over the bands, interfaces 1:nlayers+1 from the surface
  C1 zbbfu, zbbfd, zbbcu, zbbcd;
  C0 dir, dirc;                                                 // direct beam at the surface

  void layout(ColumnPool& pool) {
    const int nl = nlayers;
    sub.layout(pool, nk);
    for (CI0* a : {&ierr, &ntrop}) pool.add(*a);
    for (C0* a : {&dir, &dirc}) pool.add(*a);
    pool.add(pz, 0, nl);
    for (CI1* a : {&jp, &jt, &jt1, &indself, &indfor}) pool.add(*a, 1, nl);
    for (C1* a : {&colh2o, &colco2, &colo3, &colch4, &colo2, &colmol, &selffac, &selffrac, &forfac, &forfrac, &fac00,
                  &fac01, &fac10, &fac11})
      pool.add(*a, 1, nl);
    for (C2* a : {&ztaug, &ztaur}) pool.add(*a, 1, nl, 1, mg);
    pool.add(zsflxzen, 1, mg);
    for (C1* a : {&taucmc, &taormc, &ssacmc, &asmcmc}) pool.add(*a, 1, nk);
    for (TwoStream* s : {&clr, &tot})
      for (C2* a : {&s->ref, &s->refd, &s->tra, &s->trad, &s->dbt, &s->rup, &s->rupd}) pool.add(*a, 1, nl, 0, kPass - 1);
    for (C1* a : {&zbbfu, &zbbfd, &zbbcu, &zbbcd}) pool.add(*a, 1, nl + 1);
  }

  // The gas state of a layer, read once for all g-points
  struct Layer {
    const int jp, jt, jt1, indself, indfor;
    const Real colh2o, colco2, colo3, colch4, colo2, colmol, selffac, selffrac, forfac, forfrac, fac00, fac01, fac10, fac11;
    KOKKOS_FORCEINLINE_FUNCTION Layer(const Shortwave& f, int c, int k)
      : jp(f.jp(c, k)), jt(f.jt(c, k)), jt1(f.jt1(c, k)), indself(f.indself(c, k)), indfor(f.indfor(c, k)),
        colh2o(f.colh2o(c, k)), colco2(f.colco2(c, k)), colo3(f.colo3(c, k)), colch4(f.colch4(c, k)), colo2(f.colo2(c, k)),
        colmol(f.colmol(c, k)), selffac(f.selffac(c, k)), selffrac(f.selffrac(c, k)), forfac(f.forfac(c, k)),
        forfrac(f.forfrac(c, k)), fac00(f.fac00(c, k)), fac01(f.fac01(c, k)), fac10(f.fac10(c, k)), fac11(f.fac11(c, k)) {}
  };

#include "radiation/cm1k_rrtmg_sw_gas.inc"

  //-------------------------------------------------------------------------
  // The column with its extra layer, the gas amounts and the interpolation in
  // pressure and temperature (RRTMG_SWRAD, inatm_sw, setcoef_sw).
  KOKKOS_FUNCTION void operator()(Prepare, int c) const {
    ierr(c) = kOk;
    if (!(x.coszen(c) > 0.0_r)) return;
    for (int k = 1; k <= nlayers + 1; ++k) {
      zbbfu(c, k) = 0.0_r;
      zbbfd(c, k) = 0.0_r;
      zbbcu(c, k) = 0.0_r;
      zbbcd(c, k) = 0.0_r;
    }
    dir(c) = 0.0_r;
    dirc(c) = 0.0_r;

    const int kte = nk;
    for (int k = 1; k <= nk + 1; ++k) pz(c, k - 1) = x.p8w(c, k)*0.01_r;
    pz(c, nk + 1) = 1.0e-5_r;
    Real h2o_top = Kokkos::max(Kokkos::max(0.0_r, x.qv(c, kte)), 1.0e-12_r)*kAmdw, t_top = x.t8w(c, kte + 1);
    if (prof.nbg > 0) {
      Real qbar, tbar;
      prof.bg_colmean(pz(c, kte), qbar, tbar);
      h2o_top = qbar*kAmdw;
      t_top = tbar;
    }

    const Real stpfac = 296.0_r/1013.0_r;
    int laytrop = 0;
    bool broken = false;
    Real pm[4] = {};
    for (int lay = 1; lay <= nlayers; ++lay) {
      const bool model = lay <= kte;
      const Real p = model ? x.p3d(c, lay)/100.0_r : 0.5_r*pz(c, kte);
      const Real t = model ? x.t3d(c, lay) : t_top;
      if (lay <= 4) pm[lay - 1] = p*1.0e2_r;
      Real wkl1 = model ? Kokkos::max(Kokkos::max(0.0_r, x.qv(c, lay)), 1.0e-12_r)*kAmdw : h2o_top;
      Real wkl3 = prof.ozone(pz(c, lay - 1), pz(c, lay))*kAmdo;
      const Real amm = (1.0_r - wkl1)*kAmd + wkl1*kAmw;
      const Real cold = (pz(c, lay - 1) - pz(c, lay))*1.0e3_r*avogad/(1.0e2_r*grav*amm*(1.0_r + wkl1));
      wkl1 = cold*wkl1;
      wkl3 = cold*wkl3;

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

      auto col = [&](Real w) { const Real a = 1.0e-20_r*w; return a == 0.0_r ? 1.0e-32_r*cold : a; };
      colh2o(c, lay) = 1.0e-20_r*wkl1;
      colco2(c, lay) = col(cold*co2);
      colo3(c, lay) = 1.0e-20_r*wkl3;
      colch4(c, lay) = col(cold*kCh4);
      colo2(c, lay) = col(cold*kO2);
      colmol(c, lay) = 1.0e-20_r*cold + colh2o(c, lay);

      forfac(c, lay) = scalefac/(1.0_r + water);
      if (plog > 4.56_r) {
        // the gas tables are chosen by the number of these layers: they must be the lowest ones
        if (laytrop != lay - 1) broken = true;
        laytrop = laytrop + 1;
        Real factor = (332.0_r - t)/36.0_r;
        const int ifor = Kokkos::min(2, Kokkos::max(1, int(factor)));
        indfor(c, lay) = ifor;
        forfrac(c, lay) = factor - Real(ifor);
        selffac(c, lay) = water*forfac(c, lay);
        factor = (t - 188.0_r)/7.2_r;
        const int is = Kokkos::min(9, Kokkos::max(1, int(factor) - 7));
        indself(c, lay) = is;
        selffrac(c, lay) = factor - Real(is + 7);
      } else {
        indfor(c, lay) = 3;
        forfrac(c, lay) = (t - 188.0_r)/36.0_r - 1.0_r;
        selffac(c, lay) = 0.0_r;
        selffrac(c, lay) = 0.0_r;
        indself(c, lay) = 0;
      }
      const Real compfp = 1.0_r - fp;
      fac10(c, lay) = compfp*ft;
      fac00(c, lay) = compfp*(1.0_r - ft);
      fac11(c, lay) = fp*ft1;
      fac01(c, lay) = fp*(1.0_r - ft1);
    }
    ntrop(c) = laytrop;

    if (broken) ierr(c) = kTropopause;
    if (pm[0] < pm[1]) ierr(c) = kPressure;
    sub.generate(cld.cldf, nk, nlayers, x.seeds.by_index ? Kiss(x, c) : Kiss(pm[0], pm[1], pm[2], pm[3]), 1, c);
  }

  //-------------------------------------------------------------------------
  // Optical depth and scattering of a water path of one kind of particle, with
  // the forward-scattered fraction forw taken out (delta scaling)
  struct Optics {
    Real taorig = 0.0_r, tau = 0.0_r, scat = 0.0_r;
    KOKKOS_FUNCTION void set(Real path, Real ext, Real ssa, Real forw) {
      taorig = path*ext;
      const Real ssas = ssa*(1.0_r - forw)/(1.0_r - forw*ssa);
      tau = (1.0_r - forw*ssa)*taorig;
      scat = ssas*tau;
    }
  };
  KOKKOS_FORCEINLINE_FUNCTION static bool physical(Real ext, Real ssa, Real asy) {
    return !(ext < 0.0_r || ssa > 1.0_r || ssa < 0.0_r || asy > 1.0_r || asy < 0.0_r);
  }

  // cldprmc_sw: optical properties of the clouds of layer k in a band
  KOKKOS_FUNCTION void cloud_optics(int c, int k, int ib) const {
    taucmc(c, k) = 0.0_r;
    taormc(c, k) = 0.0_r;
    ssacmc(c, k) = 1.0_r;
    asmcmc(c, k) = 0.0_r;
    const Real ciwp = cld.ciwp(c, k), clwp = cld.clwp(c, k), cswp = cld.cswp(c, k);
    if (!(ciwp + clwp + cswp >= 1.0e-20_r)) return;
    Real gice = 0.0_r, forwice = 0.0_r, gsno = 0.0_r, forwsno = 0.0_r, gliq = 0.0_r, forwliq = 0.0_r;
    Optics ice, snow, liquid;

    auto frozen = [&](Real radius, Real path, int radius_error, Optics& o, Real& asy, Real& forw) {
      if (radius < 5.0_r || radius > 140.0_r) { ierr(c) = radius_error; return false; }
      const IceIndex at(radius);
      const Real ext = at(extice3, ib), ssa = at(ssaice3, ib), fdelta = at(fdlice3, ib);
      asy = at(asyice3, ib);
      if (fdelta < 0.0_r || fdelta > 1.0_r || !physical(ext, ssa, asy)) { ierr(c) = kCloudOptics; return false; }
      forw = fdelta + 0.5_r/ssa;
      if (forw > asy) forw = asy;
      o.set(path, ext, ssa, forw);
      return true;
    };
    if (ciwp + cswp != 0.0_r && !frozen(cld.reice(c, k), ciwp, kIceRadius, ice, gice, forwice)) return;
    if (cswp > 0.0_r && !frozen(cld.resnow(c, k), cswp, kSnowRadius, snow, gsno, forwsno)) return;
    if (clwp != 0.0_r) {
      const Real radius = cld.reliq(c, k);
      if (radius < 1.5_r || radius > 60.0_r) { ierr(c) = kLiquidRadius; return; }
      const LiquidIndex at(radius);
      const Real ext = at(extliq1, ib);
      Real ssa = at(ssaliq1, ib);
      if (at.f < 0.0_r && ssa > 1.0_r) ssa = ssaliq1(at.i, ib);
      gliq = at(asyliq1, ib);
      forwliq = gliq*gliq;
      if (!physical(ext, ssa, gliq)) { ierr(c) = kCloudOptics; return; }
      liquid.set(clwp, ext, ssa, forwliq);
    }

    const Real tiny = 1.0e-20_r;
    const Real scatliq = liquid.scat;
    const Real scatice = ice.scat == 0.0_r ? tiny : ice.scat;
    const Real scatsno = snow.scat == 0.0_r ? tiny : snow.scat;
    taormc(c, k) = liquid.taorig + ice.taorig + snow.taorig;
    Real tau = liquid.tau + ice.tau + snow.tau;
    if (tau == 0.0_r) tau = tiny;
    taucmc(c, k) = tau;
    ssacmc(c, k) = (scatliq + scatice + scatsno)/tau;
    asmcmc(c, k) = (1.0_r/(scatliq + scatice + scatsno))*(scatliq*(gliq - forwliq)/(1.0_r - forwliq)
                   + scatice*((gice - forwice)/(1.0_r - forwice)) + scatsno*((gsno - forwsno)/(1.0_r - forwsno)));
  }

  // exp(-od), tabulated
  KOKKOS_FORCEINLINE_FUNCTION Real transmission(Real od) const {
    if (od <= od_lo) return 1.0_r - od + 0.5_r*od*od;
    return exp_tbl(int(tblint*(od/(bpade + od)) + 0.5_r));
  }

  // reftra_sw (kmodts = 2, Zdunkowski's two-stream approximation) for a layer
  // of optical depth tau, single-scattering albedo w and asymmetry zg
  KOKKOS_FORCEINLINE_FUNCTION Reflect reftra(Real zg, Real mu, Real tau, Real w) const {
    constexpr Real eps = 1.0e-08_r, zwcrit = 0.9999995_r;
    const Real zg3 = 3.0_r*zg;
    const Real zgamma1 = (8.0_r - w*(5.0_r + zg3))*0.25_r;
    const Real zgamma2 = 3.0_r*(w*(1.0_r - zg))*0.25_r;
    const Real zgamma3 = (2.0_r - zg3*mu)*0.25_r;
    const Real zgamma4 = 1.0_r - zgamma3;
    Real zwo = 0.0_r, denom = 1.0_r;
    if (zg != 1.0_r) denom = (1.0_r - (1.0_r - w)*((zg/(1.0_r - zg))*(zg/(1.0_r - zg))));
    if (w > 0.0_r && denom != 0.0_r) zwo = w/denom;
    if (zwo >= zwcrit) {                         // conservative scattering
      const Real za = zgamma1*mu;
      const Real za1 = za - zgamma3;
      const Real zgt = zgamma1*tau;
      const Real ze2 = transmission(Kokkos::min(tau/mu, 500.0_r));
      const Real ref = (zgt - za1*(1.0_r - ze2))/(1.0_r + zgt), refd = zgt/(1.0_r + zgt);
      if (ze2 == 1.0_r) return {0.0_r, 0.0_r, 1.0_r, 1.0_r};
      return {ref, refd, 1.0_r - ref, 1.0_r - refd};
    }
    const Real za1 = zgamma1*zgamma4 + zgamma2*zgamma3;
    const Real za2 = zgamma1*zgamma3 + zgamma2*zgamma4;
    const Real zrk = Kokkos::sqrt((zgamma1*zgamma1) - (zgamma2*zgamma2));
    const Real zrp = zrk*mu;
    const Real zrp1 = 1.0_r + zrp;
    const Real zrm1 = 1.0_r - zrp;
    const Real zrk2 = 2.0_r*zrk;
    const Real zrpp = 1.0_r - zrp*zrp;
    const Real zrkg = zrk + zgamma1;
    const Real zr1 = zrm1*(za2 + zrk*zgamma3);
    const Real zr2 = zrp1*(za2 - zrk*zgamma3);
    const Real zr3 = zrk2*(zgamma3 - za2*mu);
    const Real zr4 = zrpp*zrkg;
    const Real zr5 = zrpp*(zrk - zgamma1);
    const Real zt1 = zrp1*(za1 + zrk*zgamma4);
    const Real zt2 = zrm1*(za1 - zrk*zgamma4);
    const Real zt3 = zrk2*(zgamma4 + za1*mu);
    const Real zbeta = (zgamma1 - zrk)/zrkg;
    const Real zem1 = transmission(Kokkos::min(zrk*tau, 500.0_r)), zep1 = 1.0_r/zem1;
    const Real zem2 = transmission(Kokkos::min(tau/mu, 500.0_r)), zep2 = 1.0_r/zem2;
    const Real zdenr = zr4*zep1 + zr5*zem1;
    Reflect s;
    if (zdenr >= -eps && zdenr <= eps) {
      s.ref = eps;
      s.tra = zem2;
    } else {
      s.ref = w*(zr1*zep1 - zr2*zem1 - zr3*zem2)/zdenr;
      s.tra = zem2 - zem2*w*(zt1*zep1 - zt2*zem1 - zt3*zep2)/zdenr;
    }
    const Real zemm = zem1*zem1;
    const Real zdend = 1.0_r/((1.0_r - zbeta*zemm)*zrkg);
    s.refd = zgamma2*(1.0_r - zemm)*zdend;
    s.trad = zrk2*zem1*zdend;
    return s;
  }

  // vrtqdr_sw, first part: layer k = (c, lay, m) with reflectivities rup and
  // rupd below it; they become those of its top
  KOKKOS_FORCEINLINE_FUNCTION static void add_above(const TwoStream& s, int c, int lay, int m, const Reflect& a, Real dbt, Real& rup,
                                                    Real& rupd) {
    const Real reflect = 1.0_r/(1.0_r - rupd*a.refd);
    rup = a.ref + (a.trad*((a.tra - dbt)*rupd + dbt*rup))*reflect;
    rupd = a.refd + a.trad*a.trad*rupd*reflect;
    s.rup(c, lay, m) = rup;
    s.rupd(c, lay, m) = rupd;
  }

  // vrtqdr_sw, second part: the light that comes down to an interface, the
  // fluxes there per unit of incoming flux, and the step through a layer
  struct Down {
    Real tdbt = 1.0_r, tdn = 1.0_r, rdnd = 0.0_r;
    KOKKOS_FORCEINLINE_FUNCTION void fluxes(Real rup, Real rupd, Real& up, Real& down) const {
      const Real reflect = 1.0_r/(1.0_r - rdnd*rupd);
      up = (tdbt*rup + (tdn - tdbt)*rupd)*reflect;
      down = tdbt + (tdn - tdbt + tdbt*rup*rdnd)*reflect;
    }
    KOKKOS_FORCEINLINE_FUNCTION void through(const Reflect& a, Real dbt) {
      const Real reflect = 1.0_r/(1.0_r - a.refd*rdnd);
      tdn = tdbt*a.tra + (a.trad*((tdn - tdbt) + tdbt*a.ref*rdnd))*reflect;
      rdnd = a.refd + a.trad*a.trad*rdnd*reflect;
      tdbt = dbt*tdbt;
    }
  };

  KOKKOS_FORCEINLINE_FUNCTION static void store(const TwoStream& s, int c, int lay, int m, const Reflect& a, Real dbt) {
    s.ref(c, lay, m) = a.ref;
    s.refd(c, lay, m) = a.refd;
    s.tra(c, lay, m) = a.tra;
    s.trad(c, lay, m) = a.trad;
    s.dbt(c, lay, m) = dbt;
  }
  KOKKOS_FORCEINLINE_FUNCTION static Reflect load(const TwoStream& s, int c, int lay, int m) {
    return {s.ref(c, lay, m), s.refd(c, lay, m), s.tra(c, lay, m), s.trad(c, lay, m)};
  }

  template <int ib>
  KOKKOS_FORCEINLINE_FUNCTION void gas(int c) const {
    if constexpr (ib == 16) taumol16(c);
    else if constexpr (ib == 17) taumol17(c);
    else if constexpr (ib == 18) taumol18(c);
    else if constexpr (ib == 19) taumol19(c);
    else if constexpr (ib == 20) taumol20(c);
    else if constexpr (ib == 21) taumol21(c);
    else if constexpr (ib == 22) taumol22(c);
    else if constexpr (ib == 23) taumol23(c);
    else if constexpr (ib == 24) taumol24(c);
    else if constexpr (ib == 25) taumol25(c);
    else if constexpr (ib == 26) taumol26(c);
    else if constexpr (ib == 27) taumol27(c);
    else if constexpr (ib == 28) taumol28(c);
    else taumol29(c);
  }

  // taumol_sw for band ib: ztaug, ztaur and zsflxzen at its g-points
  template <int ib>
  KOKKOS_FUNCTION void operator()(Gas<ib>, int c) const {
    if (!(x.coszen(c) > 0.0_r) || ierr(c) != kOk) return;
    for (int ig = 1; ig <= Band<ib>::ng; ++ig) zsflxzen(c, ig) = 0.0_r;
    gas<ib>(c);
  }

  // spcvmc_sw for band ib. Without aerosol the clear-sky asymmetry is zero, and
  // a layer is either clear or overcast at a g-point, so the Fortran's blends
  // of the two become a choice. A pass takes kPass g-points together, which
  // adds the fluxes to the sums in the Fortran's order.
  template <int ib>
  KOKKOS_FUNCTION void operator()(Transfer<ib>, int c) const {
    if (!(x.coszen(c) > 0.0_r) || ierr(c) != kOk) return;
    const int top = sub.top(c);
    for (int k = 1; k <= top; ++k)
      if (sub.any(c, k)) cloud_optics(c, k, ib);
    if (ierr(c) != kOk) return;
    constexpr int ng = Band<ib>::ng;
    for (int first = 1; first <= ng; first += kPass)
      transfer<ng%kPass == 0>(c, Band<ib>::first_g, first, ng - first < kPass ? ng - first + 1 : kPass, top);
  }

  // The n g-points from ig = first: up through the column for the reflectivities,
  // down for the fluxes
  template <bool full>
  KOKKOS_FORCEINLINE_FUNCTION void transfer(int c, int first_g, int first, int n, int top) const {
    const int np = full ? kPass : n, klev = nlayers;
    const Real mu = Kokkos::max(x.coszen(c), 1.0e-10_r), albedo = x.albd(c);
    const Real adjflux = 1.0_r*(solcon/rrsw_scon);

    Real rupc[kPass], rupdc[kPass], rup[kPass], rupd[kPass];
    for (int m = 0; m < np; ++m) rupc[m] = rupdc[m] = rup[m] = rupd[m] = albedo;
    for (int lay = 1; lay <= klev; ++lay) {
      const bool overcast = lay <= top && sub.any(c, lay);
      for (int m = 0; m < np; ++m) {
        const int ig = first + m;
        const Real taur = ztaur(c, lay, ig);
        const Real tauc = taur + ztaug(c, lay, ig);
        const Real omc = taur/tauc;
        const Reflect a = reftra(0.0_r, mu, tauc, omc);
        const Real dbtc = transmission(tauc/mu);
        store(clr, c, lay, m, a, dbtc);
        add_above(clr, c, lay, m, a, dbtc, rupc[m], rupdc[m]);
        if (top == 0) continue;
        if (overcast && sub.cloudy(c, lay, first_g + ig)) {
          const Real tau = taucmc(c, lay), ssa = ssacmc(c, lay);
          const Real tauo = tauc + tau;
          Real omo = tauc*omc + tau*ssa;
          const Real gco = (tau*ssa*asmcmc(c, lay) + 0.0_r)/omo;
          omo = omo/tauo;
          const Reflect b = reftra(gco, mu, tauo, omo);
          const Real dbt = transmission(tauo/mu);
          store(tot, c, lay, m, b, dbt);
          add_above(tot, c, lay, m, b, dbt, rup[m], rupd[m]);
        } else {
          add_above(tot, c, lay, m, a, dbtc, rup[m], rupd[m]);
        }
      }
    }

    Down clear[kPass], all[kPass];
    Real beam[kPass], incoming[kPass];           // beam: the direct beam, not delta-scaled
    for (int m = 0; m < np; ++m) {
      beam[m] = 1.0_r;
      incoming[m] = adjflux*zsflxzen(c, first + m)*mu;
    }
    for (int lay = klev; lay >= 0; --lay) {      // the interface above layer lay, then the layer
      const bool overcast = lay > 0 && lay <= top && sub.any(c, lay);
      Real fcu = zbbcu(c, lay + 1), fcd = zbbcd(c, lay + 1);
      Real fu = top > 0 ? zbbfu(c, lay + 1) : 0.0_r, fd = top > 0 ? zbbfd(c, lay + 1) : 0.0_r;
      for (int m = 0; m < np; ++m) {
        Real up, down;
        clear[m].fluxes(lay > 0 ? clr.rup(c, lay, m) : albedo, lay > 0 ? clr.rupd(c, lay, m) : albedo, up, down);
        fcu = fcu + incoming[m]*up;
        fcd = fcd + incoming[m]*down;
        if (top > 0) {
          all[m].fluxes(lay > 0 ? tot.rup(c, lay, m) : albedo, lay > 0 ? tot.rupd(c, lay, m) : albedo, up, down);
          fu = fu + incoming[m]*up;
          fd = fd + incoming[m]*down;
        }
        if (lay == 0) continue;
        const int ig = first + m;
        const Reflect a = load(clr, c, lay, m);
        const Real dbtc = clr.dbt(c, lay, m);
        clear[m].through(a, dbtc);
        if (top == 0) continue;
        if (overcast && sub.cloudy(c, lay, first_g + ig)) {
          beam[m] = transmission((ztaur(c, lay, ig) + ztaug(c, lay, ig) + taormc(c, lay))/mu)*beam[m];
          all[m].through(load(tot, c, lay, m), tot.dbt(c, lay, m));
        } else {
          beam[m] = dbtc*beam[m];
          all[m].through(a, dbtc);
        }
      }
      zbbcu(c, lay + 1) = fcu;
      zbbcd(c, lay + 1) = fcd;
      zbbfu(c, lay + 1) = top > 0 ? fu : fcu;
      zbbfd(c, lay + 1) = top > 0 ? fd : fcd;
    }
    for (int m = 0; m < np; ++m) {
      dir(c) = dir(c) + incoming[m]*(top > 0 ? beam[m] : clear[m].tdbt);
      dirc(c) = dirc(c) + incoming[m]*clear[m].tdbt;
    }
  }

  //-------------------------------------------------------------------------
  KOKKOS_FUNCTION void zero(int c) const {
    const int i = x.i(c), j = x.j(c);
    for (int k = 1; k <= nk; ++k) {
      out.swten(i, j, k) = 0.0_r;
      if (out.swtenc.is_allocated()) out.swtenc(i, j, k) = 0.0_r;
      if (x.clear_sky) x.swtenc(c, k) = 0.0_r;
    }
    for (const FArray2* a : {&out.swupt, &out.swuptc, &out.swdnt, &out.swdntc, &out.swupb, &out.swupbc, &out.swdnb,
                             &out.swdnbc, &out.gsw, &out.swcf, &out.swddir, &out.swddni, &out.swddif, &out.swdownc,
                             &out.swddnic, &out.swddirc})
      (*a)(i, j) = 0.0_r;
  }
  KOKKOS_FUNCTION void operator()(Night, int c) const { zero(c); }

  // Fluxes and heating rates; error becomes the largest error code
  KOKKOS_FUNCTION void operator()(Finish, int c, int& error) const {
    error = Kokkos::max(error, ierr(c));
    if (!(x.coszen(c) > 0.0_r)) { zero(c); return; }
    if (ierr(c) != kOk) return;
    const int i = x.i(c), j = x.j(c), nt = nlayers + 1;
    auto heating = [&](const C1& up, const C1& down, const auto& set) {
      for (int k = 1; k <= nk; ++k) {
        const Real zdpgcp = heatfac/(pz(c, k - 1) - pz(c, k));
        set(k, ((down(c, k + 1) - up(c, k + 1)) - (down(c, k) - up(c, k)))*zdpgcp/86400.0_r);
      }
    };
    heating(zbbfu, zbbfd, [&](int k, Real v) { out.swten(i, j, k) = v; });
    if (out.swtenc.is_allocated()) heating(zbbcu, zbbcd, [&](int k, Real v) { out.swtenc(i, j, k) = v; });
    if (x.clear_sky) heating(zbbcu, zbbcd, [&](int k, Real v) { x.swtenc(c, k) = v; });
    // With the sun at the horizon CM1 divides by almost 0. The path through the
    // curved atmosphere is at most about 40 times the vertical one.
    const Real cosz = limit_direct ? Kokkos::max(x.coszen(c), 0.025_r) : x.coszen(c);
    out.swupt(i, j) = zbbfu(c, nt);
    out.swuptc(i, j) = zbbcu(c, nt);
    out.swdnt(i, j) = zbbfd(c, nt);
    out.swdntc(i, j) = zbbcd(c, nt);
    out.swupb(i, j) = zbbfu(c, 1);
    out.swupbc(i, j) = zbbcu(c, 1);
    out.swdnb(i, j) = zbbfd(c, 1);
    out.swdnbc(i, j) = zbbcd(c, 1);
    out.gsw(i, j) = zbbfd(c, 1) - zbbfu(c, 1);
    out.swcf(i, j) = (zbbfd(c, nt) - zbbfu(c, nt)) - (zbbcd(c, nt) - zbbcu(c, nt));
    out.swddir(i, j) = dir(c);
    out.swddni(i, j) = dir(c)/cosz;
    out.swddif(i, j) = zbbfd(c, 1) - dir(c);
    out.swdownc(i, j) = zbbcd(c, 1);
    out.swddirc(i, j) = dirc(c);
    out.swddnic(i, j) = dirc(c)/cosz;
  }
};

template <int ib>
void run_bands(const Shortwave& f) {
  Kokkos::parallel_for("rrtmg_sw_gas", Kokkos::RangePolicy<ExeSpace, Gas<ib>, Kokkos::IndexType<int>>(0, f.x.n), f);
  Kokkos::parallel_for("rrtmg_sw_transfer", Kokkos::RangePolicy<ExeSpace, Transfer<ib>, Kokkos::IndexType<int>>(0, f.x.n), f);
  if constexpr (ib < jpb2) run_bands<ib + 1>(f);
}

} // namespace sw_impl

size_t ShortwaveScheme::scratch_bytes(int ncol) const {
  sw_impl::Shortwave f;
  f.nk = m_nk;
  f.nlayers = m_nk + 1;
  ColumnPool count(ncol, nullptr);
  f.layout(count);
  return count.bytes();
}

int ShortwaveScheme::run(const Columns& x, const Clouds& clouds, Real solcon, char* scratch, int ncol, const SwOutput& out) const {
  sw_impl::Shortwave f;
  static_cast<SwTables&>(f) = m_t;
  f.x = x;
  f.cld = clouds;
  f.prof = m_p;
  f.out = out;
  f.nk = m_nk;
  f.nlayers = m_nk + 1;
  f.co2 = m_co2;
  f.full_sun = m_full_sun;
  f.limit_direct = m_limit_direct;
  f.solcon = solcon;
  const auto coszen = x.coszen;
  Real highest = 0.0_r;
  Kokkos::parallel_reduce("rrtmg_sw_sun", Kokkos::RangePolicy<ExeSpace, Kokkos::IndexType<int>>(0, x.n),
                          KOKKOS_LAMBDA(int c, Real& m) { m = Kokkos::max(m, coszen(c)); }, Kokkos::Max<Real>(highest));
  ColumnPool pool(ncol, scratch);
  f.layout(pool);
  if (!(highest > 0.0_r)) {
    Kokkos::parallel_for("rrtmg_sw_night", Kokkos::RangePolicy<ExeSpace, sw_impl::Night, Kokkos::IndexType<int>>(0, x.n), f);
    return kOk;
  }
  Kokkos::parallel_for("rrtmg_sw_prepare", Kokkos::RangePolicy<ExeSpace, sw_impl::Prepare, Kokkos::IndexType<int>>(0, x.n), f);
  sw_impl::run_bands<sw::jpb1>(f);
  int error = 0;
  Kokkos::parallel_reduce("rrtmg_sw_finish", Kokkos::RangePolicy<ExeSpace, sw_impl::Finish, Kokkos::IndexType<int>>(0, x.n), f,
                          Kokkos::Max<int>(error));
  return error;
}

} // namespace cm1k::rrtmg
