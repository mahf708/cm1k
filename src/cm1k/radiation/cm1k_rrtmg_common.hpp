#ifndef CM1K_RRTMG_COMMON_HPP
#define CM1K_RRTMG_COMMON_HPP

// What the longwave and the shortwave share: the block of input columns, the
// profiles used above the model top, cloud water paths and radii, and the
// random subcolumns of McICA.
//
// Both schemes work on blocks of columns. Arrays are a(c, k) with the column c
// first and k = 1 the lowest layer; interface k is below layer k. Pressures in
// Columns are Pa, inside the schemes hPa.

#include "radiation/cm1k_rrtmg_util.hpp"
#include "share/cm1k_farray.hpp"
#include "share/cm1k_libm.hpp"

namespace cm1k::rrtmg {

// The inputs of RRTMG_LWRAD and RRTMG_SWRAD, with the Fortran's names
struct Columns {
  int n = 0, nk = 0;       // columns, layers of the model
  int first = 0, ni = 0;   // column c is the point (i(c), j(c))
  C1 p8w, t8w;             // pressure [Pa] and temperature [K] at interfaces 1:nk+1
  C1 p3d, t3d, cldfra;     // layers 1:nk
  C1 rho, dz;              // density of dry air [kg/m3] and thickness [m] of layers 1:nk, set if `dry_paths`
  C1 qv, qc, qi, qs;       // [kg/kg]
  C1 effc, effi, effs;     // effective radii of cloud water, ice, snow [m]
  C0 tsk, emiss, albd;     // surface temperature [K], emissivity, albedo
  C0 xland;                // 1 land, 2 water
  C0 coszen;               // cosine of the solar zenith angle
  bool dry_paths = false;  // cloud water paths from the mass of dry air, not of the moist air (Rrtmg::Options)
  // clear-sky heating of layers 1:nk [K/s], set by the schemes if `clear_sky`
  bool clear_sky = false;
  C1 swtenc, lwtenc;
  // Where the random subcolumns start. `by_index`: from the column's number in
  // the whole domain (nx points wide; this rank starts after i0, j0) and the
  // time step, instead of the digits of the pressure
  struct Seeds { bool by_index = false; int i0 = 0, j0 = 0; std::int64_t nx = 0, step = 0; } seeds;

  KOKKOS_INLINE_FUNCTION int i(int c) const { return 1 + (first + c)%ni; }
  KOKKOS_INLINE_FUNCTION int j(int c) const { return 1 + (first + c)/ni; }
  void layout(ColumnPool& pool) {
    for (C1* a : {&p8w, &t8w}) pool.add(*a, 1, nk + 1);
    for (C1* a : {&p3d, &t3d, &cldfra, &qv, &qc, &qi, &qs, &effc, &effi, &effs}) pool.add(*a, 1, nk);
    if (dry_paths) for (C1* a : {&rho, &dz}) pool.add(*a, 1, nk);
    for (C0* a : {&tsk, &emiss, &albd, &xland, &coszen}) pool.add(*a);
    if (clear_sky) for (C1* a : {&swtenc, &lwtenc}) pool.add(*a, 1, nk);
  }
};

// Errors for which the Fortran stops
enum Error { kOk = 0, kPressure, kIceRadius, kSnowRadius, kLiquidRadius, kCloudOptics, kTropopause };
const char* error_message(int e);

// Volume mixing ratios
constexpr Real kCh4 = 1774.e-9_r, kN2o = 319.e-9_r, kO2 = 0.209488_r;
constexpr Real kAmdw = 1.607793_r, kAmdo = 0.603461_r;     // dry air / water vapour, dry air / ozone

// Reference profiles, in device memory
struct Profiles {
  FA<1> retab;                   // ice effective radius against temperature
  FA<1> pprof, tprof, qprof;     // 60 levels of a mean atmosphere [hPa, K, g/kg]
  FA<1> o3wrk, ppwrkh;           // annual-mean ozone in 31 layers and their 32 interfaces, or the caller's in no3
  FA<1> pbg, tbg, qbg;           // sounding the run started from [hPa, K, kg/kg]
  int no3 = 31;                  // layers of o3wrk
  int nbg = 0;                   // its levels; 0: none
  static constexpr int nprof = 60;
  bool no_cfc = false;
  bool rcemip_ozone = false;

  // table interpolation on decreasing pressures, linear in p or log(p)
  KOKKOS_FUNCTION static Real interp(int nt, const FA<1>& ptab, const FA<1>& vtab, Real p, bool uselog) {
    const Real pp = Kokkos::min(Kokkos::max(p, ptab(nt)), ptab(1));
    int klo = 1, khi = nt;
    while (khi - klo > 1) {
      const int kmid = (klo + khi)/2;
      if (ptab(kmid) >= pp) klo = kmid;
      else khi = kmid;
    }
    const int k = klo;
    const Real w = uselog ? libm::log(pp/ptab(k))/libm::log(ptab(k + 1)/ptab(k)) : (pp - ptab(k))/(ptab(k + 1) - ptab(k));
    return vtab(k) + w*(vtab(k + 1) - vtab(k));
  }
  // weight that falls from 1 at the top of the sounding to 0 over 0.7 in log(p)
  KOKKOS_FUNCTION Real relax(Real p) const {
    return Kokkos::min(1.0_r, Kokkos::max(0.0_r, 1.0_r - (libm::log(pbg(nbg)) - libm::log(Kokkos::max(p, 1.0e-6_r)))/0.7_r));
  }
  // water vapour [kg/kg] and temperature of the background at p [hPa], nbg > 0:
  // the sounding, and above it the mean atmosphere joined without a jump
  KOKKOS_FUNCTION Real bg_qv(Real p) const {
    if (p >= pbg(nbg)) return interp(nbg, pbg, qbg, p, true);
    const Real qtab_top = 1.0e-3_r*interp(nprof, pprof, qprof, pbg(nbg), true);
    const Real s = Kokkos::max(qbg(nbg), 1.0e-9_r)/Kokkos::max(qtab_top, 1.0e-9_r);
    return libm::exp(relax(p)*libm::log(s))*1.0e-3_r*interp(nprof, pprof, qprof, p, true);
  }
  KOKKOS_FUNCTION Real bg_temp(Real p) const {
    if (p >= pbg(nbg)) return interp(nbg, pbg, tbg, p, true);
    const Real off = tbg(nbg) - interp(nprof, pprof, tprof, pbg(nbg), false);
    return interp(nprof, pprof, tprof, p, false) + relax(p)*off;
  }
  // mass-weighted means of the background above ptop [hPa]
  KOKKOS_FUNCTION void bg_colmean(Real ptop, Real& qmean, Real& tmean) const {
    const int n = Kokkos::max(int(ptop/2.0_r), 10);
    const Real dp = ptop/Real(n);
    qmean = 0.0_r;
    tmean = 0.0_r;
    for (int k = 1; k <= n; ++k) {
      const Real p = ptop - (Real(k) - 0.5_r)*dp;
      qmean = qmean + bg_qv(p)*dp;
      tmean = tmean + bg_temp(p)*dp;
    }
    qmean = qmean/ptop;
    tmean = tmean/ptop;
  }
  // temperature of the mean atmosphere at p [hPa]
  KOKKOS_FUNCTION Real mean_temp(Real p) const {
    int klev = nprof;
    if (pprof(nprof) < p)
      for (int l = 2; l <= nprof; ++l)
        if (pprof(l) < p) { klev = l - 1; break; }
    const Real t0 = tprof(klev), t1 = klev != nprof ? tprof(klev + 1) : t0;
    const Real wght = klev != nprof ? (p - pprof(klev))/(pprof(klev + 1) - pprof(klev)) : 0.0_r;
    return wght*(t1 - t0) + t0;
  }
  // Mean ozone mass mixing ratio of the layer between p1 > p2 [hPa]: O3DATA, or the volume mixing
  // ratio 3.6478 p^0.83209 exp(-p/11.3515) ppm of RCEMIP (Wing et al. 2018), midpoints of four sublayers
  KOKKOS_FUNCTION Real ozone(Real p1, Real p2) const {
    if (rcemip_ozone) {
      Real sum = 0.0_r;
      for (int n = 0; n < 4; ++n) {
        const Real p = p2 + (Real(n) + 0.5_r)*0.25_r*(p1 - p2);
        sum = sum + libm::pow(p, 0.83209_r)*libm::exp(-p/11.3515_r);
      }
      return 0.25_r*sum*3.6478e-6_r/kAmdo;
    }
    auto above = [](Real p, Real h) { return -(p - h) >= 0.0_r ? 0.0_r : p - h; };
    Real o3 = 0.0_r;
    for (int jj = 1; jj <= no3; ++jj) {
      const Real pb1 = above(p1, ppwrkh(jj)), pb2 = above(p1, ppwrkh(jj + 1));
      const Real pt1 = above(p2, ppwrkh(jj)), pt2 = above(p2, ppwrkh(jj + 1));
      o3 = o3 + (pb2 - pb1 - pt2 + pt1)*o3wrk(jj);
    }
    return o3/(p1 - p2);
  }
};

constexpr Real kAmd = 28.9660_r, kAmw = 18.0160_r;

// In-cloud water paths [g/m2] and effective radii [micron] of layers 1:nk, with
// the radii that the microphysics computes (has_reqc = has_reqi = has_reqs = 1:
// inflg = iceflg = 5, liqflg = 1)
struct Clouds {
  C1 cldf, clwp, ciwp, cswp, reliq, reice, resnow;
  void layout(ColumnPool& pool, int nk) {
    for (C1* a : {&cldf, &clwp, &ciwp, &cswp, &reliq, &reice, &resnow}) pool.add(*a, 1, nk);
  }

  KOKKOS_FUNCTION void prepare(const Columns& x, const Profiles& prof, Real g, int c) const {
    for (int k = 1; k <= x.nk; ++k) {
      const Real cf = x.cldfra(c, k);
      const Real pdel = x.p8w(c, k)*0.01_r - x.p8w(c, k + 1)*0.01_r;
      cldf(c, k) = cf;

      Real rec = Kokkos::max(2.5_r, x.effc(c, k)*1.0e6_r);
      if (rec <= 2.5_r && cf > 0.0_r) {
        if (x.xland(c) - 1.5_r > 0.0_r) rec = 10.5_r;
        else if (x.xland(c) - 1.5_r < 0.0_r) rec = 7.5_r;
      }
      reliq(c, k) = rec;

      Real rei = Kokkos::max(5.0_r, x.effi(c, k)*1.0e6_r);
      if (rei <= 5.0_r && cf > 0.0_r) {
        const Real t = x.t3d(c, k);
        const int idx = Kokkos::min(Kokkos::max(int(t - 179.0_r), 1), 75);
        const Real corr = t - Real(int(t));
        rei = prof.retab(idx)*(1.0_r - corr) + prof.retab(idx + 1)*corr;
        rei = Kokkos::max(rei, 5.0_r);
      }
      reice(c, k) = rei;

      // the snow optics end at 140 micron: larger snow gets 130 and less mass
      Real res = Kokkos::max(10.0_r, x.effs(c, k)*1.0e6_r), factor = 1.0_r;
      if (res > 130.0_r) {
        factor = (130.0_r/res)*(130.0_r/res);
        res = 130.0_r;
      }
      resnow(c, k) = res;

      // q is per kg of dry air; pdel/g is the mass of dry air and vapour
      auto path = [&](Real q) { return x.dry_paths ? q*x.rho(c, k)*x.dz(c, k)*1000.0_r : q*pdel*100.0_r/g*1000.0_r; };
      const Real gicewp = path(Kokkos::max(0.0_r, x.qi(c, k)));
      const Real gliqwp = path(Kokkos::max(0.0_r, x.qc(c, k)));
      const Real gsnowp = path(Kokkos::max(0.0_r, x.qs(c, k))*factor);
      const Real in_cloud = Kokkos::max(0.01_r, cf);
      ciwp(c, k) = gicewp/in_cloud;
      clwp(c, k) = gliqwp/in_cloud;
      cswp(c, k) = gsnowp/in_cloud;
    }
  }
};

// The KISS random number generator (kissvec, irng = 0), on (0, 1)
struct Kiss {
  uint32_t s1, s2, s3, s4;
  // seeds: digits of the four lowest layer pressures [Pa]
  KOKKOS_FUNCTION Kiss(Real p1, Real p2, Real p3, Real p4) {
    auto seed = [](Real p) { return uint32_t(int((p - Real(int(p)))*Real(1000000000))); };
    s1 = seed(p1); s2 = seed(p2); s3 = seed(p3); s4 = seed(p4);
  }
  // Single precision leaves few different digits of a pressure, so some columns
  // share their sequence. Here each column and time step has its own (splitmix64).
  KOKKOS_FUNCTION Kiss(const Columns& x, int c) {
    std::uint64_t h = std::uint64_t(x.seeds.i0 + x.i(c)) + std::uint64_t(x.seeds.nx + 1)*std::uint64_t(x.seeds.j0 + x.j(c));
    auto mix = [&]() {
      h += 0x9E3779B97F4A7C15ull;
      std::uint64_t z = h;
      z = (z ^ (z >> 30))*0xBF58476D1CE4E5B9ull;
      z = (z ^ (z >> 27))*0x94D049BB133111EBull;
      return z ^ (z >> 31);
    };
    h = mix() ^ (std::uint64_t(x.seeds.step)*0xD6E8FEB86659FD93ull);
    const std::uint64_t a = mix(), b = mix();
    s1 = uint32_t(a); s2 = uint32_t(a >> 32) | 1u;       // s2, s3 and s4 must not be 0
    s3 = uint32_t(b) | 1u; s4 = uint32_t(b >> 32) | 1u;
  }
  KOKKOS_FORCEINLINE_FUNCTION Real next() {
    s1 = 69069u*s1 + 1327217885u;
    s2 ^= s2 << 13; s2 ^= s2 >> 17; s2 ^= s2 << 5;
    s3 = 18000u*(s3 & 65535u) + (s3 >> 16);
    s4 = 30903u*(s4 & 65535u) + (s4 >> 16);
    return Real(int(s1 + s2 + (s3 << 16) + s4))*2.328306e-10_r + 0.5_r;
  }
};

// McICA (mcica_subcol_lw/sw, generate_stochastic_clouds): for each of the ng
// g-points a random column that is either clear or overcast in each layer,
// with maximum-random overlap (cldovrlp = 2). Bit ig - 1 of mask(c, :, k) is
// set if layer k is cloudy at g-point ig. The scheme has nl >= nk layers: the
// random sequence runs over all of them, but there is no cloud above nk.
template <int ng>
struct Subcolumns {
  static constexpr int nw = (ng + 31)/32;
  CArr<uint32_t, 2> mask;
  CI0 top;               // highest layer with a cloudy g-point, 0 if none

  void layout(ColumnPool& pool, int nk) { pool.add(mask, 0, nw - 1, 1, nk); pool.add(top); }
  KOKKOS_FORCEINLINE_FUNCTION bool cloudy(int c, int k, int ig) const { return (mask(c, (ig - 1)/32, k) >> ((ig - 1)%32)) & 1u; }
  KOKKOS_FORCEINLINE_FUNCTION bool any(int c, int k) const {
    uint32_t m = 0;
    for (int w = 0; w < nw; ++w) m |= mask(c, w, k);
    return m != 0;
  }

  KOKKOS_FUNCTION void generate(const C1& cldf, int nk, int nl, Kiss kiss, int permuteseed, int c) const {
    const Real cldmin = 1.0e-20_r;
    top(c) = 0;
    bool clear = true;
    for (int k = 1; k <= nk; ++k) {
      for (int w = 0; w < nw; ++w) mask(c, w, k) = 0;
      if (cldf(c, k) >= cldmin) clear = false;
    }
    if (clear) return;
    for (int n = 1; n <= permuteseed; ++n) kiss.next();
    for (int ig = 1; ig <= ng; ++ig) {
      const uint32_t bit = 1u << ((ig - 1)%32);
      Real cdf = 0.0_r, clear_below = 0.0_r;    // random rank, clear fraction of the layer below
      for (int k = 1; k <= nl; ++k) {
        const Real r = kiss.next();
        if (k > nk) continue;
        if (k == 1) cdf = r;
        else if (!(cdf > clear_below)) cdf = r*clear_below;
        const Real cf = cldf(c, k);
        clear_below = 1.0_r - (cf < cldmin ? 0.0_r : cf);
        if (cdf >= clear_below) mask(c, (ig - 1)/32, k) |= bit;
      }
    }
    for (int k = nk; k >= 1; --k)
      if (any(c, k)) { top(c) = k; break; }
  }
};

// An optical property of ice and snow tabulated every 3 micron from 5
// (absice3, extice3, ...)
struct IceIndex {
  int i;
  Real f;
  KOKKOS_FUNCTION explicit IceIndex(Real radius) {
    const Real factor = (radius - 2.0_r)/3.0_r;
    i = int(factor);
    if (i == 46) i = 45;
    f = factor - Real(i);
  }
  KOKKOS_FORCEINLINE_FUNCTION Real operator()(const FA<2>& t, int ib) const { return t(i, ib) + f*(t(i + 1, ib) - t(i, ib)); }
};
// ... of cloud droplets, every micron from 2.5 (absliq1, extliq1, ...)
struct LiquidIndex {
  int i;
  Real f;
  KOKKOS_FUNCTION explicit LiquidIndex(Real radius) {
    i = int(radius - 1.5_r);
    if (i == 0) i = 1;
    if (i == 58) i = 57;
    f = radius - 1.5_r - Real(i);
  }
  KOKKOS_FORCEINLINE_FUNCTION Real operator()(const FA<2>& t, int ib) const { return t(i, ib) + f*(t(i + 1, ib) - t(i, ib)); }
};

} // namespace cm1k::rrtmg

#endif
