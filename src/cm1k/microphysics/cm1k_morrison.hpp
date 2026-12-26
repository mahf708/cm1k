#ifndef CM1K_MORRISON_HPP
#define CM1K_MORRISON_HPP

#include "share/cm1k_farray.hpp"

#include <vector>

namespace cm1k { struct Decomp; }

namespace cm1k::morrison {

// Morrison two-moment microphysics (cm1-ucla src/morrison.F: GRAUPEL_INIT,
// MP_GRAUPEL, M2005MICRO_GRAUPEL, GAMMA, satadj2) and the ptype = 5 branch of
// mp_driver.F. Self-contained: needs only FArray. Columns are independent, so
// there is no communication and no halo, except with do_subcloud_homog.
//
// Species, the last index of q (param.F, ptype = 5):
//   qv qc qr qi qs qg nci ncs ncr ncg
//
// GRAUPEL_INIT hard-wires most switches, and only those paths are ported:
// constant droplet number (INUM = 1), ice on (ILIQ = 0), Cooper/Rasmussen ice
// nucleation (INUC = 0), graupel on (IGRAUP = 0). IHAIL, NDCNST and IRAIN
// come from the namelist.
//
// Not ported: efall = 1,
// and the budget diagnostics (qbudget, tdiag, qdiag). None of
// them acts in the BOMEX, RICO, SS11 and LBA set-ups except as output. Radar
// reflectivity is in cm1k_reflectivity.hpp.
constexpr int nqv = 1, nqc = 2, nqr = 3, nqi = 4, nqs = 5, nqg = 6;
constexpr int nnci = 7, nncs = 8, nncr = 9, nncg = 10, numq = 10;

struct Options {
  int ihail = 0;                // 0 graupel, 1 hail
  int irain = 0;                // warm rain: 0 Khairoutdinov-Kogan (2000), 1 Seifert-Beheng (2001)
  Real ndcnst = 250.0_r;        // droplet number, cm-3
  int rain_vent = 1;            // 0: no ventilation in the evaporation of rain (cm1k option)
  int rain_fall = 0;            // fall of rain: 0 Morrison (842*D**0.8), 1 the formula that belongs to irain, 2 Beard (1976) (cm1k option)
  // Tests of how a cloud depends on its droplets (cm1k options)
  Real drop_fall = 1;           // factor on the fall speed of cloud droplets
  Real auto_fac = 1;            // factor on the autoconversion of Khairoutdinov-Kogan
  Real auto_nd = 0;             // the droplet number (cm-3) that autoconversion sees; 0: the actual one. irain = 0 only
  int eqtset = 2;               // 2: conserves mass and energy
  int radopt = 0;               // units of the effective radii: 1 micron, 2 metre
  // The scheme has its own gas constant and heat capacity; mp_driver.F takes pressure and theta from its temperature
  // with those of constants.F, which differ for testcase 4 and 5. Defaults: the same as the scheme's
  Real rd = 287.04_r, cp = 1005.7_r;
  bool lognormal_droplets = false;   // testcase = 5 or drop_law = 1: droplets fall as a lognormal spectrum with sigma_g = 1.5 (Ackerman et al. 2009)
  bool fix_clip_water = false;  // negative condensate refilled from vapour before pdefq (cm1k option, issue 41)
  bool fix_rounding = false;    // cm1k option fix_mp_rounding, driver() with eqtset = 2 only
  // round-off thresholds of cm1.F
#ifdef CM1K_DOUBLE_PRECISION
  Real tsmall = 0.000000000001_r, qsmall = 1.0e-24_r;
#else
  Real tsmall = 0.0001_r, qsmall = 1.0e-14_r;
#endif
  void check() const;           // throws on a value that is not ported
};

// GRAUPEL_INIT's module variables, lower-case Fortran names; cons[n] = CONSn.
struct Params {
  int ihail = 0, irain = 0, rain_fall = 0;
  Real ndcnst = 0;
  Real drop_fall = 1, auto_fac = 1, auto_nd = 0;
  Real ai, ac, as, ar, ag, bi, bc, bs, br, bg;
  Real r, rv, cp, ep_2, cv, cvv, cpv, cpl, cpi, xlv0, xls0, lv1, lv2, ls1, ls2;
  Real tmelt, rhosu, rhow, rhoi, rhosn, rhog, aimm, bimm, ecr, dcs, mi0, mg0;
  Real f1s, f2s, f1r, f2r, g, qsmall, qthr, eii, eci, cpw;
  Real ci, di, cs, ds, cg, dg, rin, mmult;
  Real lammaxi, lammini, lammaxr, lamminr, d_b, lammaxs, lammins, lammaxg, lamming;
  Real cons[42];
  Real dnu[17];                 // dnu[1..16]
  Real fall_c1, fall_c2;        // lognormal_droplets: fall speed fall_c1*(rho*qc)**(2/3)*fall_c2

  static Params init(const Options& o);
};

// Outputs other than the state. Arrays left unallocated are not computed
// (fall speeds, effective radii) or not written.
struct Output {
  FArray2 rain;                               // accumulated surface rain (cm), updated
  FArray2 rain2;                              // the same, for the ground under a moving grid: the caller moves it
  FArray2 prate;                              // surface precipitation rate (kg/m2/s)
  FArray3 vtc, vtr, vti, vts, vtg;            // fall speeds (m/s)
  FArray3 effc, effi, effs;                   // effective radii of cloud, ice, snow
  FArray3 effr, effg, effis;                  // rain, graupel, ice and snow together: radopt = 1 only
};

// do_subcloud_homog: below cloud base every point gets the horizontal mean of the rain evaporation and of its cooling,
// so that showers make no cold pools (Boing et al. 2012). Rain itself evaporates where it falls.
struct SubcloudHomog {
  const Decomp* decomp = nullptr;             // for the horizontal means
  FArray1 zh;                                 // heights of the scalar levels (m)
  bool vapour = true;                         // false (cm1k option homog_vapour = 0): only the cooling is spread, with direct_means
  bool direct_means = false;                  // cm1k option fix_homog_means: the means go straight to theta, the Exner function and vapour; not the Fortran's bits
};

class Morrison {
public:
  // ncol_block: columns handled per kernel launch, which bounds the work
  // space (about 50 reals per grid point of a block). 0: default for the device,
  // at most about 1.5 GB on a GPU.
  Morrison(const Options& o, int ni, int nj, int nk, int ncol_block = 0);

  // mp_driver, ptype = 5: updates th3d, pp3d, q3d and prs (eqtset = 2) or rho
  // (eqtset = 1) on 1:ni, 1:nj, 1:nk. dzq = dz*rmh(k) is the layer depth.
  void driver(Real dt, const FArray1& pi0, const FArray1& th0, const FArray1& dzq, const FArray3& rho,
              const FArray3& prs, const FArray3& pp3d, const FArray3& th3d, const FArray4& q3d,
              const Output& out, const SubcloudHomog* homog = nullptr) const;

  // MP_GRAUPEL: updates the temperature t and q3d. With decomp, homogenizes the rain evaporation of levels 1..kzcb.
  void mp_graupel(Real dt, const FArray1& dzq, const FArray3& rho, const FArray3& prs, const FArray3& t,
                  const FArray4& q3d, const Output& out, const Decomp* decomp = nullptr, int kzcb = 0) const;

  const Params& params() const { return m_p; }
  const Options& options() const { return m_o; }
  size_t work_bytes() const { return m_wk.size() * sizeof(Real); }

  // internal; public because CUDA does not allow a kernel in a private member
  int subcloud_top(const SubcloudHomog& h, const FArray1& pi0, const FArray1& th0, const FArray3& rho, const FArray3& prs,
                   const FArray3& pp3d, const FArray3& th3d, const FArray4& q3d) const;
  // with means, it only takes the local evaporation and cooling back and returns the means (kg/kg/s and K/s per level) for add_means()
  void homogenize(const Decomp& d, int kzcb, Real dt, const FArray4& q3d, bool vapour = true, std::vector<double>* means = nullptr) const;
  void add_means(const std::vector<double>& means, int kzcb, Real dt, bool vapour, const FArray1& pi0, const FArray1& th0, const FArray3& rho,
                 const FArray3& prs, const FArray3& pp3d, const FArray3& th3d, const FArray4& q3d) const;
  template <typename Column> void run(const char* name, Column col) const;

private:
  Options m_o;
  Params m_p;
  int m_ni, m_nj, m_nk, m_njb;
  static void check(int nerr);
  FArray4 hom_space(int kzcb) const;
  mutable FArray4 m_hom;                      // do_subcloud_homog only
  Kokkos::View<int*, Device> m_list;          // which columns are not clear: a flag each, then their numbers
  Kokkos::View<Real***, Device> m_wk;         // (column, variable, level)
};

} // namespace cm1k::morrison

#endif
