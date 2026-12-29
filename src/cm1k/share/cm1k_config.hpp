#ifndef CM1K_CONFIG_HPP
#define CM1K_CONFIG_HPP

#include "cm1k_comm.hpp"
#include "cm1k_namelist.hpp"
#include "cm1k_profile_file.hpp"
#include "cm1k_sounding.hpp"

#include <algorithm>
#include <memory>
#include <string>
#include <vector>

namespace cm1k {

// Run options that more than one component needs, named as in the namelist.
// from_namelist throws on any value that is not ported, so a run never
// silently uses a different scheme.
struct Config {
  int nx = 0, ny = 0, nz = 0;
  int nodex = 0;                 // ranks along x; 0: CM1's choice (Decomp::layout). Not a variable of CM1
  Real dx = 0, dy = 0, dz = 0, dtl = 0;
  // driver/cm1k_time_control.hpp. Intervals in s; 0 or less: never (CM1: every step, for tapfrq, statfrq and diagfrq). diagfrq is 0 without dodomaindiag.
  int adapt_dt = 0;
  int psolver = 3;          // acoustic steps: 2 explicit, 3 implicit in the vertical (dynamics/cm1k_sound.hpp)
  int idiss = 0;            // 1: dissipated sub-grid TKE heats the air
  double tapfrq = 0, rstfrq = 0, statfrq = 0, diagfrq = 0;
  double hifrqfrq = 0;   // s: files with 2-d fields, slabs and planes (cm1out_hf_*); 0: none, also if longer than the run
  double maps_frq = 0;   // &cm1k, s: files with the 2-d fields alone; does not change the time step. 0: none
  Real timax = 0, run_time = -999;   // end of the run (s): timax, or run_time after the start of this leg if > 0
  double end_time(double start) const { return run_time > 0 ? start+double(run_time) : double(timax); }
  Real viscosity = 0, pr_num = 1;
  int cm1setup = 1, testcase = 0, sgsmodel = 1 /* 0 none, 1 TKE, 2 Smagorinsky */, ptype = 0, radopt = 0;
  int imove = 0;            // 1: the grid moves with (umove, vmove)
  int output_rain = 0;      // 1 with imove = 1: a second rain total that stays with the ground
  // irdamp: Rayleigh damping toward 1 the base state, 2 the domain means (always with do_lsnudge_tv, as param.F)
  int apmasscon = 1, irdamp = 0, icor = 0, lspgrad = 0, bbc = 1, tbc = 1;
  int advwenos = 2, advwenov = 2;
  int advords = 5, advordv = 5;   // hadvordrs = vadvordrs, hadvordrv = vadvordrv: 5, or 4 or 6 (centred, no WENO)
  bool weno_rain = false;         // &cm1k: mass and number of rain as with hadvordrs = 5 and advwenos = 2, whatever the other scalars have
  Real fcor = 0, kdiv = 0, alph = 0, rdalpha = 0, zd = 0, umove = 0, vmove = 0;

  // Output that needs memory or work in every step
  std::vector<std::string> swaths;    // running extremes: "sws" if output_sws = 1, ... (driver/cm1k_swaths.hpp)
  bool fallvel = false;               // output_fallvel = 1: keep the fall speeds of the microphysics

  // Not variables of CM1: namelist group &cm1k, all off by default
  bool budgets = false;               // driver/cm1k_budget.hpp; changes no results
  // Shear production of sub-grid TKE. 0: stress times strain rate where the stresses are, then averaged
  // (r21.0, cm1-ucla); 1: viscosity at the w level times averaged squared strain (CM1 to r19, and from r21.1)
  int tke_shear = 0;
  // Smagorinsky scheme as in UCLA-LES (Matheou et al. 2011: 0.23 and 1): its coefficient, 0: CM1's 0.178;
  // 1: length scale reduced near the ground, 1/(Cs l)^2 = 1/(Cs Delta)^2+1/(karman z)^2
  Real smag_cs = 0;
  int smag_wall = 0;
  // Morrison: fall of rain. 0: 842*D**0.8 (CM1); 1: the formula that belongs to irain; 2: Beard (1976)
  int rain_fall = 0;
  int rain_vent = 1;                  // 0: rain evaporates by diffusion alone, without the ventilation of falling drops
  // Morrison, tests of how a cloud depends on its droplets: factor on their fall speed; 1: they fall as a lognormal spectrum
  // (always so with testcase = 5); factor on autoconversion; the droplet number it sees (cm-3, 0: the actual one)
  Real drop_fall = 1;
  int drop_law = 0;
  Real auto_fac = 1, auto_nd = 0;
  Real ft_qt_fac = 1;                 // isnd = 15: factor on the total water above the inversion at the start
  // S, with adapt_dt = 1: the step keeps max(sqrt(Cx^2+Cy^2+Cz^2), (|Cx|+|Cy|+|Cz|)/S) at 1. The default follows the order of advection (cfl_sum_limits in the .cpp), as in cm1-ucla
  // since b72a59e (cm1-ucla issue 10). 0: the rule before that, the first term alone, which allows a sum of 1.73
  Real cfl_sum = 0;
  Real cfl_sum_unstable = 1.435_r;    // the scheme is unstable above this sum; a fixed step gets a warning
  bool fix_first_dt = false;          // on by default with adapt_dt = 1: the first adaptive step, and every one without a sub-grid scheme, does not see `viscosity` (cm1-ucla b3d799c); 0: it does, as in r21.0
  // corrections of CM1's formulas (docs/reports/04_turbulence_surface.md)
  bool fix_wdiff = false;             // vertical diffusion of w with the vertical viscosity (tconfig = 2)
  bool fix_free_slip = true;          // no stress at a free-slip boundary (cm1-ucla 1915afa); 0: that of the level next to it
  bool fix_clip_water = false;        // Morrison: negative condensate is refilled from the vapour of its point, energy kept (issue 41); on by default with ptype = 5 (cm1-ucla c07c3ce)
  bool fix_mp_rounding = false;       // the microphysics returns temperature, pressure and theta without the loss of single precision (docs/reports/02_morrison.md)
  bool fix_water_mass = false;        // the water that the dynamics makes is taken out of the vapour (report 18); CM1 lets it in
  int fix_top_subsidence = 0;         // 1: large-scale subsidence brings the start profile in at the top; CM1 has no inflow there, and differences at the top grow. 2: the targets of lsnudge_tv.dat come in. Default: 1, or 2 with do_lsnudge_tv, where there is subsidence (cm1-ucla 95bec57)
  bool fix_bomex_cooling = false;     // testcase = 3: the radiative cooling ends at 3000 m, as in Siebesma et al. (2003); CM1: 2100 m
  bool fix_calm_znt = true;           // set_ust = 1: roughness at most the height of the lowest level (cm1-ucla 1915afa)
  bool fix_cloud_start = false;       // isnd = 16 only, there on by default (cm1-ucla f18f4d5): the first state has the cloud of the sounding; 0: none

  // Morrison microphysics (ptype = 5): 0 graupel, 1 hail; warm rain of
  // 0 Khairoutdinov-Kogan, 1 Seifert-Beheng; droplet number (cm-3)
  int ihail = 1, irain = 0;
  bool subcloud_homog = false;        // do_subcloud_homog: rain evaporation and its cooling spread evenly over each level below cloud base
  bool fix_homog_means = false;       // cm1k option, do_subcloud_homog: the level means go straight to theta, the Exner function and vapour
  bool homog_vapour = true;           // cm1k option: 0 spreads only the cooling, and the vapour stays where the rain evaporated
  Real ndcnst = 0;

  bool use_tke() const { return cm1setup == 1 && sgsmodel == 1; }
  bool use_smagorinsky() const { return cm1setup == 1 && sgsmodel == 2; }
  bool use_sgs() const { return use_tke() || use_smagorinsky(); }   // a sub-grid scheme
  bool dolsw = false;       // large-scale subsidence (param.F, by testcase)
  InputSounding sounding;   // isnd = 7 and 16 only; also the atmosphere above the model top for the radiation
  // Files with time-dependent profiles (driver/cm1k_time_varying.hpp) and SST (surface/cm1k_surface.hpp); null: off
  std::shared_ptr<const ProfileFile> lsforce_tv, lsnudge_tv, lsnudge_rate;   // do_lsforce_tv; do_lsnudge_tv: targets, rates
  std::shared_ptr<const ProfileFile> radheat_tv;                             // do_radheat_tv (not in CM1): radiative heating, K/s
  std::shared_ptr<const SeriesFile> sst_tv;                                  // do_sst_tv
  std::shared_ptr<const SeriesFile> ps_tv;                                   // do_ps_tv (not in CM1): domain mean of the surface pressure, Pa
  std::shared_ptr<const SeriesFile> shflx_tv, lhflx_tv;                      // do_sfcflux_tv (not in CM1): surface fluxes, W/m2

  // water species (param.F): q(:,:,:,n), n = 1..numq; liquid nql1..nql2, ice nqs1..nqs2
  int numq = 1, nqv = 1, nqc = 0, nql1 = 0, nql2 = -1, nqs1 = 0, nqs2 = -1;
  std::vector<std::string> qname;   // qname[n-1]
  std::vector<Real> qmag;           // likely largest value, scales the WENO epsilon

  // Sub-grid turbulence (turbulence/cm1k_sgs.hpp); read if use_sgs()
  struct Sgs {
    int tconfig = 1;          // 1: one length scale; 2: horizontal and vertical ones
    int ramp_sgs = 0;         // 1: model constants grow from ~0 over the first ramp_time seconds
    Real ramp_time = 0;
  } sgs;
  // Nudging of domain means towards the profiles in lsnudge_0001.dat (do_lsnudge with do_lsnudge_u, _v, _th, _qv)
  struct Nudging {
    bool on = false;
    bool do_u = false, do_v = false, do_th = false, do_qv = false;
    Real tau = 0, start = 0, end = 0, ramp = 0, time1 = 0;
    Real zmin = 0;            // lsnudge_zmin (&cm1k): only levels with their centre above this height; CM1: all
    std::vector<Real> z, th, qv, u, v;  // of the file, qv in kg/kg, wind relative to the ground
    double checksum = 0;      // of these numbers
  } nudging;
  // Lagrangian parcels (driver/cm1k_parcels.hpp). Where and when they start is not in CM1's namelist: group &cm1k
  struct Parcels {
    bool on = false;
    Real start = 0;                         // prcl_start: time in s
    Real dxy = 0, dz = 0, z1 = 0, z2 = 0;   // prcl_dxy, prcl_dz, prcl_z1, prcl_z2: a regular lattice from z1 to z2
    int iorigin = 2;
  } parcels;
  // Surface layer (surface/cm1k_surface.hpp); read if bbc = 3
  struct Surface {
    int sfcmodel = 0;         // 1: CM1's neutral bulk scheme; 3: revised WRF MM5 (SFCLAYREV); 5: Monin-Obukhov with prescribed fluxes (cm1most)
    int lu0 = 16;             // category of LANDUSE.TBL: 16 water, 13 evergreen broadleaf forest (sfcmodel = 5 only)
    bool lba_const = false;   // testcase = 20: constant fluxes lba_shflx, lba_lhflx (W/m2); false: those of Grabowski et al. (2006) in time
    Real lba_shflx = 0, lba_lhflx = 0;
    int isfcflx = 0, cecd = 0, set_flx = 0, set_znt = 0, set_ust = 0;
    Real cnstcd = 0, cnstce = 0, cnst_shflx = 0, cnst_lhflx = 0, cnst_znt = 0, cnst_ust = 0;
    Real tsk0 = 0;            // sea-surface temperature
    Real qsat_factor = 1;     // sfc_qsat_factor: saturation specific humidity over the sea relative to fresh water (salt: 0.98)
    Real z0h = 0;             // sfc_z0h (&cm1k), sfcmodel = 3: roughness length for heat and moisture; 0: that of the scheme
    Real min_wind = 0.1_r;    // sfc_min_wind, m/s: floor of the wind that makes the fluxes, sfcmodel = 3 only
  } surface;
  // RRTMG (radiation/cm1k_radiation.hpp); read if radopt = 2
  struct Radiation {
    Real dtrad = 300;                       // seconds between calls
    Real ctrlat = 0, ctrlon = 0;            // of the whole domain [degrees]
    int year = 2000, month = 1, day = 1, hour = 0, minute = 0, second = 0;   // UTC at t = 0
    // device memory for its work arrays; not a CM1 option (environment CM1K_RRTMG_SCRATCH_GIB)
    std::shared_ptr<const SeriesFile> lat_tv, lon_tv;   // do_sun_tv: where the sun is seen from, instead of ctrlat and ctrlon
    Real albedo = 8.0_r/100.0_r, emiss = 0.98_r;        // sfc_albedo, sfc_emiss: of the sea, LANDUSE.TBL category 16
    std::shared_ptr<const ProfileFile> above_tv;        // do_rad_tv: p (Pa), t (K), qv, o3 (kg/kg) above the model top, ozone also below it
    Real co2_ppm = -1, ch4_ppm = -1, n2o_ppm = -1;      // by volume; negative: CM1's (CO2 from the year)
    bool full_sun = true;        // rad_full_sun (&param11 of cm1-ucla, default 1; rrtmg::Rrtmg::Options)
    bool fix_heating = false;    // fix_rad_heating, on by default with radopt = 2: the heating uses the mass of dry air with cvm (cm1-ucla 9b2dd8b); 0: 1/(1+qv) of it, 1 to 2% too little
    bool fix_clouds = false;     // fix_rad_clouds, likewise: cloud water paths from the mass of dry air (cm1-ucla 6bb2236); 0: 1+qv times as much
    bool fix_swddni = false;     // retired 22 Dec 2026 (no effect but a warning): swddni is bounded
    bool fixed_sza = false;      // rad_fixed_sza: the sun stands at sza_deg (rad_sza_deg) all the time
    Real sza_deg = 0;
    Real fixed_solcon = 0;       // rad_fixed_solcon, W/m2: with fixed_sza, if positive, in place of the date's
    bool rcemip_ozone = false;   // rad_rcemip_ozone (&cm1k): ozone of Wing et al. (2018); CM1: the annual mean of O3DATA
    bool no_cfc = false;         // rad_no_cfc (&cm1k): no CCl4 and CFCs in the longwave
    bool index_seeds = false;    // rad_index_seeds = 1: cloud samples from the column's number, not from its pressure
    bool keep_cldfra = false;    // 3-d cloud fraction for the snapshots (output_radten_cldfra = 1)
    double scratch_gib = 4.0;
  } radiation;

  // the larger of kmh and khh before the sub-grid scheme has run. CM1 r21.0 took the values of DNS (cm1-ucla issue 28)
  Real initial_viscosity() const { return fix_first_dt ? 0.0_r : std::max(viscosity, viscosity/pr_num); }

  static Config from_namelist(const Namelist& nl);
};

// Index bounds, named as in CM1's `input` module. Arrays are allocated as in
// cm1.F, e.g. ua(ib:ie+1,jb:je,kb:ke), wa(ib:ie,jb:je,kb:ke+1).
struct Bounds {
  int ni = 0, nj = 0, nk = 0;
  int ngxy = 3, ngz = 1;
  int ib = 0, ie = 0, jb = 0, je = 0, kb = 0, ke = 0;
  static Bounds make(const Decomp& d, int nz);
};

} // namespace cm1k

#endif
