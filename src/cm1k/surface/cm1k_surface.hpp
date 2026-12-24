#ifndef CM1K_SURFACE_HPP
#define CM1K_SURFACE_HPP

#include "driver/cm1k_process.hpp"
#include "share/cm1k_comm.hpp"
#include "share/cm1k_config.hpp"
#include "surface/cm1k_movesfc.hpp"
#include "surface/cm1k_sfclayrev.hpp"

namespace cm1k {

// 2-d surface fields (ib:ie, jb:je), Fortran names. Halo: ust, u1, v1, s1 and
// znt have one valid layer with corners, the others none.
struct SurfaceFields {
  // carried from step to step
  FArray2 tsk;                          // skin (sea-surface) temperature [K]
  FArray2 znt;                          // roughness length for momentum [m]
  FArray2 ust;                          // friction velocity [m/s]
  FArray2 mol;                          // theta* (sfcmodel = 3) [K]
  // what the sub-grid scheme reads
  FArray2 u1, v1, s1;                   // ground-relative wind at the lowest level [m/s]
  FArray2 thflux, qvflux;               // kinematic fluxes [K m/s], [kg/kg m/s]
  // diagnostics
  FArray2 psfc, hpbl, cd, ch, cq, cda, u10, v10, s10, th2, t2, q2, qsfc, hfx, qfx, wspd, br, zol, gz1oz0, psim, psih;

  void allocate(const Bounds& b);
  template <typename F> void for_each(F f) const {
    f("tsk", tsk); f("znt", znt); f("ust", ust); f("mol", mol); f("u1", u1); f("v1", v1); f("s1", s1);
    f("thflux", thflux); f("qvflux", qvflux); f("psfc", psfc); f("hpbl", hpbl); f("cd", cd); f("ch", ch);
    f("cq", cq); f("cda", cda); f("u10", u10); f("v10", v10); f("s10", s10); f("th2", th2); f("t2", t2);
    f("q2", q2); f("qsfc", qsfc); f("hfx", hfx); f("qfx", qfx); f("wspd", wspd); f("br", br); f("zol", zol);
    f("gz1oz0", gz1oz0); f("psim", psim); f("psih", psih);
  }
};

// testcase = 16: the sea-surface temperature (K) of Sandu and Stevens (2011) at a
// time in s, from values every 6 h; constant after 78 h (ss11_sst of sfcphys.F)
Real ss11_sst(Real time);

// Prescribed sensible and latent heat flux (W/m2, positive up) at a time in s: testcase = 20
// (Grabowski et al. 2006, equations A.1 and A.2, or constants) or do_sfcflux_tv
struct HeatFluxes { Real sensible, latent; };
HeatFluxes lba_fluxes(const Config::Surface& o, Real time);

// do_sst_tv: the temperature of sst_tv.dat at `mtime`, linear in time (lsforce_tv.F, sst_tv_update), after a step of `dt`, in a run that ends at `end`
Real sst_at(const SeriesFile& s, double mtime, double end, double dt);

// The surface layer over water: the part of turb.F (sfc_and_turb) before the
// turbulence scheme, with
//   sfcmodel = 1   sfcphys.F: getcecd, sfcflux, sfcdiags (neutral bulk scheme,
//                  prescribed fluxes or friction velocity, RICO's bulk formulas)
//   sfcmodel = 3   sfclayrev.F (cm1k_sfclayrev.hpp)
//   sfcmodel = 5   sfcphys.F: cm1most, for fluxes prescribed in W/m2: those of
//                  testcase = 20 (LBA), with a fixed friction velocity, or
//                  do_sfcflux_tv, with one from the wind and the roughness
// Runs in diagnose(), before the sub-grid scheme. If the grid moves (imove = 1,
// sfcmodel = 3), adjust() first shifts what the scheme carries over, as solve3.F
// does with movesfc; it does not touch the model state.
class Surface : public Process {
public:
  std::string name() const override { return "surface_layer"; }
  std::string role() const override { return "surface"; }
  void initialize(Model& m) override;
  void adjust(Model& m) override;
  void diagnose(Model& m) override;
  void restart_fields(RestartFields& r) override;

  const SurfaceFields& fields() const { return m_f; }

  // public for nvcc (device lambdas)
  void prescribed_sst(Model& m);        // testcase = 16
  void lowest_level(Model& m);
  void bulk(Model& m);                  // sfcmodel = 1
  void most(Model& m);                  // sfcmodel = 5
  void mm5_revised(Model& m);           // sfcmodel = 3
  void boundary_layer_height(Model& m);
  void translate(Model& m);             // movesfc (adv_routines.F)

private:
  SurfaceFields m_f;
  double m_start = 0;                   // time at the start of this leg
  HeatFluxes prescribed_fluxes(const Model& m) const;
  FArray2 m_tsk_rad;                    // testcase = 16 and sfcmodel = 5: tsk before this step's change. CM1 calls the radiation before the surface
  sfclayrev::Tables m_tables;
  HaloExchange m_halo;
  SurfaceMover m_mover;                 // translate()
};

} // namespace cm1k

#endif
