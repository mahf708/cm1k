#ifndef CM1K_SGS_HPP
#define CM1K_SGS_HPP

#include "driver/cm1k_process.hpp"
#include "share/cm1k_comm.hpp"
#include "share/cm1k_config.hpp"

namespace cm1k {

// Fields of the sub-grid scheme, Fortran names.
//
// Eddy viscosities [m2/s] are on w levels, 1..nk+1, and the stresses
// tau_ij = 2 rho K S_ij [kg/m/s2] where the Fortran has them: t11 t22 t33 at
// cell centres, t12 at cell corners, t13 t23 at the edges (1..nk+1).
// With tconfig = 1 vertical and horizontal viscosity are the same numbers, so
// kmv, khv share the storage of kmh, khh.
// Halo: km one layer with corners, kh one layer, t11 at i = 0 and ni+1, t22 at
// j = 0 and nj+1.
struct SgsFields {
  FArray3 kmh, kmv, khh, khv;
  FArray3 t11, t12, t13, t22, t23, t33;
  FArray3 tkesrc;       // -khv*nm - dissten + epst: buoyancy, dissipation and shear [m2/s3]
  // separate terms, only with Sgs(keep_terms = true): squared Brunt-Vaisala
  // frequency, length scale, dissipation, shear production
  FArray3 nm, lenscl, dissten, epst;
};

// 1.5-order TKE sub-grid turbulence (Deardorff 1980) for LES, sgsmodel = 1,
// with the UCLA version's implicit vertical diffusion of TKE by 2 kmv and no
// TKE flux through the surface (change A1 of cm1-ucla).
//
// diagnose: turb.F (calcnm, calcdef, tkekm, tkebc, gettau, getepst) from the
// state at the end of the step. add_tendencies: the next step's solve1.F
// (turbt, turbu, turbv, turbw, turbs): explicit horizontal and implicit
// vertical diffusion. Reads ust, znt, u1, v1, s1, thflux and qvflux from the
// field registry if bbc = 3, so a surface process must run before it.
//
// sgsmodel = 2, constant-coefficient Smagorinsky (turbsmag): the same stresses
// and diffusion with K = (Cs l)^2 sqrt(S^2 - N^2/Pr), Pr = 1/3, and no TKE.
class Sgs : public Process {
public:
  explicit Sgs(bool keep_terms = false) : m_keep(keep_terms) {}
  std::string name() const override { return m_smag ? "smagorinsky" : "tke_turbulence"; }
  std::string role() const override { return "sgs"; }
  void initialize(Model& m) override;
  void add_tendencies(Model& m) override;
  void diagnose(Model& m) override;
  void restart_fields(RestartFields& r) override;

  const SgsFields& fields() const { return m_f; }

  // public for nvcc (device lambdas)
  void viscosity(Model& m);
  void lower_boundary(Model& m);
  void viscosity_smagorinsky(Model& m);
  void lower_boundary_smagorinsky(Model& m);
  void stresses(Model& m);
  void surface_stress(Model& m);
  void shear_production(Model& m);
  void shear_production_strain(Model& m);
  void diffuse_tke(Model& m);
  void diffuse_u(Model& m);
  void diffuse_v(Model& m);
  void diffuse_w(Model& m);
  void diffuse_scalars(Model& m);

private:
  bool m_smag = false;                  // sgsmodel = 2, known after initialize()
  bool m_keep, m_heat = false;          // m_heat: keep dissten for DissipativeHeating (idiss = 1)
  SgsFields m_f;
  FArray1 m_grdscl, m_rgrdscl;          // grid length scale on w levels and its inverse
  FArray1 m_thoff;                      // th0 - th0r
  Real m_lenh = 0;                      // horizontal length scale (tconfig = 2)
  HaloExchange m_halo;
};

// idiss = 1 (solve1.F): the sub-grid TKE that was dissipated heats the air. In
// the lowest layer the dissipation is that of the log layer. Uses dissten, ust
// and znt of the end of the last step.
class DissipativeHeating : public Process {
public:
  std::string name() const override { return "dissipative_heating"; }
  void add_tendencies(Model& m) override;
};

} // namespace cm1k

#endif
