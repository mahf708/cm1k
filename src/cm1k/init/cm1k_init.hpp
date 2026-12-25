#ifndef CM1K_INIT_HPP
#define CM1K_INIT_HPP

#include "driver/cm1k_model.hpp"

#include <string>
#include <vector>

namespace cm1k {

// Options that only the initial state needs, named as in the namelist.
// from_namelist throws on values that are not ported.
struct InitConfig {
  int isnd = 0, iwnd = 0, iinit = 0, irandp = 0, iorigin = 2, stretch_z = 0;
  int member = 0;             // not in the namelist: ensemble member, changes the random numbers (cm1k_random.hpp)
  Real ztop = 0, str_bot = 0, str_top = 0, dz_bot = 0, dz_top = 0;
  Real pert_ztop = -1, pert_th_amp = -1, pert_qv_amp = -1;   // random perturbations: depth (m), theta (K), qv (g/kg); negative: those of the testcase
  std::vector<Real> levels;   // stretch_z = 3 or 4: contents of input_grid_z
  static InitConfig from_namelist(const Namelist& nl, const Config& c);
};

// The parts of CM1's setup, in the order of cm1.F. Each writes what its
// Fortran counterpart does, with the same operations, so the result has the
// Fortran's bits (checked against step-0 dumps, docs/reports/02).
void init_vertical_grid(const InitConfig& ic, Grid& g);                                       // param.F
void init_damping(const Config& c, Grid& g);                                                  // param.F
void init_base_state(const InitConfig& ic, const Config& c, const Constants& k, Grid& g);     // base.F, isnd and iwnd
void init_forcing(const Config& c, const Constants& k, const Grid& g, Forcing& f);            // base.F, by testcase
void init_fields(const InitConfig& ic, const Config& c, const Constants& k, const Decomp& d, const Grid& g, State& s);   // init3d.F

void diagnose_density(const Constants& k, const Grid& g, const State& s, int nqv);             // init3d.F: prs and rho from ppi, tha and vapour

// Levels of the base state above 99.9% relative humidity; a theta and vapour sounding (isnd = 7) cannot start a cloud there
int saturated_levels(const Constants& k, const Grid& g);

// All of the above
void build_case(Model& m, const InitConfig& ic);
// and then Model::start()
void initialize_case(Model& m, const InitConfig& ic);

} // namespace cm1k

#endif
