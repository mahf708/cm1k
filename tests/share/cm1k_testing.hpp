#ifndef CM1K_TESTING_HPP
#define CM1K_TESTING_HPP

// Shared test helpers.

#include "share/cm1k_comm.hpp"
#include "share/cm1k_namelist.hpp"

#include <string>

namespace cm1k::testing {

inline Decomp decomp(int nx, int ny) {
#ifdef CM1K_HAVE_MPI
  return Decomp::make(MPI_COMM_WORLD, nx, ny);
#else
  return Decomp::serial(nx, ny);
#endif
}

// Dynamics only (no sub-grid scheme, surface or microphysics), 100 m x 100 m x
// 40 m, 3 s, WENO on the last RK stage, no forcing.
inline Namelist dry_case(int nx, int ny, int nz) {
  Namelist nl = Namelist::from_string(R"(
 &param0
 terrain_flag = .false.,
 /
 &param1
 dx = 100.0, dy = 100.0, dz = 40.0, dtl = 3.0,
 /
 &param2
 cm1setup = 0, testcase = 0, adapt_dt = 0, hadvordrs = 5, vadvordrs = 5, hadvordrv = 5, vadvordrv = 5,
 advwenos = 2, advwenov = 2, weno_order = 5, apmasscon = 1, idiff = 0, imoist = 1, ipbl = 0, sgsmodel = 0,
 irdamp = 0, hrdamp = 0, psolver = 3, ptype = 0, icor = 0, lspgrad = 0, eqtset = 2, idiss = 0, rterm = 0,
 wbc = 1, ebc = 1, sbc = 1, nbc = 1, bbc = 1, tbc = 1, axisymm = 0, imove = 0, iptra = 0,
 /
 &param3
 fcor = 0.0, kdiv = 0.10, alph = 0.60, rdalpha = 0.0, zd = 2500.0,
 /
 &param4
 stretch_x = 0,
 /
 &param5
 stretch_y = 0,
 /
 &param11
 radopt = 0,
 /
)");
  nl.set("nx", std::to_string(nx));
  nl.set("ny", std::to_string(ny));
  nl.set("nz", std::to_string(nz));
  return nl;
}

} // namespace cm1k::testing

#endif
