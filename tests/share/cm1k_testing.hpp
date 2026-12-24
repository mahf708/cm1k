#ifndef CM1K_TESTING_HPP
#define CM1K_TESTING_HPP

// Shared test helpers.

#include "share/cm1k_comm.hpp"
#include "share/cm1k_namelist.hpp"

#include <algorithm>
#include <cstdlib>
#include <string>

namespace cm1k::testing {

inline Decomp decomp(int nx, int ny) {
#ifdef CM1K_HAVE_MPI
  return Decomp::make(MPI_COMM_WORLD, nx, ny);
#else
  return Decomp::serial(nx, ny);
#endif
}

#ifdef CM1K_HAVE_MPI
// For tests of background output. The tests' main() calls MPI_Init; these
// variables make MPICH and Open MPI start for several threads all the same.
struct ThreadedMpi {
  ThreadedMpi() {
    setenv("MPIR_CVAR_DEFAULT_THREAD_LEVEL", "MPI_THREAD_MULTIPLE", 1);
    setenv("OMPI_MPI_THREAD_LEVEL", "3", 1);
  }
};

// all ranks in one column of rows
inline Decomp rows_of(const Decomp& d) {
  Decomp r = d;
  r.nodex = 1; r.nodey = d.numprocs; r.myi = 1; r.myj = d.myid + 1;
  r.ni = d.nx; r.myi1 = 1; r.myi2 = d.nx;
  const int q = d.ny/d.numprocs, more = d.ny % d.numprocs;
  r.nj = q + (d.myid < more);
  r.myj1 = d.myid*q + std::min(d.myid, more) + 1;
  r.myj2 = r.myj1 + r.nj - 1;
  return r;
}
#endif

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

// RICO on 18 x 16 x 60 points with the surface, turbulence, Morrison and RRTMG every 9 s (3 steps)
inline Namelist rico_case(int nx, int ny) {
  Namelist nl = dry_case(nx, ny, 60);
  const std::pair<const char*, const char*> kv[] = {
    {"testcase", "7"}, {"isnd", "20"}, {"iwnd", "11"}, {"iinit", "0"}, {"irandp", "1"}, {"iorigin", "1"}, {"ibalance", "0"},
    {"stretch_z", "0"}, {"icor", "1"}, {"lspgrad", "2"}, {"fcor", "0.449e-4"}, {"dz", "60.0"}, {"ptype", "5"}, {"ihail", "0"},
    {"irain", "0"}, {"iautoc", "0"}, {"ndcnst", "70.0"}, {"efall", "0"}, {"cm1setup", "1"}, {"sgsmodel", "1"}, {"tconfig", "1"}, {"ramp_sgs", "0"},
    {"ramp_time", "1800.0"}, {"doimpl", "1"}, {"bcturbs", "1"}, {"horizturb", "0"}, {"bbc", "3"}, {"sfcmodel", "1"},
    {"isfcflx", "1"}, {"cecd", "3"}, {"set_flx", "0"}, {"set_znt", "0"}, {"set_ust", "0"}, {"cnstcd", "0.001229"},
    {"cnstce", "0.001133"}, {"cnst_shflx", "0.0"}, {"cnst_lhflx", "0.0"}, {"cnst_znt", "0.0"}, {"cnst_ust", "0.0"},
    {"isftcflx", "0"}, {"tsk0", "299.8"}, {"initsfc", "1"}, {"oceanmodel", "1"}, {"lu0", "16"}, {"pertflx", "0"}, {"xland0", "2.0"},
    {"radopt", "2"}, {"dtrad", "9.0"}, {"ctrlat", "18.0"}, {"ctrlon", "-61.5"}, {"year", "2004"}, {"month", "12"}, {"day", "20"},
    {"hour", "16"}, {"minute", "0"}, {"second", "0"}};
  for (const auto& x : kv) nl.set(x.first, x.second);
  return nl;
}

// The transition case of Sandu and Stevens (2011), testcase = 16: rising SST, weakening subsidence, moving grid,
// RRTMG with the sounding above the model top (3.6 km). The sounding is made up, not that of the case.
inline Namelist ss11_case(int nx, int ny) {
  Namelist nl = rico_case(nx, ny);
  const std::pair<const char*, const char*> kv[] = {{"testcase", "16"}, {"isnd", "16"}, {"iwnd", "0"}, {"irain", "1"}, {"sfcmodel", "3"},
    {"tconfig", "2"}, {"imove", "1"}, {"umove", "-2.25"}, {"vmove", "-5.0"}, {"tsk0", "293.75"}, {"year", "2006"}, {"month", "7"}, {"day", "15"},
    {"hour", "18"}, {"ctrlat", "25.0"}, {"ctrlon", "-125.0"}, {"fcor", "0.61e-4"}};
  for (const auto& x : kv) nl.set(x.first, x.second);
  nl.set_dir(CM1K_TEST_SHARE_DIR "/ss11");
  return nl;
}

// DYCOMS-II, testcase = 4 (RF01, saturation adjustment) or 5 (RF02, Morrison): 20 m levels up to 1.2 km
inline Namelist dycoms_case(int testcase, int nx, int ny) {
  Namelist nl = rico_case(nx, ny);
  const bool rf01 = testcase == 4;
  const std::pair<const char*, const char*> kv[] = {{"testcase", rf01 ? "4" : "5"}, {"nz", "60"}, {"dx", "50.0"}, {"dy", "50.0"}, {"dz", "20.0"}, {"dtl", "2.0"},
    {"isnd", "15"}, {"iwnd", rf01 ? "6" : "10"}, {"ptype", rf01 ? "6" : "5"}, {"v_t", "0.0"}, {"radopt", "0"}, {"lspgrad", "1"}, {"fcor", "0.76e-4"},
    {"ndcnst", "55.0"}, {"irdamp", "1"}, {"rdalpha", "0.00333"}, {"zd", "1000.0"}, {"imove", "1"}, {"umove", rf01 ? "7.0" : "5.0"}, {"vmove", "-5.5"},
    {"set_flx", "1"}, {"set_ust", "1"}, {"cnst_shflx", "0.0121"}, {"cnst_lhflx", "3.8e-5"}, {"cnst_ust", "0.25"}, {"tsk0", "292.5"}};
  for (const auto& x : kv) nl.set(x.first, x.second);
  return nl;
}

// Deep convection as in Mulhern et al. (2026): testcase = 0 with a sounding (isnd = 7), explicit acoustic steps, set
// surface fluxes, dissipative heating, nudging of the vapour, and parcels. The sounding is made up, not one of theirs.
inline Namelist shells_case(int nx, int ny) {
  Namelist nl = rico_case(nx, ny);
  const std::pair<const char*, const char*> kv[] = {{"testcase", "0"}, {"nz", "30"}, {"dx", "500.0"}, {"dy", "500.0"}, {"dz", "500.0"},
    {"dtl", "4.0"}, {"isnd", "7"}, {"iwnd", "0"}, {"iorigin", "2"}, {"psolver", "2"}, {"icor", "0"}, {"lspgrad", "0"}, {"fcor", "0.0"},
    {"iautoc", "1"}, {"ndcnst", "250.0"}, {"tconfig", "2"}, {"idiss", "1"}, {"bbc", "1"}, {"irdamp", "1"}, {"rdalpha", "0.00333"}, {"zd", "12000.0"},
    {"cecd", "1"}, {"cnstcd", "0.001"}, {"cnstce", "0.001"}, {"set_flx", "1"}, {"cnst_shflx", "0.06"}, {"cnst_lhflx", "2.0e-4"}, {"tsk0", "302.0"},
    {"radopt", "0"}, {"tapfrq", "40.0"}, {"prclfrq", "40.0"}, {"do_lsnudge", ".true."}, {"do_lsnudge_u", ".false."}, {"do_lsnudge_v", ".false."},
    {"do_lsnudge_th", ".false."}, {"do_lsnudge_qv", ".true."}, {"lsnudge_tau", "21600.0"}, {"lsnudge_start", "0.0"}, {"lsnudge_end", "43200.0"},
    {"lsnudge_ramp_time", "0.0"}, {"lsnudge_zmin", "3900.0"}, {"iprcl", "1"}, {"prcl_dxy", "1000.0"}, {"prcl_dz", "1000.0"}, {"prcl_z1", "100.0"},
    {"prcl_z2", "10100.0"}};
  for (const auto& x : kv) nl.set(x.first, x.second);
  nl.set_dir(CM1K_TEST_SHARE_DIR "/shells");
  return nl;
}

// Convection over land (testcase = 20, LBA): surface fluxes prescribed in W/m2 with sfcmodel = 5, nudging of the wind.
// The sounding and the nudging profile are the made-up ones of shells_case.
inline Namelist lba_case(int nx, int ny) {
  Namelist nl = shells_case(nx, ny);
  const std::pair<const char*, const char*> kv[] = {{"testcase", "20"}, {"psolver", "3"}, {"idiss", "0"}, {"bbc", "3"}, {"irdamp", "2"}, {"iprcl", "0"},
    {"isfcflx", "1"}, {"sfcmodel", "5"}, {"lu0", "13"}, {"set_flx", "0"}, {"cnst_ust", "0.25"}, {"do_lsnudge_u", ".true."}, {"do_lsnudge_v", ".true."},
    {"do_lsnudge_qv", ".false."}, {"lsnudge_tau", "3600.0"}, {"lsnudge_zmin", "0.0"}};
  for (const auto& x : kv) nl.set(x.first, x.second);
  return nl;
}

// testcase = 17 with made-up profiles (tests/share/tv): theta and vapour from input_sounding, forcing, nudging and
// SST from files that change with time, moving grid. The case itself needs files that are not public (docs/MAGPIE.md).
inline Namelist tv_case(int nx, int ny) {
  Namelist nl = rico_case(nx, ny);
  const std::pair<const char*, const char*> kv[] = {{"testcase", "17"}, {"isnd", "7"}, {"iwnd", "0"}, {"irain", "1"}, {"sfcmodel", "3"},
    {"pert_ztop", "1000.0"}, {"imove", "1"}, {"umove", "-6.0"}, {"vmove", "-1.5"}, {"irdamp", "1"}, {"rdalpha", "0.0033"}, {"zd", "2500.0"}, {"timax", "600.0"},
    {"do_lsforce_tv", ".true."}, {"do_lsnudge_tv", ".true."}, {"do_sst_tv", ".true."}};
  for (const auto& x : kv) nl.set(x.first, x.second);
  nl.set_dir(CM1K_TEST_SHARE_DIR "/tv");
  return nl;
}

} // namespace cm1k::testing

#endif
