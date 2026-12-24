#ifndef CM1K_OUTPUT_HPP
#define CM1K_OUTPUT_HPP

// CM1's netCDF output: the same files, variable names, units and layout, so
// that analysis scripts written for CM1 read them.
//
//   cm1out_NNNNNN.nc   2-d and 3-d fields at one time, every tapfrq seconds;
//                      number 1 is t = 0 (writeout.F, writeout_nc.F)
//   cm1maps_NNNNNN.nc  the 2-d fields of a snapshot alone, at the first step at or
//                      after each multiple of maps_frq (&cm1k, not in CM1)
//   cm1out_hf_NNNNNN.nc  2-d fields, horizontal slabs and vertical planes, every hifrqfrq
//                      seconds; number 1 is t = 0 (hifrq.F). Coordinates in m
//   cm1out_stats.nc    domain extremes and integrals, every statfrq (statpack.F)
//   cm1out_diag.nc     horizontal means and moments, every diagfrq (domaindiag.F)
//
// The namelist's output_* and stat_* switches choose the variables. A variable
// that is switched on but not available (not ported, or its process is not in
// the run) is left out and named in missing(); docs/reports/06_io.md lists
// the differences from CM1's files.

#include "driver/cm1k_model.hpp"
#include "io/cm1k_background.hpp"
#include "io/cm1k_ncfile.hpp"

#include <atomic>
#include <functional>
#include <string>
#include <vector>

namespace cm1k {

// One variable of the statistics or profile file at one time.
struct Series {
  enum Kind { Scalar, AtS, AtW };   // one value; nk values at scalar levels; nk + 1 at w levels
  std::string name, long_name, units;
  Kind kind = Scalar;
  std::vector<double> v;
  std::string former_name;          // CM1's name before the UCLA version renamed it
};
using SeriesList = std::vector<Series>;
constexpr float missing_value = -999999.9f;

// What statpack.F and domaindiag.F compute, as far as it is available.
// Collective; every rank gets the result.
SeriesList statistics(Model& m, const Namelist& nl);
SeriesList domain_diagnostics(Model& m, const Namelist& nl);

struct OutputOptions {
  int files = 1;      // files per snapshot: the domain is split into bands of rows
  int stripes = 0;    // Lustre stripes of a snapshot file; 0: default_stripes()
  IoHints hints;                                // MPI-IO and PnetCDF hints for snapshots
#ifdef CM1K_HAVE_MPI
  IoQueue* queue = nullptr;                     // write in the background; must live longer than the Output
#endif
};

class Output {
public:
  Output(Model& m, const Namelist& nl, const std::string& dir, const OutputOptions& o = {});
  ~Output();
  Output(const Output&) = delete;
  Output& operator=(const Output&) = delete;

  // Each writes the model's present state. Collective.
  // A snapshot between two output times (scheduled = false: what a restart
  // writes on request) is named by its step, cm1out_step_NNNNNNNN.nc, so that
  // it does not replace a numbered one.
  std::string write_snapshot(bool scheduled = true);   // returns the file name
  // The 2-d fields alone. maps_due(): has a multiple of maps_frq passed since the
  // last maps, or since this object was made? The time step takes no notice of it.
  std::string write_maps();
  bool maps_due() const;
  std::string write_hifrq();   // the 2-d fields, slabs (hf_slab_z_*) and planes (hf_vslab_*)
  void write_statistics();
  void write_profiles();
  void append(const std::string& file, const SeriesList& s);   // one more time in DIR/file

  // is the present time one of the output times?
  bool at_output_time() const;
  // number of the snapshot at the present time: 1 + time / tapfrq
  int snapshot_number() const;
  // variables that the namelist asks for and the files do not hold
  const std::vector<std::string>& missing() const { return m_missing; }
  // called for each snapshot when its files are complete, by the thread that
  // wrote them: name, seconds, and whether that was in the background
  std::function<void(const std::string&, double, bool)> on_snapshot;
  // seconds (in the background: until the model could go on) and bytes of the
  // last snapshot (all ranks)
  double seconds() const { return m_seconds; }
  double bytes() const { return m_bytes; }

  double cold_pool_height();   // zref_cp
  void choose_slabs();
  void choose_variables();   // for the constructor only; public because nvcc wants that around device lambdas

private:
  struct Var;
  void put_config(NcFile& f) const;
  std::string write_fields(std::string file, const std::vector<const Var*>& vars, bool hf = false);
  int maps_interval() const;   // whole multiples of maps_frq so far
#ifdef CM1K_HAVE_MPI
  void append_record(const std::string& file, const SeriesList& s, bool first, double now, int nstep, double dt, const Real* zh, const Real* zf) const;
  MPI_Comm m_band_io = MPI_COMM_NULL;   // of the band, for the jobs in the background
  MPI_Comm m_self_io = MPI_COMM_NULL;          // of the first rank alone, for the jobs
#endif
  Model& m_m;
  const Namelist m_nl;
  std::string m_dir;
  OutputOptions m_o;
  NcBand m_band;
  FieldWriter m_w;
  std::vector<Var> m_vars;
  std::vector<Var> m_slabs;             // slabs and planes of the hf file
  std::vector<int> m_rows, m_columns;   // of its x-z planes in this file (m_band) and its y-z planes, in the whole domain
  int m_nxz = 0;                        // x-z planes in all files
  int m_nkv = 0;                        // its planes hold levels 1 to m_nkv
  double m_zref = -1;                   // zref_cp of the last write
  std::vector<std::string> m_missing;
  std::vector<std::string> m_started;   // statistics files this run has opened
  double m_start = 0;                   // model time when this object was made: a restart continues from here
  double m_tapfrq = 0, m_seconds = 0, m_maps_frq = 0;
  int m_maps_done = 0;
  std::atomic<double> m_bytes{0};       // on_snapshot may read it in the writer thread
};

} // namespace cm1k

#endif
