#ifndef CM1K_MODEL_HPP
#define CM1K_MODEL_HPP

#include "driver/cm1k_process.hpp"
#include "driver/cm1k_time_control.hpp"
#include "dynamics/cm1k_dyncore.hpp"
#include "io/cm1k_restart.hpp"
#include "share/cm1k_dump_io.hpp"

#include <cstdint>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace cm1k {

struct RestartReader;
class Budget;
class NumDiss;

// Owns the state and runs the time loop.
class Model {
public:
  Model(const Config& c, const Decomp& d);
  Model(const Model&) = delete;
  Model& operator=(const Model&) = delete;

  // Start (or restart) from whatever has been written to grid(), forcing() and
  // the "a" arrays, rho, prs and ppx of state() on owned points: fills halos
  // and derived fields and initializes the processes. mass1 is the dry mass at
  // t = 0 that the mass correction restores; 0 takes it from the state.
  void start(int nstep = 0, double mtime = 0.0, double mass1 = 0.0);

  // Grid, base state, forcing and state from a cm1dump directory. The dump may
  // come from one rank (each cm1k rank reads its part) or from the same
  // decomposition as this run.
  void load_dump(const std::string& root, int nstep);
  // Copies one field of a dump (stage "" or "s1", "s2", "mp") into `a` on owned
  // points and whatever halo the dump holds for this rank.
  void read_field(const DumpReader& r, const std::string& dump_name, const FArray3& a, Stagger s) const;
  // Writes everything that load_dump needs to continue from here with the same
  // bits: columns, the "a" arrays, rho, prs, ppx, microphysics history, the
  // initial dry mass and what the processes add, one tree per rank, at working precision. Collective only
  // in that every rank writes.
  void write_dump(const std::string& root) const;
  std::string dump_dir(const std::string& root, int nstep, const std::string& stage = "") const;

  // Restart file (io/cm1k_restart.hpp), for production: one file or several,
  // readable on any number of ranks, continues with the same bits. Collective.
  // Writing goes to <path>.tmp first, so a file called <path> is complete. Add all
  // processes before reading. Both throw on any error, and reading throws if
  // the file does not match this run's grid, precision or set of fields.
  // Other options that changed are listed in the result.
  RestartStats write_restart(const std::string& path, const RestartOptions& o = {});
  RestartStats load_restart(const std::string& path, const IoHints& hints = {});
  // Checksum of every array that write_restart stores, by name. Collective.
  std::map<std::string, std::uint64_t> restart_checksums();
  // true while processes are initialized for a run that continues from a restart
  // file or from cm1k's own dump (not from the Fortran's)
  bool restoring() const { return m_reader || (m_restart && m_restart->after_diagnose()); }
  // Dump that load_dump(root, nstep > 0) started from, otherwise null. If it
  // is the Fortran's, a Process reads the state it carries in initialize().
  const DumpReader* restart_dump() const { return m_restart.get(); }

  // Processes run in the order they are added. One added after start() is
  // initialized at once.
  void add(std::unique_ptr<Process> p);
  // The microphysics (the moisture fix of ptype = 0, Morrison, ptype = 5, or saturation adjustment, ptype = 6),
  // surface layer (bbc = 3), RRTMG (radopt = 2) or the simple radiation of testcase 4 and 5, sub-grid turbulence
  // (sgsmodel = 1 or 2), large-scale forcing (testcase >= 1) and forcing and nudging from files (&param23).
  // keep: four more 3-d arrays, for output. cn2: the dissipation rates for output_cn2 too
  void add_default_processes(bool keep_sgs_terms = false, bool cn2 = false);
  const std::vector<std::unique_ptr<Process>>& processes() const { return m_proc; }
  // Throws if the options ask for physics that no process provides; the first
  // step() checks this.
  void require_complete() const;

  void step();

  // Checksum of the prognostic fields on owned points. It depends on every bit
  // and every point's global position, but not on the decomposition or the
  // execution space: equal checksums mean equal states. Collective.
  std::uint64_t checksum() const;
  // The prognostic fields that are NaN or infinite somewhere, with the number of
  // points; empty if none. Needed because max(0, q) in the solver turns a NaN
  // of a water species into 0 elsewhere. Collective.
  std::string nonfinite() const;
  // CM1's ksmax for a step dt: horizontal diffusion number of the present eddy
  // viscosities (misclibs.F, calcksquick); 0 without a sub-grid scheme. Collective.
  double diffusion_number(Real dt) const;

  const Config& config() const { return m_c; }
  const Constants& constants() const { return m_k; }
  const Decomp& decomp() const { return m_d; }
  const Grid& grid() const { return m_g; }
  const Forcing& forcing() const { return m_f; }
  const State& state() const { return m_s; }
  const Tendencies& ten() const { return m_t; }
  Dyncore& dyn() { return *m_dyn; }
  FieldRegistry& fields() { return m_fields; }
  const FieldRegistry& fields() const { return m_fields; }

  int nstep() const { return m_nstep; }
  double mtime() const { return m_mtime; }
  // The next step's length; with adapt_dt = 1 it changes at the end of step().
  Real dt() const { return m_time.dt(); }
  int nsound() const { return m_time.nsound(); }
  const TimeControl& time() const { return m_time; }
  Budget* budget() const { return m_budget; }      // null unless budgets = 1
  NumDiss* numdiss() const { return m_numdiss; }   // null unless output_cn2 >= 1

private:
  void register_fields();
  void initialize_process(std::size_t n);
  void restore_process(Process& p, const std::vector<std::string>& owned);
  void load_column(const DumpReader& r, const std::string& name, const FArray1& a) const;

  Config m_c;
  Constants m_k;
  Decomp m_d;
  Grid m_g;
  Forcing m_f;
  State m_s;
  Tendencies m_t;
  FieldRegistry m_fields;
  std::unique_ptr<Dyncore> m_dyn;
  std::vector<std::unique_ptr<Process>> m_proc;
  Budget* m_budget = nullptr;                      // one of m_proc
  NumDiss* m_numdiss = nullptr;                    // the same
  std::vector<std::vector<std::string>> m_owned;   // fields that each process registered
  std::set<std::string> m_core;                    // fields of the model itself
  std::shared_ptr<RestartReader> m_reader;         // only inside load_restart
  bool m_from_restart = false;
  std::unique_ptr<DumpReader> m_restart;
  TimeControl m_time;
  std::vector<double> m_saved_time;   // of the run that start() continues
  int m_nstep = 0;
  double m_mtime = 0;
  bool m_started = false, m_complete = false;
};

// testcase = 16: the subsidence wprof at time mtime, which weakens to zero over
// 6 days (Bretherton and Blossey 2014, A1 and A2). At t = 0 it stays as
// init_forcing() set it.
void subsidence_at(Model& m, double mtime);

// testcase_simple_phys.F: adds the prescribed large-scale tendencies ufrc,
// vfrc, thfrc, qvfrc. Updates the subsidence first if it depends on time.
class LargeScaleForcing : public Process {
public:
  std::string name() const override { return "large_scale_forcing"; }
  std::string role() const override { return "large_scale_forcing"; }
  void add_tendencies(Model& m) override;
};

// misclibs.F, pdefq: sets values of water species n below qmin to zero and rescales the column, so that its mass stays
void clip_column_mass(Model& m, int n, Real qmin);

// ptype = 0: remove negative water vapour while conserving column mass.
class PositiveVapor : public Process {
public:
  std::string name() const override { return "positive_vapor"; }
  std::string role() const override { return "microphysics"; }
  void adjust(Model& m) override;
};

} // namespace cm1k

#endif
