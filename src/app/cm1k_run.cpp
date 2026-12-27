// The model: reads a CM1 namelist, builds the initial state, runs the time
// loop and writes CM1's netCDF output and a text log of statistics.
//
//   cm1k_run <namelist.input> [options]
//     --out DIR          output directory (default: output)
//     --set name=value   override a namelist variable (repeatable)
//     --input-dir DIR    where the input files of the case are (input_sounding, input_grid_z,
//                        lsforce_tv.dat, ...; default: next to the namelist)
//     --steps N          stop after step N (default: timax, or run_time if > 0)
//     --dump             write the full state every tapfrq seconds and at the
//                        end (DIR/dump, cm1dump format, one tree per rank)
//     --restart DIR N    start from step N of such a dump instead of t = 0
//     --restart-file F   continue from restart file F, on any number of ranks (of a
//                        restart in several files: the name without _partNNNN)
//     --refine F         start at t = 0 from restart file F of a coarser run of the
//                        same case (init/cm1k_refine.hpp)
//     --restart-files N  split every restart into N files (bands of rows)
//     --background-io    write files while the model runs on, if the nodes have
//                        the memory for a copy of what is written
//     --io-hint K=V      MPI-IO or PnetCDF hint for restart files and snapshots (repeatable)
//     --member N         ensemble member N: other random perturbations (N > 0)
//     --checksum         print the state checksum with every statistics line
//     --files N          split every snapshot into N files (bands of rows)
//     --stripes N        Lustre stripe count of the snapshot files (default: one
//                        per GB, at most 4 per node and 128)
//     --write-now        write all output for the starting state after a
//                        restart too (it is always written at t = 0); between
//                        output times the snapshot is cm1out_step_NNNNNNNN.nc
//     --no-first-snapshot  no snapshot at t = 0
//     --no-netcdf        text output only
//
// Output, with the namelist's intervals (docs/reports/06_io.md):
//   DIR/stats.txt               every statfrq s: extremes, Courant number, mass
//   DIR/cm1out_stats.nc         every statfrq s: CM1's statistics file
//   DIR/cm1out_diag.nc          every diagfrq s: CM1's profiles
//   DIR/cm1out_NNNNNN.nc        every tapfrq s: CM1's 2-d and 3-d fields
//   DIR/profiles_NNNNNN.txt     every diagfrq s, without netCDF: means and variances
//   DIR/restart_NNNNNNNN.nc     every rstfrq s and at the end if rstfrq > 0
//                               (needs a build with CM1K_ENABLE_PNETCDF)
//   DIR/parcels_NNNNNNNN.bin    every tapfrq s, with iprcl = 1 (driver/cm1k_parcels.hpp)
//   DIR/dump/...                with --dump
//   DIR/cm1k.lock               held while the run writes: a second run into DIR stops
// The text files start with a header line that names the columns.

#include "driver/cm1k_diag.hpp"
#include "driver/cm1k_parcels.hpp"
#include "init/cm1k_init.hpp"
#include "init/cm1k_refine.hpp"
#include "io/cm1k_output.hpp"
#include "radiation/cm1k_radiation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>

#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>

using namespace cm1k;

namespace {

const Radiation* radiation(const Model& m) {
  for (const auto& p : m.processes())
    if (const auto* r = dynamic_cast<const Radiation*>(p.get())) return r;
  return nullptr;
}

struct File {
  FILE* f = nullptr;
  File(const std::string& path, const char* mode) : f(std::fopen(path.c_str(), mode)) {
    if (!f) throw std::runtime_error("cm1k_run: cannot write " + path);
  }
  ~File() { if (std::fclose(f)) std::fprintf(stderr, "cm1k_run: write error in a text output file\n"); }
  File(const File&) = delete;
  File& operator=(const File&) = delete;
};

void write_profiles(const Model& m, const std::string& dir) {
  const Profiles p = horizontal_profiles(m);   // collective
  if (m.decomp().myid != 0) return;
  char name[64];
  std::snprintf(name, sizeof name, "/profiles_%06d.txt", m.nstep());
  File out(dir + name, "w");
  std::fprintf(out.f, "# step %d time %.6f s; from wpwp_zf on at zf, the others at zh\n", m.nstep(), m.mtime());
  std::fprintf(out.f, "# k zh zf u v th qv prs rho upup_zh vpvp_zh wpwp_zf upwp_lin vpwp_lin wpthp_lin wpqvp_lin\n");
  const auto zh = m.grid().zh.to_host(), zf = m.grid().zf.to_host();
  for (int k = 1; k <= m.config().nz; ++k) {
    std::fprintf(out.f, "%d %.6g %.6g", k, double(zh(k)), double(zf(k)));
    for (const auto* a : {&p.u, &p.v, &p.th, &p.qv, &p.prs, &p.rho, &p.upup_zh, &p.vpvp_zh, &p.wpwp_zf, &p.upwp_lin, &p.vpwp_lin,
                          &p.wpthp_lin, &p.wpqvp_lin})
      std::fprintf(out.f, " %.10e", (*a)[k - 1]);
    std::fprintf(out.f, "\n");
  }
}

// cm1.F stops at a Courant number of 1.5; a NaN gives infinity.
void check_courant(const Model& m, double c) {
  if (!(c < 1.5)) throw std::runtime_error("cm1k_run: stopped, Courant number " + std::to_string(c) + " at step " + std::to_string(m.nstep()));
}

int run(int argc, char** argv) {
  std::string nml, out = "output", restart, restart_file, refine;
  IoHints hints;
  std::vector<std::pair<std::string, std::string>> sets;
  int last_step = -1, restart_step = 0, member = 0;
  bool dump = false, sums = false, netcdf = NcFile::available(), write_now = false, first_snapshot = true;
  OutputOptions options;
  RestartOptions ropt;
  bool background = false;
  for (int n = 1; n < argc; ++n) {
    const std::string a = argv[n];
    auto next = [&]() -> std::string {
      if (n + 1 >= argc) throw std::runtime_error("cm1k_run: " + a + " needs a value");
      return argv[++n];
    };
    if (a == "--out") out = next();
    else if (a == "--steps") last_step = std::stoi(next());
    else if (a == "--dump") dump = true;
    else if (a == "--checksum") sums = true;
    else if (a == "--member") member = std::stoi(next());
    else if (a == "--files") options.files = std::stoi(next());
    else if (a == "--restart-files") ropt.files = std::stoi(next());
    else if (a == "--background-io") background = true;
    else if (a == "--stripes") options.stripes = std::stoi(next());
    else if (a == "--write-now") write_now = true;
    else if (a == "--no-first-snapshot") first_snapshot = false;
    else if (a == "--no-netcdf") netcdf = false;
    else if (a == "--restart") { restart = next(); restart_step = std::stoi(next()); }
    else if (a == "--restart-file") restart_file = next();
    else if (a == "--refine") refine = next();
    else if (a == "--io-hint") {
      const std::string kv = next();
      const auto eq = kv.find('=');
      if (eq == std::string::npos) throw std::runtime_error("cm1k_run: --io-hint needs name=value");
      hints[kv.substr(0, eq)] = kv.substr(eq + 1);
      options.hints = hints;
    }
    else if (a == "--input-dir") sets.emplace_back("input_dir", "'" + next() + "'");
    else if (a == "--set") {
      const std::string kv = next();
      const auto eq = kv.find('=');
      if (eq == std::string::npos) throw std::runtime_error("cm1k_run: --set needs name=value");
      sets.emplace_back(kv.substr(0, eq), kv.substr(eq + 1));
    } else if (a.rfind("--", 0) == 0 || !nml.empty()) throw std::runtime_error("cm1k_run: unknown argument " + a);
    else nml = a;
  }
  if (nml.empty()) throw std::runtime_error("usage: cm1k_run <namelist.input> [--out DIR] [--input-dir DIR] [--set name=value] [--steps N] [--dump] [--restart DIR N | --restart-file F | --refine F] [--io-hint K=V] [--checksum] [--member N] [--files N] [--restart-files N] [--background-io] [--stripes N] [--write-now] [--no-first-snapshot] [--no-netcdf]");

  if (!restart.empty() && !restart_file.empty()) throw std::runtime_error("cm1k_run: --restart and --restart-file exclude each other");
  if (!refine.empty() && !(restart.empty() && restart_file.empty())) throw std::runtime_error("cm1k_run: --refine starts a new run; it excludes --restart and --restart-file");
  const bool cold = restart.empty() && restart_file.empty();

  Namelist nl = Namelist::from_file(nml);
  for (const auto& [k, v] : sets) {
    if (!nl.has(k) && (k.find('(') != std::string::npos || !Namelist::known(k))) throw std::runtime_error("cm1k_run: --set " + k + ": neither CM1 nor cm1k has such a variable");
    nl.set(k, v);
  }
  const Config cfg = Config::from_namelist(nl);
#ifdef CM1K_HAVE_MPI
  const Decomp d = Decomp::make(MPI_COMM_WORLD, cfg.nx, cfg.ny, cfg.nodex);
#else
  const Decomp d = Decomp::layout(1, 0, cfg.nx, cfg.ny, cfg.nodex);
#endif
  const bool root = d.myid == 0;
  if (root) {
    std::printf("cm1k: %d x %d x %d points, dx %g dy %g dz %g m, dt %g s; %d x %d ranks, %d-byte reals, %s\n", cfg.nx, cfg.ny, cfg.nz,
                double(cfg.dx), double(cfg.dy), double(cfg.dz), double(cfg.dtl), d.nodex, d.nodey, int(sizeof(Real)), ExeSpace::name());
    if (cfg.adapt_dt == 1 && cfg.cfl_sum > 0) std::printf("time step: adaptive, sum of the Courant numbers up to cfl_sum = %g\n", double(cfg.cfl_sum));
    else if (cfg.adapt_dt == 1) std::printf("time step: adaptive, sum of the Courant numbers not limited (cfl_sum = 0, CM1's old rule)\n");
    std::filesystem::create_directories(out);
  }
  // One run per directory: two would write the same files at once and leave
  // records of the other in them (issue 40). The lock goes with the process.
  int locked = 1;
  if (root) {
    static int fd = -1;
    fd = ::open((out + "/cm1k.lock").c_str(), O_RDWR | O_CREAT, 0644);
    locked = fd >= 0 && ::flock(fd, LOCK_EX | LOCK_NB) == 0;
  }
#ifdef CM1K_HAVE_MPI
  MPI_Bcast(&locked, 1, MPI_INT, 0, MPI_COMM_WORLD);
#endif
  if (!locked) throw std::runtime_error("cm1k_run: another run is writing to " + out + " (it holds " + out + "/cm1k.lock)");
#ifdef CM1K_HAVE_MPI
  MPI_Barrier(MPI_COMM_WORLD);   // all may write to `out` from here on
#endif

  Kokkos::Timer clock;
  ropt.hints = hints;
#ifdef CM1K_HAVE_MPI
  std::unique_ptr<IoQueue> queue;
  if (background && !IoQueue::possible()) {
    if (root) std::printf("cm1k_run: WARNING: --background-io needs an MPI library with MPI_THREAD_MULTIPLE\n");
  } else if (background) options.queue = ropt.queue = (queue = std::make_unique<IoQueue>(d.comm)).get();
#endif
  if (ropt.files < 1 || ropt.files > d.nodey) throw std::runtime_error("cm1k_run: --restart-files must be 1 to " + std::to_string(d.nodey) + ", the rows of ranks");
  Model m(cfg, d);
  // the terms of the sub-grid scheme stay in memory only if the namelist wants them
  m.add_default_processes(netcdf && (nl.geti("output_nm", 0) > 0 || nl.geti("output_def", 0) > 0 || nl.geti("output_dissten", 0) > 0), netcdf && nl.geti("output_cn2", 0) > 0);
  for (const auto& p : m.processes())
    if (auto* q = dynamic_cast<Parcels*>(p.get())) q->directory = out;
  m.require_complete();   // before the work of building a state that cannot be run
  auto report = [&](const char* what, const std::string& path, const RestartStats& s) {
    if (root) std::printf("%s %s: %.3f GB in %.2f s (%.2f GB/s), %.2f s in copies and the I/O library (%.2f GB/s)\n", what, path.c_str(), s.bytes*1e-9, s.seconds,
                          s.bytes*1e-9/s.seconds, s.io_seconds, s.bytes*1e-9/s.io_seconds);
    if (root) for (const auto& x : s.changed) std::printf("cm1k_run: WARNING: changed since the restart file was written: %s\n", x.c_str());
  };
  if (member < 0 || (member > 0 && !cold)) throw std::runtime_error("cm1k_run: --member needs N > 0 and a start from t = 0");
  if (cold) {
    InitConfig ic = InitConfig::from_namelist(nl, cfg);
    ic.member = member;
    if (refine.empty()) initialize_case(m, ic);
    else {
      const auto s = refine_case(m, ic, refine, hints);
      if (root) {
        std::printf("refined %s: %d x %d x %d points at %.2f s, %d x %d times finer, in %.2f s\n", refine.c_str(), s.nx, s.ny, s.nz, s.mtime, s.rx, s.ry, s.seconds);
        std::printf("  %-8s %15s %15s %15s %15s %10s\n", "field", "coarse mean", "fine mean", "coarse max", "fine max", "scaled by");
        for (const auto& f : s.fields) std::printf("  %-8s %15.7e %15.7e %15.7e %15.7e %10.6f\n", f.name.c_str(), f.coarse_mean, f.mean, f.coarse_max, f.max, f.scale);
      }
    }
    if (const int n = saturated_levels(m.constants(), m.grid()); root && n > 0 && !cfg.sounding.empty() && !cfg.sounding.thetal_qt)
      std::printf("cm1k_run: WARNING: the sounding (theta and vapour) is saturated at %d levels; the run starts without cloud water there. "
                  "A sounding in theta_l and total water (snd_thl_qt = 1) can hold a cloud\n", n);
  }
  else if (!restart_file.empty()) report("read", restart_file, m.load_restart(restart_file, hints));
  else m.load_dump(restart, restart_step);
  Kokkos::fence();
  if (const auto* r = radiation(m); r && root) for (const auto& w : r->warnings(m)) std::printf("cm1k_run: WARNING: %s\n", w.c_str());
  if (root) std::printf("initial state in %.2f s; dry mass %.17g kg/m2 x points; %d acoustic steps\n", clock.seconds(), m.dyn().mass1(), m.nsound());

  const double dt = m.dt(), timax = cfg.end_time(m.mtime());
  double rstfrq = cfg.rstfrq;
  if (rstfrq > 0 && !restart_files_available()) {
    if (root) std::printf("cm1k_run: WARNING: rstfrq = %g, but this build cannot write restart files (CM1K_ENABLE_PNETCDF)\n", rstfrq);
    rstfrq = 0;
  }
  if (rstfrq > 0) m.restart_checksums();   // an incomplete Process::restart_fields stops the run now, not after hours

  std::unique_ptr<Output> nc;
  if (netcdf) {
    nc = std::make_unique<Output>(m, nl, out, options);
    if (root && !nc->missing().empty()) {
      std::printf("switched on in the namelist, but not available for the snapshots:");
      for (const auto& n : nc->missing()) std::printf(" %s", n.c_str());
      std::printf("\n");
    }
  }
  // wall time of each kind of output, for the last line
  struct Cost { double seconds = 0; int n = 0; } cost_stat, cost_prof, cost_snap, cost_maps, cost_hf;
  auto timed = [](Cost& c, const auto& write) {
    Kokkos::fence();
    Kokkos::Timer t;
    write();
    c.seconds += t.seconds();
    ++c.n;
  };
  if (nc && root) nc->on_snapshot = [&nc](const std::string& f, double s, bool in_background) {
    std::printf("wrote %s: %.3f GB in %.2f s (%.2f GB/s)%s\n", f.c_str(), nc->bytes() / 1e9, s, nc->bytes() / 1e9 / s, in_background ? " in the background" : "");
    std::fflush(stdout);
  };
  auto snapshot = [&](bool scheduled) { timed(cost_snap, [&] { nc->write_snapshot(scheduled); }); };
  auto maps = [&] { timed(cost_maps, [&] { nc->write_maps(); }); };
  auto hifrq = [&] { timed(cost_hf, [&] { nc->write_hifrq(); }); };
  auto profiles = [&] { timed(cost_prof, [&] { if (nc) nc->write_profiles(); else write_profiles(m, out); }); };

  if (root && (cold || !std::filesystem::exists(out + "/stats.txt"))) {
    File f(out + "/stats.txt", "w");
    std::fprintf(f.f, "# step time umax umin vmax vmin wmax wmin thpmax thpmin ppimax ppimin qvmax qvmin cflmax dry_mass_error\n");
  }
  else if (root) {   // drop what the earlier run wrote after the restart time
    std::ifstream in(out + "/stats.txt");
    std::string line, keep;
    const double tol = 0.1 * dt;
    while (std::getline(in, line)) {
      std::istringstream x(line);
      double step, time;
      if (line[0] == '#' || ((x >> step >> time) && time <= m.mtime() + tol && (!write_now || time < m.mtime() - tol))) keep += line + "\n";
    }
    in.close();
    File f(out + "/stats.txt", "w");
    std::fputs(keep.c_str(), f.f);
  }
  double step_seconds = 0;   // since the last statistics line
  int steps = 0;
  double total = 0;
  long long total_steps = 0;
  // A NaN in a water species can stay invisible: the solver's max(0, q) turns it into 0 next door
  int checked = -1;
  auto check_finite = [&] {
    checked = m.nstep();
    if (const auto bad = m.nonfinite(); !bad.empty()) throw std::runtime_error("cm1k_run: stopped at step " + std::to_string(m.nstep()) + ", NaN or infinite: " + bad);
  };
  auto statistics = [&] {
    check_finite();
    const Stats s = domain_stats(m);
    const std::uint64_t sum = sums ? m.checksum() : 0;
    if (root) {
      File f(out + "/stats.txt", "a");
      std::fprintf(f.f, "%d %.6f", m.nstep(), m.mtime());
      for (double x : {s.umax, s.umin, s.vmax, s.vmin, s.wmax, s.wmin, s.thpmax, s.thpmin, s.ppimax, s.ppimin, s.qvmax, s.qvmin, s.cflmax, s.mass_error})
        std::fprintf(f.f, " %.9e", x);
      std::fprintf(f.f, "\n");
      std::printf("step %7d  time %10.2f s  cfl %.3f  w %+.3f %+.3f m/s  th' %+.3f %+.3f K  mass %+.1e", m.nstep(), m.mtime(), s.cflmax, s.wmin, s.wmax,
                  s.thpmin, s.thpmax, s.mass_error);
      if (steps) std::printf("  %.4f s/step", step_seconds / steps);
      if (sums) std::printf("  checksum %016llx", (unsigned long long)sum);
      std::printf("\n");
      std::fflush(stdout);
    }
    if (nc) timed(cost_stat, [&] { nc->write_statistics(); });
    total += step_seconds; total_steps += steps;
    step_seconds = 0; steps = 0;
    check_courant(m, s.cflmax);
  };

  // With a fixed step: a warning, at most once in 100 steps, when the scheme is unstable in the present wind
  int warned = -100;
  auto check_sum = [&] {
    if (cfg.adapt_dt == 1 || m.nstep() - warned < 100) return;
    const double sum = m.dyn().courant_sum(m.dt());
    if (!(sum > double(cfg.cfl_sum_unstable))) return;
    warned = m.nstep();
    if (root) std::printf("cm1k_run: WARNING: step %d: the time step of %g s may be too long for the advection scheme: sum of the Courant numbers %.3f, unstable above %g. "
                          "Use a smaller dtl, or adapt_dt = 1\n", m.nstep(), m.dt(), sum, double(cfg.cfl_sum_unstable));
  };

  int last_restart = m.nstep();
  auto write_restart = [&] {
    if (m.nstep() != checked) check_finite();
    char name[64];
    std::snprintf(name, sizeof name, "/restart_%08d.nc", m.nstep());
    const std::string path = out + name;
    ropt.done = [root, path, &report](const RestartStats& s) {
      if (!s.background) report("wrote", path, s);
      else if (root) {
        std::printf("wrote %s: %.3f GB in %.2f s (%.2f GB/s) in the background; the model waited %.2f s\n", path.c_str(), s.bytes*1e-9, s.io_seconds, s.bytes*1e-9/s.io_seconds, s.seconds);
        std::fflush(stdout);
      }
    };
    m.write_restart(path, ropt);
    last_restart = m.nstep();
  };
  int last_dump = restart.empty() ? -1 : restart_step;
  auto write_dump = [&] { m.write_dump(out + "/dump"); last_dump = m.nstep(); };
  if (cold || write_now) {
    statistics();
    if (cfg.diagfrq > 0) profiles();
    if (nc && cfg.tapfrq > 0 && first_snapshot) snapshot(nc->at_output_time());
    if (nc && cold && cfg.maps_frq > 0) maps();
    if (nc && cold && cfg.hifrqfrq > 0) hifrq();
    if (dump && cold) write_dump();
  }
  warned = m.nstep() - 100;
  check_sum();
  bool fresh = true;   // statistics for this step written
  while (last_step >= 0 ? m.nstep() < last_step : m.mtime() < timax) {
    Kokkos::fence();
    Kokkos::Timer t;
    m.step();
    Kokkos::fence();
    step_seconds += t.seconds();
    ++steps;
    fresh = false;
#ifdef CM1K_HAVE_MPI
    if (queue) queue->check();      // an error in the background stops the run
#endif
    const auto& t_now = m.time();
    const bool do_tape = t_now.due(TimeControl::Tape), do_dump = dump && do_tape, do_restart = rstfrq > 0 && t_now.due(TimeControl::Restart);
    if (t_now.adaptive()) check_courant(m, t_now.last_cfl());
    if (t_now.due(TimeControl::Stat)) { statistics(); fresh = true; }
    else if (!t_now.adaptive() && (do_tape || do_restart || m.nstep() % 10 == 0)) check_courant(m, m.dyn().courant(m.dt()));
    if (m.nstep() % 10 == 0) check_sum();
    if (t_now.due(TimeControl::Diag)) profiles();
    if (do_tape && nc) snapshot(true);
    if (nc && nc->maps_due()) maps();
    if (nc && t_now.due(TimeControl::Hifrq)) hifrq();
    if (do_dump) write_dump();
    if (do_restart) write_restart();
  }
  if (!fresh) statistics();
  if (sums && restart_files_available()) {   // everything in a restart file, not only the prognostic fields
    std::uint64_t all = 0;
    for (const auto& [n, x] : m.restart_checksums()) for (const char ch : n + "=" + std::to_string(x)) all = (all ^ std::uint64_t((unsigned char)ch))*0x100000001B3ull;   // FNV-1a
    if (root) std::printf("checksum of the whole restart state %016llx\n", (unsigned long long)all);
  }
  if (dump && last_dump != m.nstep()) write_dump();
  if (rstfrq > 0 && last_restart != m.nstep()) write_restart();
#ifdef CM1K_HAVE_MPI
  if (queue) {
    Kokkos::Timer t;
    queue->wait();
    MPI_Barrier(d.comm);
    if (root) std::printf("waited %.2f s at the end for output in the background\n", t.seconds());
  }
#endif
  if (root && nc)
    std::printf("netCDF output: statistics %d x %.3f s, profiles %d x %.3f s, snapshots %d x %.3f s, maps %d x %.3f s, hf files %d x %.3f s\n", cost_stat.n, cost_stat.seconds / std::max(cost_stat.n, 1),
                cost_prof.n, cost_prof.seconds / std::max(cost_prof.n, 1), cost_snap.n, cost_snap.seconds / std::max(cost_snap.n, 1),
                cost_maps.n, cost_maps.seconds / std::max(cost_maps.n, 1), cost_hf.n, cost_hf.seconds / std::max(cost_hf.n, 1));
  if (root)
    std::printf("cm1k: finished at step %d, %.2f s; %lld steps in %.2f s (%.4f s/step, %.3e point-steps/s), %.2f s in all\n", m.nstep(), m.mtime(),
                total_steps, total, total_steps ? total / double(total_steps) : 0.0,
                total > 0 ? double(cfg.nx) * cfg.ny * cfg.nz * double(total_steps) / total : 0.0, clock.seconds());
  if (const auto* r = radiation(m)) {
    double mine = r->calls() > 0 ? r->seconds() / r->calls() : 0.0, most = 0, all = 0;
    most = all = mine;
#ifdef CM1K_HAVE_MPI
    MPI_Reduce(&mine, &most, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&mine, &all, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
#endif
    if (root) std::printf("radiation: %d calls of %.4f s, %.4f s on the slowest rank (one call is part of the initial state), blocks of %d columns\n",
                          r->calls(), all / d.numprocs, most, r->block_columns());
  }
  return 0;
}

} // namespace

int main(int argc, char** argv) {
#ifdef CM1K_HAVE_MPI
  // Several threads only if they are used: the MPI library then locks every call
  bool threads = false;
  for (int n = 1; n < argc; ++n) threads = threads || !std::strcmp(argv[n], "--background-io");
  int provided = 0;
  MPI_Init_thread(&argc, &argv, threads ? MPI_THREAD_MULTIPLE : MPI_THREAD_SINGLE, &provided);
#endif
  int rc = 1;
  {
    Kokkos::ScopeGuard guard(argc, argv);
    try {
      rc = run(argc, argv);
    } catch (const std::exception& e) {
      std::fflush(stdout);
      std::fprintf(stderr, "%s\n", e.what());
#ifdef CM1K_HAVE_MPI
      MPI_Abort(MPI_COMM_WORLD, 1);
#endif
    }
  }
#ifdef CM1K_HAVE_MPI
  MPI_Finalize();
#endif
  return rc;
}
