#ifndef CM1K_RESTART_HPP
#define CM1K_RESTART_HPP

// Restart files: one CDF-5 (netCDF) file per restart, or several with a band of
// rows each, written and read by all ranks together with PnetCDF. See
// docs/STATE.md, "Restart".
//
// The file holds the owned points of everything that one step hands to the
// next, at working precision, so a run continues with the same bits on any
// number of ranks. Halos are not stored; they are exchanged after reading.
// Every array carries a checksum (attribute "checksum") that depends on each
// bit and each point's global position but not on the decomposition. It is
// verified on reading. Two restart files are equal if these attributes are:
// compare the output of `ncmpidump -h`.

#include "io/cm1k_background.hpp"
#include "io/cm1k_ncfile.hpp"
#include "share/cm1k_comm.hpp"

#include <cstdint>
#include <functional>
#include <set>
#include <string>
#include <vector>

namespace cm1k {

// One point's part of a field's checksum. i, j, k count from 1 over the whole domain; nx, ny: its points + 1
KOKKOS_INLINE_FUNCTION std::uint64_t restart_point_hash(Real x, std::uint64_t i, std::uint64_t j, std::uint64_t k, std::uint64_t nx, std::uint64_t ny) {
  std::uint64_t v = Kokkos::bit_cast<std::uint64_t>(double(x));
  v ^= (i + nx*(j + ny*k))*0x9E3779B97F4A7C15ull;
  v = (v ^ (v >> 30))*0xBF58476D1CE4E5B9ull;   // splitmix64
  v = (v ^ (v >> 27))*0x94D049BB133111EBull;
  return v ^ (v >> 31);
}

// How a Process declares the memory it keeps from step to step
// (Process::restart_fields). Each field that it added to the field registry in
// initialize() must be named once, as carried or as derived, or writing a restart
// throws: a forgotten field would make restarts silently inexact.
class RestartFields {
public:
  struct Carried { std::string name; unsigned halo; };

  // Stored in the file. `halo` (HaloFaces: kFaces, kAll) is the one-layer halo
  // that must be valid after a restart; 0 for none.
  void carry(const std::string& name, unsigned halo = 0) { m_carried.push_back({name, halo}); }
  // The same for a field that the run can do without, such as an average for
  // output. A file that lacks it leaves the field as initialize() set it, and a
  // run without this field can read a file that has it.
  void optional_carry(const std::string& name, unsigned halo = 0) { carry(name, halo); m_optional.insert(name); }
  // Not stored: recomputed in initialize(), or before its next use.
  void derived(const std::string& name) { m_derived.push_back(name); }
  // A number that is the same on all ranks, e.g. the time of the next
  // radiation call. `value` is read when writing and set when restarting.
  void scalar(const std::string& name, double* value) { m_scalars.emplace_back(name, value); m_dumpable = false; }
  // The same, if initialize() can also find the value without a restart file:
  // a state dump (Model::write_dump), which holds no scalars, is then allowed
  void scalar_or_found(const std::string& name, double* value) { m_scalars.emplace_back(name, value); }
  // The same; a file that lacks it (from an older version) leaves `value` alone
  void optional_scalar(const std::string& name, double* value) { scalar_or_found(name, value); m_optional_scalar.insert(name); }
  bool optional_scalar(const std::string& name) const { return m_optional_scalar.count(name) > 0; }
  bool optional(const std::string& name) const { return m_optional.count(name) > 0; }
  bool dumpable() const { return m_dumpable; }

  const std::vector<Carried>& carried() const { return m_carried; }
  const std::vector<std::string>& derived() const { return m_derived; }
  const std::vector<std::pair<std::string, double*>>& scalars() const { return m_scalars; }

private:
  std::vector<Carried> m_carried;
  std::vector<std::string> m_derived;
  std::vector<std::pair<std::string, double*>> m_scalars;
  std::set<std::string> m_optional, m_optional_scalar;
  bool m_dumpable = true;
};

struct RestartStats {
  double bytes = 0;            // array data, all ranks
  double seconds = 0;          // whole call, including checksums and the close
  double io_seconds = 0;       // copies to the host and PnetCDF (largest over ranks)
  bool background = false;     // the files are still being written; `seconds` is what the model waited
  std::vector<std::string> changed;   // reading: options that differ from the run that wrote the file
};

struct RestartOptions {
  IoHints hints;
  int files = 1;                                      // more: PATH_part0000.nc ... instead of PATH.nc, at most one per row of ranks
  std::function<void(const RestartStats&)> done;      // called when the files are complete, by the thread that wrote them
#ifdef CM1K_HAVE_MPI
  IoQueue* queue = nullptr;                           // write in the background, if there is memory for it
#endif
};
// File name of one part: restart_00000100.nc becomes restart_00000100_part0000.nc.
// Model::load_restart takes the name without the part.
std::string restart_part(const std::string& path, int part);

// true if this build can write and read restart files (CM1K_ENABLE_PNETCDF)
bool restart_files_available();

} // namespace cm1k

#endif
