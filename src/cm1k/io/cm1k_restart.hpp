#ifndef CM1K_RESTART_HPP
#define CM1K_RESTART_HPP

// Restart files: one CDF-5 (netCDF) file per restart, written and read by all
// ranks together with PnetCDF. See docs/STATE.md, "Restart".
//
// The file holds the owned points of everything that one step hands to the
// next, at working precision, so a run continues with the same bits on any
// number of ranks. Halos are not stored; they are exchanged after reading.
// Every array carries a checksum (attribute "checksum") that depends on each
// bit and each point's global position but not on the decomposition. It is
// verified on reading. Two restart files are equal if these attributes are:
// compare the output of `ncmpidump -h`.

#include "share/cm1k_comm.hpp"

#include <map>
#include <string>
#include <vector>

namespace cm1k {

// How a Process declares the memory it keeps from step to step
// (Process::restart_fields). Each 2-d or 3-d field that it added to the field
// registry must be named once, as carried or as derived, or writing a restart
// throws: a forgotten field would make restarts silently inexact.
class RestartFields {
public:
  struct Carried { std::string name; unsigned halo; };

  // Stored in the file. `halo` (HaloFaces: kFaces, kAll) is the one-layer halo
  // that must be valid after a restart; 0 for none.
  void carry(const std::string& name, unsigned halo = 0) { m_carried.push_back({name, halo}); }
  // Not stored: recomputed in initialize(), or before its next use.
  void derived(const std::string& name) { m_derived.push_back(name); }
  // A number that is the same on all ranks, e.g. the time of the next
  // radiation call. `value` is read when writing and set when restarting.
  void scalar(const std::string& name, double* value) { m_scalars.emplace_back(name, value); }

  const std::vector<Carried>& carried() const { return m_carried; }
  const std::vector<std::string>& derived() const { return m_derived; }
  const std::vector<std::pair<std::string, double*>>& scalars() const { return m_scalars; }

private:
  std::vector<Carried> m_carried;
  std::vector<std::string> m_derived;
  std::vector<std::pair<std::string, double*>> m_scalars;
};

// Name and value pairs for MPI-IO and PnetCDF, e.g. {"striping_factor", "64"}.
// Those given here replace the defaults in cm1k_restart.cpp.
using IoHints = std::map<std::string, std::string>;

struct RestartStats {
  double bytes = 0;            // array data, all ranks
  double seconds = 0;          // whole call, including checksums and the close
  double io_seconds = 0;       // inside PnetCDF (largest over ranks)
};

// true if this build can write and read restart files (CM1K_ENABLE_PNETCDF)
bool restart_files_available();

} // namespace cm1k

#endif
