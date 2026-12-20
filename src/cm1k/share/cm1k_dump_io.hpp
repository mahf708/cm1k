#ifndef CM1K_DUMP_IO_HPP
#define CM1K_DUMP_IO_HPP

#include "cm1k_farray.hpp"

#include <map>
#include <string>
#include <vector>

namespace cm1k {

// Reader/writer for the raw reference dumps written by cm1dump.F
// (CM1_DUMP_DIR=... ./cm1.exe) and by cm1k itself.
//
//   <dir>/step_NNNNNN/index.txt   "#step_time <nstep> <mtime>", other "#"
//                                 lines, then one line per array:
//                                 name kind ndims lb1 ub1 ...
//   <dir>/step_NNNNNN/<name>.bin  raw reals of <kind> bytes (4 or 8), Fortran
//                                 order, halos included
//
// A run on several ranks writes one such tree per rank, <dir>/rank_RRRR/.
struct DumpEntry {
  std::string name;
  int kind = 8;
  std::vector<int> lb, ub;
  size_t size() const {
    size_t n = 1;
    for (size_t d = 0; d < lb.size(); ++d) n *= size_t(ub[d] - lb[d] + 1);
    return n;
  }
};

class DumpReader {
public:
  explicit DumpReader(const std::string& step_dir);
  int nstep() const { return m_nstep; }
  double mtime() const { return m_mtime; }
  bool has(const std::string& name) const { return m_entries.count(name) > 0; }
  // dry-air mass at the start and at this step (apmasscon = 1)
  double mass1() const { return m_mass1; }
  double mass2() const { return m_mass2; }
  // the "#decomp" line of a dump from several ranks: nodex nodey myi myj myi1
  // myi2 myj1 myj2; empty if there is none
  const std::vector<int>& decomp() const { return m_decomp; }
  // the "#time_control" line of cm1k's own dumps (TimeControl::pack)
  const std::vector<double>& time_control() const { return m_time_control; }
  // True for cm1k's own dumps, written after the surface layer and sub-grid
  // scheme of that step. The Fortran dumps its state before them.
  bool after_diagnose() const { return m_after_diagnose; }
  const DumpEntry& entry(const std::string& name) const;
  std::vector<std::string> names() const;
  int kind(const std::string& name) const { return entry(name).kind; }

  // Read into a host array with the dumped bounds.
  std::vector<double> read_raw(const std::string& name) const;
  template <int Rank> FArray<Rank, HostSpace> read_host(const std::string& name) const;
  // Read and copy to device; `dst` must have the same bounds as the dump.
  // Values are converted to Real; check kind() when they must be exact.
  template <int Rank> void read_into(const std::string& name, const FArray<Rank>& dst) const;

  // <root>/step_NNNNNN[.<stage>], or <root>/rank_RRRR/step_NNNNNN[.<stage>]
  // when the dump under <root> is from several ranks.
  static std::string step_dir(const std::string& root, int nstep, const std::string& stage = "", int rank = 0);
  static bool multi_rank(const std::string& root);

private:
  std::string m_dir;
  int m_nstep = 0;
  double m_mtime = 0;
  double m_mass1 = 0, m_mass2 = 0;
  std::vector<int> m_decomp;
  std::vector<double> m_time_control;
  bool m_after_diagnose = false;
  std::map<std::string, DumpEntry> m_entries;
};

class DumpWriter {
public:
  DumpWriter(const std::string& step_dir, int nstep, double mtime);
  template <int Rank> void write(const std::string& name, const FArray<Rank>& a);
  // an extra "#..." line of index.txt (call before the first write)
  void comment(const std::string& line);
  // Writes index.txt, after all arrays: a dump without it is incomplete and
  // cannot be read. write() and close() throw if the file system fails.
  void close();
private:
  std::string m_dir;
  std::string m_index;
};

// Max abs and max relative (to max |ref|) differences between two host arrays.
struct DiffStats {
  double max_abs = 0, ref_max = 0, rel = 0;
  std::vector<int> where; // Fortran indices of max abs difference
};
template <int Rank>
DiffStats diff(const FArray<Rank, HostSpace>& a, const FArray<Rank, HostSpace>& ref,
               const std::array<int, Rank>& lo, const std::array<int, Rank>& hi);

} // namespace cm1k

#endif
