#ifndef CM1K_NCFILE_HPP
#define CM1K_NCFILE_HPP

// Parallel netCDF files through PnetCDF. Every rank of the communicator makes
// the same calls in the same order; a rank may put or get nothing (count 0).
// All errors throw. Without PnetCDF (CM1K_ENABLE_PNETCDF off) opening a file
// throws, so a run that asks for netCDF never silently writes nothing.

#include "share/cm1k_comm.hpp"
#include "share/cm1k_farray.hpp"

#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace cm1k {

enum class NcType { Float, Double, Int, Int64 };
template <typename T> NcType nctype_of();
template <> inline NcType nctype_of<float>() { return NcType::Float; }
template <> inline NcType nctype_of<double>() { return NcType::Double; }
template <> inline NcType nctype_of<int>() { return NcType::Int; }
template <> inline NcType nctype_of<std::int64_t>() { return NcType::Int64; }

// Name and value pairs for MPI-IO and PnetCDF, e.g. {"striping_factor", "64"}.
using IoHints = std::map<std::string, std::string>;

class NcFile {
public:
  enum class Format {
    Classic,   // CDF-2: every netCDF tool reads it; a variable (one record of it) must be below 4 GiB
    Large      // CDF-5: no such limit; needs netCDF 4.4 (2016) or later
  };
#ifdef CM1K_HAVE_MPI
  // stripes: Lustre stripe count of the new file; 0 keeps the directory's.
  // hints are added to the defaults and replace those of the same name.
  static NcFile create(MPI_Comm comm, const std::string& path, Format f, int stripes = 0, const IoHints& hints = {});
  static NcFile open(MPI_Comm comm, const std::string& path, bool write = false, const IoHints& hints = {});
#endif
  static bool available();   // built with PnetCDF

  NcFile(NcFile&& o) noexcept;
  NcFile& operator=(NcFile&&) = delete;
  NcFile(const NcFile&) = delete;
  // Closes, reporting an error only on stderr: call close() where it matters.
  // While an exception unwinds the file stays open: closing is collective and
  // would hang if the other ranks did not fail.
  ~NcFile();
  void close();

  // definitions: after create() or redef(), until enddef()
  static constexpr std::int64_t unlimited = 0;
  int def_dim(const std::string& name, std::int64_t len);
  int def_var(const std::string& name, NcType t, const std::vector<int>& dims);
  static constexpr int global = -1;   // `var` of a file attribute
  void att(int var, const std::string& name, const std::string& v);
  void att(int var, const std::string& name, const char* v) { att(var, name, std::string(v)); }
  void att(int var, const std::string& name, int v);
  void att(int var, const std::string& name, float v);
  void att(int var, const std::string& name, double v);
  void redef();
  void enddef();

  // inquiries
  std::vector<std::string> var_names() const;
  bool has_var(const std::string& name) const;
  bool has_att(int var, const std::string& name) const;
  int var(const std::string& name) const;
  std::int64_t dim_len(const std::string& name) const;
  std::vector<std::int64_t> shape(int var) const;   // an unlimited dimension counts its records
  NcType type(int var) const;
  std::string att_text(int var, const std::string& name) const;
  double att_double(int var, const std::string& name) const;

  // Collective. start and count in netCDF order (slowest dimension first), or
  // empty for a scalar variable. T may differ from the type in the file.
  template <typename T> void put(int var, const std::vector<std::int64_t>& start, const std::vector<std::int64_t>& count, const T* data);
  template <typename T> void get(int var, const std::vector<std::int64_t>& start, const std::vector<std::int64_t>& count, T* data) const;
  void sync();

private:
  NcFile(int id, std::string path) : m_id(id), m_path(std::move(path)) {}
  void check(int status, const std::string& what) const;
  int m_id = -1;
  std::string m_path;
};

// Rows of the global domain that go into one file: all of them, or a band of
// whole rows of ranks. ranks: the ranks that write it.
struct NcBand {
  int index = 0, count = 1;
  int j0 = 0, ny = 0;        // first row (0-based) and number of rows of the band
  bool last = true;          // holds the northern edge of the domain
#ifdef CM1K_HAVE_MPI
  MPI_Comm comm = MPI_COMM_NULL;
#endif
  // files = 1 gives the whole domain; files may not exceed d.nodey. Collective.
  static NcBand make(const Decomp& d, int files);
  void free();
};

// One rank's part of a horizontally decomposed field: gathers the owned points
// a(1:ni, 1:nj, k1:k2) on the device into a contiguous host buffer and writes
// them. A face on a rank boundary belongs to the rank east or north of it; the
// last face of the domain to the last rank. `record` < 0: no time dimension.
class FieldWriter {
public:
  FieldWriter(const Decomp& d, const NcBand& band) : m_d(d), m_band(band) {}
  void put(NcFile& f, int var, int record, const FArray3& a, Stagger s, int k1, int k2);
  // the same without vertical dimension, from level k of a
  void put_level(NcFile& f, int var, int record, const FArray3& a, int k);
  void put_level(NcFile& f, int var, int record, const FArray2& a);
  // a(1:ni, 1:nj, k1:k2) to host_data() (public for nvcc)
  void gather(const FArray3& a, int ni, int nj, int k1, int k2);
  const Real* host_data() const { return m_host.data(); }
  static constexpr size_t buffer_points = 8u << 20;   // device buffer, unless one level is larger

private:
  Decomp m_d;
  NcBand m_band;
  Kokkos::View<Real*, Device> m_dev;
  Kokkos::View<Real*, Device>::host_mirror_type m_host;
};

} // namespace cm1k

#endif
