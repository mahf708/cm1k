#ifndef CM1K_NCFILE_HPP
#define CM1K_NCFILE_HPP

// Parallel netCDF files through PnetCDF. Every rank of the communicator makes
// the same calls in the same order; a rank may put or get nothing (count 0).
// All errors throw. Without PnetCDF (CM1K_ENABLE_PNETCDF off) opening a file
// throws, so a run that asks for netCDF never silently writes nothing.

#include "share/cm1k_comm.hpp"
#include "share/cm1k_farray.hpp"

#include <algorithm>
#include <cstdint>
#include <map>
#include <memory>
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

// Lustre stripes (16 MiB each) of a new file: one per GB, at most 4 per node and
// 128. Measured on Perlmutter and Frontier (docs/reports/05_restart.md and
// 10_scaling.md): more stripes than the nodes can feed are slower. Collective.
#ifdef CM1K_HAVE_MPI
int default_stripes(double bytes, MPI_Comm comm);
#endif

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
  static NcFile none() { return NcFile(-1, ""); }   // no file: for a FieldWriter that collects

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
  // Collective, in one call: several boxes of a field, one after the other in `data`. They must not overlap; none is allowed too
  struct Box { std::vector<std::int64_t> start, count; };
  void get_boxes(int var, const std::vector<Box>& boxes, Real* data) const;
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
// (1:ni, 1:nj, k1:k2) on the device into a contiguous host buffer and writes
// them. A face on a rank boundary belongs to the rank east or north of it; the
// last face of the domain to the last rank. `record` < 0: no time dimension.
// The field is an FArray3 or any device function (i, j, k) -> Real.
class FieldWriter {
public:
  FieldWriter(const Decomp& d, const NcBand& band) : m_d(d), m_band(band) {}
  template <typename F>
  void put(NcFile& f, int var, int record, const F& a, Stagger s, int k1, int k2) {
    const int ni = m_d.ni + (s == Stagger::U && m_d.myi == m_d.nodex), nj = m_d.nj + (s == Stagger::V && m_d.myj == m_d.nodey);
    gather(a, ni, nj, k1, k2);
    write(f, var, record, ni, nj, k2 - k1 + 1);
  }
  // the same without vertical dimension: a(i, j, k) at one level k
  template <typename F>
  void put_level(NcFile& f, int var, int record, const F& a, int k) {
    gather(a, m_d.ni, m_d.nj, k, k);
    write(f, var, record, m_d.ni, m_d.nj, 0);
  }
  void put_level(NcFile& f, int var, int record, const FArray2& a) { put_level(f, var, record, as_level(a), 1); }

  // a at the levels `lev` (1-based), dimensions level, y, x
  template <typename F>
  void put_levels(NcFile& f, int var, int record, const F& a, const std::vector<int>& lev) {
    const auto k_of = device_list(lev);
    gather(KOKKOS_LAMBDA(int i, int j, int n) { return a(i, j, k_of(n - 1)); }, m_d.ni, m_d.nj, 1, int(lev.size()));
    write(f, var, record, m_d.ni, m_d.nj, int(lev.size()));
  }
  // Vertical planes, levels 1:nk. Rows j and columns i of the whole domain (1-based); the rows must lie in this file.
  // Dimensions plane, level, x or y.
  template <typename F>
  void put_xz(NcFile& f, int var, int record, const F& a, const std::vector<int>& rows, int nk) {
    for (size_t n = 0; n < rows.size(); ++n) {
      const int j = rows[n] - m_d.myj1 + 1;
      const bool mine = j >= 1 && j <= m_d.nj;
      if (mine) gather(KOKKOS_LAMBDA(int i, int k, int) { return a(i, j, k); }, m_d.ni, nk, 1, 1);
      write_plane(f, var, record, int(n), nk, m_d.myi1 - 1, mine ? m_d.ni : 0);
    }
  }
  template <typename F>
  void put_yz(NcFile& f, int var, int record, const F& a, const std::vector<int>& columns, int nk) {
    for (size_t n = 0; n < columns.size(); ++n) {
      const int i = columns[n] - m_d.myi1 + 1;
      const bool mine = i >= 1 && i <= m_d.ni;
      if (mine) gather(KOKKOS_LAMBDA(int j, int k, int) { return a(i, j, k); }, m_d.nj, nk, 1, 1);
      write_plane(f, var, record, int(n), nk, m_d.myj1 - 1 - m_band.j0, mine ? m_d.nj : 0);
    }
  }

  // a(1:ni, 1:nj, k1:k2) to host_data(), through a device buffer of a few
  // levels, so that output needs little GPU memory (public for nvcc)
  template <typename F>
  void gather(const F& a, int ni, int nj, int k1, int k2) {
    const size_t nij = size_t(ni) * nj, n = nij * (k2 - k1 + 1);
    const int per = int(std::min<size_t>(k2 - k1 + 1, std::max<size_t>(1, buffer_points / nij)));
    reserve(nij * per, n);
    const auto buf = m_dev;
    for (int ka = k1; ka <= k2; ka += per) {
      const int kb = std::min(k2, ka + per - 1);
      Kokkos::parallel_for("output_gather", box3(1, ni, 1, nj, ka, kb), KOKKOS_LAMBDA(int i, int j, int k) {
        buf((i - 1) + ni * ((j - 1) + nj * (k - ka))) = a(i, j, k);
      });
      to_host(nij * (ka - k1), nij * (kb - ka + 1));
    }
  }
  const Real* host_data() const { return m_host.data(); }
  // plain memory, so that a thread without Kokkos may release it
  using Host = Kokkos::View<Real*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

  // Instead of writing, keep the data in host memory, for a job in the
  // background; `var` is then any number. write() puts it into a file, variable
  // `id[var]`, without using Kokkos.
  struct Piece { int var; std::vector<std::int64_t> start, count; std::shared_ptr<Real[]> data; };
  void collect(std::vector<Piece>* into) { m_pieces = into; }
  static void write(NcFile& f, const std::vector<Piece>& pieces, const std::vector<int>& id) {
    for (const auto& p : pieces) f.put(id[size_t(p.var)], p.start, p.count, p.data.get());
  }
  static constexpr size_t buffer_points = 8u << 20;   // device buffer, unless one level is larger

private:
  void reserve(size_t device_points, size_t host_points);
  void to_host(size_t offset, size_t n);
  void write(NcFile& f, int var, int record, int ni, int nj, int nk);   // nk = 0: no vertical dimension
  void write_plane(NcFile& f, int var, int record, int plane, int nk, int first, int n);   // n = 0: another rank's
  void put_box(NcFile& f, int var, const std::vector<std::int64_t>& start, const std::vector<std::int64_t>& count);   // host_data()
  static Kokkos::View<int*, Device> device_list(const std::vector<int>& x);
  Decomp m_d;
  NcBand m_band;
  Kokkos::View<Real*, Device> m_dev;
  std::shared_ptr<Real[]> m_memory;
  Host m_host;                                  // all of m_memory
  std::vector<Piece>* m_pieces = nullptr;
};

} // namespace cm1k

#endif
