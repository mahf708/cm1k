#include "io/cm1k_ncfile.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <type_traits>

#ifdef CM1K_HAVE_PNETCDF
#include <pnetcdf.h>
#endif

namespace cm1k {

#ifdef CM1K_HAVE_MPI
int default_stripes(double bytes, MPI_Comm comm) {
  MPI_Comm node;
  int rank = 0, nodes = 0;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
  MPI_Comm_rank(node, &rank);
  MPI_Comm_free(&node);
  const int first = rank == 0;
  MPI_Allreduce(&first, &nodes, 1, MPI_INT, MPI_SUM, comm);
  return int(std::clamp(std::ceil(bytes/1.0e9), 1.0, double(std::min(128, 4*nodes))));
}
#endif

#ifdef CM1K_HAVE_PNETCDF
namespace {
nc_type to_nc(NcType t) {
  switch (t) {
    case NcType::Float: return NC_FLOAT;
    case NcType::Double: return NC_DOUBLE;
    case NcType::Int: return NC_INT;
    default: return NC_INT64;
  }
}
std::vector<MPI_Offset> offsets(const std::vector<std::int64_t>& v) { return {v.begin(), v.end()}; }
int put_all(int f, int v, const MPI_Offset* s, const MPI_Offset* c, const float* a) { return ncmpi_put_vara_float_all(f, v, s, c, a); }
int put_all(int f, int v, const MPI_Offset* s, const MPI_Offset* c, const double* a) { return ncmpi_put_vara_double_all(f, v, s, c, a); }
int put_all(int f, int v, const MPI_Offset* s, const MPI_Offset* c, const int* a) { return ncmpi_put_vara_int_all(f, v, s, c, a); }
int put_all(int f, int v, const MPI_Offset* s, const MPI_Offset* c, const std::int64_t* a) {
  return ncmpi_put_vara_longlong_all(f, v, s, c, reinterpret_cast<const long long*>(a));
}
int get_all(int f, int v, const MPI_Offset* s, const MPI_Offset* c, float* a) { return ncmpi_get_vara_float_all(f, v, s, c, a); }
int get_all(int f, int v, const MPI_Offset* s, const MPI_Offset* c, double* a) { return ncmpi_get_vara_double_all(f, v, s, c, a); }
int get_all(int f, int v, const MPI_Offset* s, const MPI_Offset* c, int* a) { return ncmpi_get_vara_int_all(f, v, s, c, a); }
int get_all(int f, int v, const MPI_Offset* s, const MPI_Offset* c, std::int64_t* a) {
  return ncmpi_get_vara_longlong_all(f, v, s, c, reinterpret_cast<long long*>(a));
}
} // namespace

bool NcFile::available() { return true; }

void NcFile::check(int status, const std::string& what) const {
  if (status != NC_NOERR) throw std::runtime_error("cm1k: netCDF file '" + m_path + "', " + what + ": " + ncmpi_strerror(status));
}

namespace {
struct Info {
  MPI_Info info;
  explicit Info(const IoHints& hints) {
    MPI_Info_create(&info);
    for (const auto& [k, v] : hints) MPI_Info_set(info, k.c_str(), v.c_str());
  }
  ~Info() { MPI_Info_free(&info); }
  Info(const Info&) = delete;
  Info& operator=(const Info&) = delete;
};
} // namespace

NcFile NcFile::create(MPI_Comm comm, const std::string& path, Format f, int stripes, const IoHints& hints) {
  int id = -1, np = 1;
  MPI_Comm_size(comm, &np);
  IoHints h = hints;                            // insert() keeps what the caller set
  if (np > 1 && stripes > 1) h.insert({"nc_var_align_size", "1048576"});   // variables start on a Lustre block; a small file would be mostly gaps
  if (stripes > 0) {
    h.insert({"striping_factor", std::to_string(stripes)});
    h.insert({"striping_unit", "16777216"});
  }
  const Info info(h);
  const int rc = ncmpi_create(comm, path.c_str(), NC_CLOBBER | (f == Format::Large ? NC_64BIT_DATA : NC_64BIT_OFFSET), info.info, &id);
  NcFile nc(-1, path);
  nc.check(rc, "create");
  nc.m_id = id;
  return nc;
}

NcFile NcFile::open(MPI_Comm comm, const std::string& path, bool write, const IoHints& hints) {
  int id = -1;
  const Info info(hints);
  const int rc = ncmpi_open(comm, path.c_str(), write ? NC_WRITE : NC_NOWRITE, info.info, &id);
  NcFile nc(-1, path);
  nc.check(rc, "open");
  nc.m_id = id;
  return nc;
}

void NcFile::close() {
  if (m_id < 0) return;
  const int id = m_id;
  m_id = -1;
  check(ncmpi_close(id), "close");
}

NcFile::~NcFile() {
  if (std::uncaught_exceptions() > 0) return;
  if (m_id >= 0 && ncmpi_close(m_id) != NC_NOERR) std::fprintf(stderr, "cm1k: netCDF file '%s': error on close\n", m_path.c_str());
}

int NcFile::def_dim(const std::string& name, std::int64_t len) {
  int d = -1;
  check(ncmpi_def_dim(m_id, name.c_str(), len == unlimited ? NC_UNLIMITED : MPI_Offset(len), &d), "dimension " + name);
  return d;
}

int NcFile::def_var(const std::string& name, NcType t, const std::vector<int>& dims) {
  int v = -1;
  check(ncmpi_def_var(m_id, name.c_str(), to_nc(t), int(dims.size()), dims.data(), &v), "variable " + name);
  return v;
}

void NcFile::att(int var, const std::string& name, const std::string& v) {
  check(ncmpi_put_att_text(m_id, var, name.c_str(), MPI_Offset(v.size()), v.c_str()), "attribute " + name);
}
void NcFile::att(int var, const std::string& name, int v) {
  check(ncmpi_put_att_int(m_id, var, name.c_str(), NC_INT, 1, &v), "attribute " + name);
}
void NcFile::att(int var, const std::string& name, float v) {
  check(ncmpi_put_att_float(m_id, var, name.c_str(), NC_FLOAT, 1, &v), "attribute " + name);
}
void NcFile::att(int var, const std::string& name, double v) {
  check(ncmpi_put_att_double(m_id, var, name.c_str(), NC_DOUBLE, 1, &v), "attribute " + name);
}
void NcFile::redef() { check(ncmpi_redef(m_id), "redef"); }
void NcFile::enddef() { check(ncmpi_enddef(m_id), "enddef"); }
void NcFile::sync() { check(ncmpi_sync(m_id), "sync"); }

std::vector<std::string> NcFile::var_names() const {
  int n = 0;
  check(ncmpi_inq_nvars(m_id, &n), "variables");
  std::vector<std::string> names;
  for (int v = 0; v < n; ++v) {
    char name[NC_MAX_NAME + 1];
    check(ncmpi_inq_varname(m_id, v, name), "variables");
    names.push_back(name);
  }
  return names;
}
bool NcFile::has_var(const std::string& name) const {
  int v;
  const int rc = ncmpi_inq_varid(m_id, name.c_str(), &v);
  if (rc != NC_ENOTVAR) check(rc, "variable " + name);
  return rc == NC_NOERR;
}
bool NcFile::has_att(int var, const std::string& name) const {
  int a;
  const int rc = ncmpi_inq_attid(m_id, var, name.c_str(), &a);
  if (rc != NC_ENOTATT) check(rc, "attribute " + name);
  return rc == NC_NOERR;
}
int NcFile::var(const std::string& name) const {
  int v = -1;
  check(ncmpi_inq_varid(m_id, name.c_str(), &v), "variable " + name);
  return v;
}
std::int64_t NcFile::dim_len(const std::string& name) const {
  int d = -1;
  MPI_Offset n = 0;
  check(ncmpi_inq_dimid(m_id, name.c_str(), &d), "dimension " + name);
  check(ncmpi_inq_dimlen(m_id, d, &n), "dimension " + name);
  return n;
}
std::vector<std::int64_t> NcFile::shape(int var) const {
  int nd = 0;
  check(ncmpi_inq_varndims(m_id, var, &nd), "shape");
  std::vector<int> d(static_cast<size_t>(nd));
  check(ncmpi_inq_vardimid(m_id, var, d.data()), "shape");
  std::vector<std::int64_t> s;
  for (int x : d) {
    MPI_Offset n = 0;
    check(ncmpi_inq_dimlen(m_id, x, &n), "shape");
    s.push_back(n);
  }
  return s;
}
NcType NcFile::type(int var) const {
  ::nc_type t;
  check(ncmpi_inq_vartype(m_id, var, &t), "type");
  switch (t) {
    case NC_FLOAT: return NcType::Float;
    case NC_DOUBLE: return NcType::Double;
    case NC_INT: return NcType::Int;
    case NC_INT64: return NcType::Int64;
    default: throw std::runtime_error("cm1k: netCDF file '" + m_path + "': variable of an unexpected type");
  }
}
std::string NcFile::att_text(int var, const std::string& name) const {
  MPI_Offset n = 0;
  check(ncmpi_inq_attlen(m_id, var, name.c_str(), &n), "attribute " + name);
  std::string s(static_cast<size_t>(n), ' ');
  check(ncmpi_get_att_text(m_id, var, name.c_str(), s.data()), "attribute " + name);
  return s;
}
double NcFile::att_double(int var, const std::string& name) const {
  MPI_Offset n = 0;
  double x = 0;
  check(ncmpi_inq_attlen(m_id, var, name.c_str(), &n), "attribute " + name);
  if (n != 1) throw std::runtime_error("cm1k: netCDF file '" + m_path + "': attribute " + name + " is not a single number");
  check(ncmpi_get_att_double(m_id, var, name.c_str(), &x), "attribute " + name);
  return x;
}

template <typename T>
void NcFile::put(int var, const std::vector<std::int64_t>& start, const std::vector<std::int64_t>& count, const T* data) {
  const auto s = offsets(start), c = offsets(count);
  if constexpr (!std::is_same_v<T, double>) {
    // Cray's PnetCDF 1.12.3.13 (Perlmutter, Dec 2026) writes zeros, without an
    // error, when anything but double goes into a double variable: convert here
    if (type(var) == NcType::Double) {
      std::int64_t n = 1;
      for (const std::int64_t x : count) n *= x;
      std::vector<double> x(size_t(n) + 1);   // never empty: a rank without data passes a valid pointer too
      std::copy(data, data + n, x.begin());
      check(put_all(m_id, var, s.data(), c.data(), x.data()), "write variable " + std::to_string(var));
      return;
    }
  }
  check(put_all(m_id, var, s.data(), c.data(), data), "write variable " + std::to_string(var));
}
template <typename T>
void NcFile::get(int var, const std::vector<std::int64_t>& start, const std::vector<std::int64_t>& count, T* data) const {
  const auto s = offsets(start), c = offsets(count);
  check(get_all(m_id, var, s.data(), c.data(), data), "read variable " + std::to_string(var));
}

void NcFile::get_boxes(int var, const std::vector<Box>& boxes, Real* data) const {
  std::vector<std::vector<MPI_Offset>> s, c;
  std::vector<MPI_Offset*> sp, cp;
  for (const auto& b : boxes) { s.push_back(offsets(b.start)); c.push_back(offsets(b.count)); }
  for (std::size_t n = 0; n < boxes.size(); ++n) { sp.push_back(s[n].data()); cp.push_back(c[n].data()); }
  sp.push_back(nullptr); cp.push_back(nullptr);      // never empty
  int status;
  if constexpr (std::is_same_v<Real, float>) status = ncmpi_get_varn_float_all(m_id, var, int(boxes.size()), sp.data(), cp.data(), reinterpret_cast<float*>(data));
  else status = ncmpi_get_varn_double_all(m_id, var, int(boxes.size()), sp.data(), cp.data(), reinterpret_cast<double*>(data));
  check(status, "read variable " + std::to_string(var));
}

#else  // no PnetCDF

namespace {
[[noreturn]] void none() { throw std::runtime_error("cm1k: this build has no netCDF (CM1K_ENABLE_PNETCDF is off)"); }
} // namespace
bool NcFile::available() { return false; }
#ifdef CM1K_HAVE_MPI
NcFile NcFile::create(MPI_Comm, const std::string&, Format, int, const IoHints&) { none(); }
NcFile NcFile::open(MPI_Comm, const std::string&, bool, const IoHints&) { none(); }
#endif
void NcFile::check(int, const std::string&) const { none(); }
void NcFile::close() {}
NcFile::~NcFile() {}
int NcFile::def_dim(const std::string&, std::int64_t) { none(); }
int NcFile::def_var(const std::string&, NcType, const std::vector<int>&) { none(); }
void NcFile::att(int, const std::string&, const std::string&) { none(); }
void NcFile::att(int, const std::string&, int) { none(); }
void NcFile::att(int, const std::string&, float) { none(); }
void NcFile::att(int, const std::string&, double) { none(); }
void NcFile::redef() { none(); }
void NcFile::enddef() { none(); }
void NcFile::sync() { none(); }
std::vector<std::string> NcFile::var_names() const { none(); }
bool NcFile::has_var(const std::string&) const { none(); }
bool NcFile::has_att(int, const std::string&) const { none(); }
int NcFile::var(const std::string&) const { none(); }
std::int64_t NcFile::dim_len(const std::string&) const { none(); }
std::vector<std::int64_t> NcFile::shape(int) const { none(); }
NcType NcFile::type(int) const { none(); }
std::string NcFile::att_text(int, const std::string&) const { none(); }
double NcFile::att_double(int, const std::string&) const { none(); }
template <typename T>
void NcFile::put(int, const std::vector<std::int64_t>&, const std::vector<std::int64_t>&, const T*) { none(); }
template <typename T>
void NcFile::get(int, const std::vector<std::int64_t>&, const std::vector<std::int64_t>&, T*) const { none(); }
void NcFile::get_boxes(int, const std::vector<Box>&, Real*) const { none(); }
#endif

NcFile::NcFile(NcFile&& o) noexcept : m_id(o.m_id), m_path(std::move(o.m_path)) { o.m_id = -1; }

#define CM1K_NC_INST(T) \
  template void NcFile::put<T>(int, const std::vector<std::int64_t>&, const std::vector<std::int64_t>&, const T*); \
  template void NcFile::get<T>(int, const std::vector<std::int64_t>&, const std::vector<std::int64_t>&, T*) const;
CM1K_NC_INST(float)
CM1K_NC_INST(double)
CM1K_NC_INST(int)
CM1K_NC_INST(std::int64_t)
#undef CM1K_NC_INST

NcBand NcBand::make(const Decomp& d, int files) {
  if (files < 1 || files > d.nodey)
    throw std::runtime_error("cm1k: cannot split the output into " + std::to_string(files) + " files: the domain has " +
                             std::to_string(d.nodey) + " rows of ranks");
  NcBand b;
  b.count = files;
  auto band_of = [&](int myj) { return int(std::int64_t(myj - 1) * files / d.nodey); };   // myj = 1..nodey
  b.index = band_of(d.myj);
  b.last = b.index == files - 1;
  // rows of ranks in this file, and their points (the split of Decomp::layout)
  const int q = d.ny / d.nodey, more = d.ny % d.nodey;
  int first = d.myj, end = d.myj + 1;
  while (first > 1 && band_of(first - 1) == b.index) --first;
  while (end <= d.nodey && band_of(end) == b.index) ++end;
  auto start = [&](int myj) { return (myj - 1) * q + std::min(myj - 1, more); };
  b.j0 = start(first);
  b.ny = start(end) - b.j0;
#ifdef CM1K_HAVE_MPI
  MPI_Comm_split(d.comm == MPI_COMM_NULL ? MPI_COMM_SELF : d.comm, b.index, d.myid, &b.comm);
#endif
  return b;
}

void NcBand::free() {
#ifdef CM1K_HAVE_MPI
  if (comm != MPI_COMM_NULL) MPI_Comm_free(&comm);
#endif
}

void FieldWriter::reserve(size_t device_points, size_t host_points) {
  if (m_dev.extent(0) < device_points) {
    m_dev = {};   // free the old one first
    m_dev = Kokkos::View<Real*, Device>(Kokkos::view_alloc("output_buffer", Kokkos::WithoutInitializing), device_points);
  }
  if (m_host.extent(0) < host_points) {
    m_memory.reset();                          // free the old one first
    m_memory.reset(new Real[host_points]);     // not initialized
    m_host = Host(m_memory.get(), host_points);
  }
}

void FieldWriter::to_host(size_t offset, size_t n) {
  Kokkos::deep_copy(Kokkos::subview(m_host, Kokkos::make_pair(offset, offset + n)), Kokkos::subview(m_dev, Kokkos::make_pair(size_t(0), n)));
}

void FieldWriter::write(NcFile& f, int var, int record, int ni, int nj, int nk) {
  std::vector<std::int64_t> start{m_d.myj1 - 1 - m_band.j0, m_d.myi1 - 1}, count{nj, ni};
  if (nk > 0) { start.insert(start.begin(), 0); count.insert(count.begin(), nk); }
  if (record >= 0) { start.insert(start.begin(), record); count.insert(count.begin(), 1); }
  put_box(f, var, start, count);
}

void FieldWriter::put_box(NcFile& f, int var, const std::vector<std::int64_t>& start, const std::vector<std::int64_t>& count) {
  if (m_pieces) { m_pieces->push_back({var, start, count, std::move(m_memory)}); m_host = {}; }
  else f.put(var, start, count, m_host.data());
}

void FieldWriter::write_plane(NcFile& f, int var, int record, int plane, int nk, int first, int n) {
  if (n == 0) { reserve(0, 1); first = 0; }   // a valid pointer too
  std::vector<std::int64_t> start{plane, 0, first}, count{n > 0 ? 1 : 0, n > 0 ? nk : 0, n};
  if (n == 0) start[0] = 0;
  if (record >= 0) { start.insert(start.begin(), record); count.insert(count.begin(), n > 0 ? 1 : 0); }
  put_box(f, var, start, count);
}

Kokkos::View<int*, Device> FieldWriter::device_list(const std::vector<int>& x) {
  Kokkos::View<int*, Device> v("levels", x.size());
  Kokkos::deep_copy(v, Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(x.data(), x.size()));
  return v;
}

} // namespace cm1k
