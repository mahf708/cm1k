#include "io/cm1k_restart.hpp"

#include "driver/cm1k_model.hpp"

#include <algorithm>
#include <cerrno>
#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <set>
#include <stdexcept>

namespace cm1k {

#ifndef CM1K_HAVE_PNETCDF

bool restart_files_available() { return false; }
namespace {
[[noreturn]] void unavailable() {
  throw std::runtime_error("cm1k: restart files need a build with CM1K_ENABLE_PNETCDF=ON");
}
} // namespace
RestartStats Model::write_restart(const std::string&, const IoHints&) { unavailable(); }
RestartStats Model::load_restart(const std::string&, const IoHints&) { unavailable(); }
std::map<std::string, std::uint64_t> Model::restart_checksums() { unavailable(); }
void Model::restore_process(Process&) {}

#else

bool restart_files_available() { return true; }

namespace {

constexpr int kFormatVersion = 1;

MPI_Comm comm_of(const Decomp& d) { return d.numprocs > 1 ? d.comm : MPI_COMM_SELF; }

// One array of the file. 2-d fields are 3-d with one level.
struct Item {
  std::string name;
  FArray3 a;
  Stagger stag = Stagger::C;
  unsigned halo = 0;
  bool flat = false;           // 2-d in the file
  int nk = 0;                  // levels 1..nk are stored
  int varid = -1;
  std::uint64_t sum = 0;
};

Item item2(const std::string& name, const FArray2& a, unsigned halo) {
  Item x; x.name = name; x.a = as_level(a); x.halo = halo; x.flat = true; x.nk = 1;
  return x;
}
Item item3(const std::string& name, const FArray3& a, Stagger s, unsigned halo, int nz) {
  Item x; x.name = name; x.a = a; x.stag = s; x.halo = halo; x.nk = nz + (s == Stagger::W);
  return x;
}

// The points of an array that this rank writes or reads. u has nx+1 points in
// the file and v ny+1. The ranks at the end of the domain write the last one,
// which repeats the first (periodic). Reading, every rank takes its ni+1.
struct Part {
  int ni, nj, nk;
  int size() const { return ni*nj*nk; }
  Part(const Decomp& d, const Item& x, bool reading)
    : ni(d.ni + (x.stag == Stagger::U && (reading || d.myi2 == d.nx))),
      nj(d.nj + (x.stag == Stagger::V && (reading || d.myj2 == d.ny))), nk(x.nk) {}
};

using Buffer = Kokkos::View<Real*, Device>;
using HostBuffer = Buffer::host_mirror_type;

void pack(const FArray3& a, const Part& p, const Buffer& buf) {
  const int ni = p.ni, nj = p.nj;
  Kokkos::parallel_for("restart_pack", box3(1, p.ni, 1, p.nj, 1, p.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    buf((i - 1) + ni*((j - 1) + nj*(k - 1))) = a(i, j, k);
  });
}
void unpack(const FArray3& a, const Part& p, const Buffer& buf) {
  const int ni = p.ni, nj = p.nj;
  Kokkos::parallel_for("restart_unpack", box3(1, p.ni, 1, p.nj, 1, p.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    a(i, j, k) = buf((i - 1) + ni*((j - 1) + nj*(k - 1)));
  });
}

// This rank's part of the checksum: each point that is written, once.
std::uint64_t local_checksum(const Decomp& d, const Item& x) {
  const Part p(d, x, false);
  const auto a = x.a;
  const std::uint64_t i0 = std::uint64_t(d.myi1 - 1), j0 = std::uint64_t(d.myj1 - 1);
  const std::uint64_t nx = std::uint64_t(d.nx) + 1, ny = std::uint64_t(d.ny) + 1;
  std::uint64_t h = 0;
  Kokkos::parallel_reduce("restart_checksum", box3(1, p.ni, 1, p.nj, 1, p.nk), KOKKOS_LAMBDA(int i, int j, int k, std::uint64_t& sum) {
    std::uint64_t v = Kokkos::bit_cast<std::uint64_t>(double(a(i, j, k)));
    v ^= ((i0 + std::uint64_t(i)) + nx*((j0 + std::uint64_t(j)) + ny*std::uint64_t(k)))*0x9E3779B97F4A7C15ull;
    v = (v ^ (v >> 30))*0xBF58476D1CE4E5B9ull;   // splitmix64
    v = (v ^ (v >> 27))*0x94D049BB133111EBull;
    sum += v ^ (v >> 31);
  }, h);
  return h;
}

std::vector<std::uint64_t> checksums(const Decomp& d, const std::vector<Item>& items) {
  std::vector<std::uint64_t> s;
  for (const auto& x : items) s.push_back(local_checksum(d, x));
  if (!s.empty()) MPI_Allreduce(MPI_IN_PLACE, s.data(), int(s.size()), MPI_UINT64_T, MPI_SUM, comm_of(d));
  return s;
}

// Lustre stripes of a new file of this size; measured on Perlmutter (docs/reports/05).
int default_stripes(double) { return 0; }

// Checksum of a column, the same on all ranks.
std::uint64_t column_checksum(const FArray<1, HostSpace>& c) {
  std::uint64_t h = 0xCBF29CE484222325ull;     // FNV-1a over the values
  for (int k = c.lb(0); k <= c.ub(0); ++k) h = (h ^ Kokkos::bit_cast<std::uint64_t>(double(c(k))))*0x100000001B3ull;
  return h;
}
void put_checksum(NcFile& f, int var, std::uint64_t sum) {
  char s[17];
  std::snprintf(s, sizeof s, "%016" PRIx64, sum);
  f.att(var, "checksum", s);
}
std::uint64_t get_checksum(const NcFile& f, int var) { return std::stoull(f.att_text(var, "checksum"), nullptr, 16); }
[[noreturn]] void damaged(const std::string& name) {
  throw std::runtime_error("cm1k restart: field " + name + " is damaged (its checksum does not match)");
}

struct Stopwatch {
  double& total;
  double t0 = MPI_Wtime();
  explicit Stopwatch(double& t) : total(t) {}
  ~Stopwatch() { total += MPI_Wtime() - t0; }
};

// start or count of an array in the file, slowest dimension first
std::vector<std::int64_t> extents(const Item& x, std::int64_t k, std::int64_t j, std::int64_t i) {
  return x.flat ? std::vector<std::int64_t>{j, i} : std::vector<std::int64_t>{k, j, i};
}

// Collective: reads one array into owned points and verifies it.
void read_item(const NcFile& f, const Decomp& d, Item& x, Buffer& buf, HostBuffer& host, RestartStats& st) {
  x.varid = f.var(x.name);
  if (f.type(x.varid) != nctype_of<Real>())
    throw std::runtime_error("cm1k restart: field " + x.name + " has another precision than this build");
  const auto shape = extents(x, x.nk, d.ny + (x.stag == Stagger::V), d.nx + (x.stag == Stagger::U));
  if (f.shape(x.varid) != shape) throw std::runtime_error("cm1k restart: field " + x.name + " has another shape than in this run");

  const Part p(d, x, true);
  if (int(buf.extent(0)) < p.size()) {
    buf = Buffer(); host = HostBuffer();       // free the old ones first
    buf = Buffer(Kokkos::view_alloc("restart_buffer", Kokkos::WithoutInitializing), p.size());
    host = Kokkos::create_mirror_view(buf);
  }
  {
    Stopwatch t(st.io_seconds);
    f.get(x.varid, extents(x, 0, d.myj1 - 1, d.myi1 - 1), extents(x, p.nk, p.nj, p.ni), host.data());
  }
  Kokkos::deep_copy(buf, host);
  unpack(x.a, p, buf);
  x.sum = get_checksum(f, x.varid);
  if (checksums(d, {x})[0] != x.sum) damaged(x.name);
  double n = sizeof(Real);
  for (const auto len : shape) n *= double(len);
  st.bytes += n;
}

void fill_halos(const Decomp& d, const std::vector<Item>& items) {
  std::vector<HaloField> h;
  for (const auto& x : items)
    if (x.halo) h.push_back(HaloField{x.a, x.stag, 1, x.halo, 1, x.nk});
  if (h.empty()) return;
  HaloExchange e("restart", d, std::move(h));
  e.exchange();
}

// The prognostic fields and what else the dynamics carries from step to step.
// Dyncore::initialize fills their halos.
std::vector<Item> core_items(const Config& c, const FieldRegistry& f) {
  std::vector<std::string> names{"ua", "va", "wa", "ppi", "tha", "rho", "prs", "ppx"};
  for (const auto& q : c.qname) names.push_back("qa_" + q);
  if (c.use_tke()) names.push_back("tkea");
  if (c.ptype >= 1) for (const char* n : {"qpten", "qtten", "qvten", "qcten"}) names.push_back(n);
  std::vector<Item> items;
  for (const auto& n : names) { const auto& e = f.f3.at(n); items.push_back(item3(n, e.a, e.stag, 0, c.nz)); }
  return items;
}

std::vector<Item> process_items(const std::string& process, const RestartFields& r, const FieldRegistry& f, int nz) {
  std::vector<Item> items;
  for (const auto& x : r.carried()) {
    if (const auto i = f.f2.find(x.name); i != f.f2.end()) items.push_back(item2(x.name, i->second, x.halo));
    else if (const auto k = f.f3.find(x.name); k != f.f3.end()) items.push_back(item3(x.name, k->second.a, k->second.stag, x.halo, nz));
    else throw std::runtime_error("cm1k restart: process '" + process + "' carries '" + x.name + "', which is not a registered field");
  }
  return items;
}

std::string scalar_name(const Process& p, const std::string& name) { return p.name() + "." + name; }

} // namespace

struct RestartReader {
  NcFile file;
  RestartStats st;
  Buffer buf;
  HostBuffer host;
  std::set<std::string> used;
};

// What process n adds to the file. Throws if it left out one of its fields.
static RestartFields declared(Process& p, const std::vector<std::string>& owned) {
  RestartFields r;
  p.restart_fields(r);
  std::set<std::string> named(r.derived().begin(), r.derived().end());
  for (const auto& x : r.carried()) named.insert(x.name);
  for (const auto& n : owned)
    if (!named.count(n))
      throw std::runtime_error("cm1k restart: process '" + p.name() + "' does not say whether its field '" + n +
                               "' is carried or derived (Process::restart_fields)");
  return r;
}

std::map<std::string, std::uint64_t> Model::restart_checksums() {
  auto items = core_items(m_c, m_fields);
  for (std::size_t n = 0; n < m_proc.size(); ++n)
    for (auto& x : process_items(m_proc[n]->name(), declared(*m_proc[n], m_owned[n]), m_fields, m_c.nz)) items.push_back(x);
  const auto s = checksums(m_d, items);
  std::map<std::string, std::uint64_t> out;
  for (std::size_t n = 0; n < items.size(); ++n) out[items[n].name] = s[n];
  return out;
}

RestartStats Model::write_restart(const std::string& path, const IoHints& hints) {
  if (!m_started) throw std::runtime_error("cm1k: write_restart() before start()");
  Kokkos::fence();
  const MPI_Comm comm = comm_of(m_d);
  MPI_Barrier(comm);
  const double t0 = MPI_Wtime();
  RestartStats st;

  auto items = core_items(m_c, m_fields);
  std::vector<std::pair<std::string, double>> scalars;
  for (std::size_t n = 0; n < m_proc.size(); ++n) {
    const auto r = declared(*m_proc[n], m_owned[n]);
    for (auto& x : process_items(m_proc[n]->name(), r, m_fields, m_c.nz)) items.push_back(x);
    for (const auto& [name, v] : r.scalars()) scalars.emplace_back(scalar_name(*m_proc[n], name), *v);
  }
  {
    const auto s = checksums(m_d, items);      // attributes come before the data
    for (std::size_t n = 0; n < items.size(); ++n) items[n].sum = s[n];
  }
  for (const auto& x : items)
    st.bytes += double(x.nk)*double(m_d.ny + (x.stag == Stagger::V))*double(m_d.nx + (x.stag == Stagger::U))*sizeof(Real);

  const std::string tmp = path + ".tmp";       // renamed when it is complete
  double t1 = MPI_Wtime();
  NcFile f = NcFile::create(comm, tmp, NcFile::Format::Large, default_stripes(st.bytes), hints);
  const int g = NcFile::global;
  f.att(g, "title", "cm1k restart file");
  f.att(g, "format_version", kFormatVersion);
  f.att(g, "nstep", m_nstep);
  f.att(g, "mtime", m_mtime);
  f.att(g, "mass1", m_dyn->mass1());
  f.att(g, "dtl", double(m_dt));
  f.att(g, "dx", double(m_c.dx)); f.att(g, "dy", double(m_c.dy)); f.att(g, "dz", double(m_c.dz));
  f.att(g, "ptype", m_c.ptype);
  f.att(g, "testcase", m_c.testcase);
  f.att(g, "written_by_ranks", m_d.numprocs);
  for (const auto& [name, v] : scalars) f.att(g, name, v);

  const int dx = f.def_dim("ni", m_d.nx), dy = f.def_dim("nj", m_d.ny), dz = f.def_dim("nk", m_c.nz);
  const int dx1 = f.def_dim("nip1", m_d.nx + 1), dy1 = f.def_dim("njp1", m_d.ny + 1), dz1 = f.def_dim("nkp1", m_c.nz + 1);
  const int dg = f.def_dim("nk_ghost", m_c.nz + 2), dg1 = f.def_dim("nkp1_ghost", m_c.nz + 3);   // k = 0..nk+1 and 0..nk+2
  std::vector<int> column_id;
  for (const auto& [name, a] : m_fields.f1) {
    column_id.push_back(f.def_var(name, nctype_of<Real>(), {a.extent(0) == m_c.nz + 2 ? dg : dg1}));
    put_checksum(f, column_id.back(), column_checksum(a.to_host()));
  }
  for (auto& x : items) {
    std::vector<int> dims{x.stag == Stagger::W ? dz1 : dz, x.stag == Stagger::V ? dy1 : dy, x.stag == Stagger::U ? dx1 : dx};
    if (x.flat) dims.erase(dims.begin());
    x.varid = f.def_var(x.name, nctype_of<Real>(), dims);
    put_checksum(f, x.varid, x.sum);
  }
  f.enddef();

  std::size_t n1 = 0;
  for (const auto& [name, a] : m_fields.f1) {   // columns: rank 0 writes them
    const auto col = a.to_host();
    f.put(column_id[n1++], {0}, {m_d.myid == 0 ? a.extent(0) : 0}, col.data());
  }
  st.io_seconds += MPI_Wtime() - t1;

  int largest = 0;
  for (const auto& x : items) largest = std::max(largest, Part(m_d, x, false).size());
  const Buffer buf(Kokkos::view_alloc("restart_buffer", Kokkos::WithoutInitializing), largest);
  const HostBuffer host = Kokkos::create_mirror_view(buf);
  for (const auto& x : items) {
    const Part p(m_d, x, false);
    pack(x.a, p, buf);
    Kokkos::deep_copy(host, buf);
    Stopwatch t(st.io_seconds);
    f.put(x.varid, extents(x, 0, m_d.myj1 - 1, m_d.myi1 - 1), extents(x, p.nk, p.nj, p.ni), host.data());
  }
  {
    Stopwatch t(st.io_seconds);
    f.sync();
    f.close();
  }
  int err = 0;
  if (m_d.myid == 0 && std::rename(tmp.c_str(), path.c_str())) err = errno ? errno : 1;
  MPI_Bcast(&err, 1, MPI_INT, 0, comm);
  if (err) throw std::runtime_error("cm1k restart: cannot rename " + tmp + ": " + std::strerror(err));
  st.seconds = MPI_Wtime() - t0;
  MPI_Allreduce(MPI_IN_PLACE, &st.io_seconds, 1, MPI_DOUBLE, MPI_MAX, comm);
  return st;
}

RestartStats Model::load_restart(const std::string& path, const IoHints& hints) {
  const MPI_Comm comm = comm_of(m_d);
  MPI_Barrier(comm);
  const double t0 = MPI_Wtime();
  auto r = std::make_shared<RestartReader>(RestartReader{NcFile::open(comm, path, false, hints), {}, {}, {}, {}});
  NcFile& f = r->file;
  auto number = [&](const char* name) { return f.att_double(NcFile::global, name); };
  if (int(number("format_version")) != kFormatVersion)
    throw std::runtime_error("cm1k restart: " + path + " has another format version");
  const std::pair<const char*, double> same[] = {{"dx", double(m_c.dx)}, {"dy", double(m_c.dy)}, {"dz", double(m_c.dz)},
                                                 {"ptype", double(m_c.ptype)}, {"testcase", double(m_c.testcase)}};
  for (const auto& s : same)
    if (number(s.first) != s.second)
      throw std::runtime_error("cm1k restart: " + path + " was written with another " + s.first);

  for (const auto& [name, a] : m_fields.f1) {
    const int id = f.var(name);
    if (f.type(id) != nctype_of<Real>()) throw std::runtime_error("cm1k restart: " + path + " has another precision than this build");
    if (f.shape(id) != std::vector<std::int64_t>{a.extent(0)}) throw std::runtime_error("cm1k restart: " + path + " has another number of levels");
    auto col = a.to_host();
    f.get(id, {0}, {a.extent(0)}, col.data());
    if (column_checksum(col) != get_checksum(f, id)) damaged(name);
    a.deep_copy_from(col);
    r->used.insert(name);
  }
  for (auto& x : core_items(m_c, m_fields)) { read_item(f, m_d, x, r->buf, r->host, r->st); r->used.insert(x.name); }

  m_restart.reset();
  m_reader = r;                                // start() restores each process after initializing it
  try { start(int(number("nstep")), number("mtime"), number("mass1")); }
  catch (...) { m_reader.reset(); throw; }
  m_reader.reset();
  m_from_restart = true;

  // A field that nobody reads means that the options differ.
  for (const auto& name : f.var_names())
    if (!r->used.count(name))
      throw std::runtime_error("cm1k restart: " + path + " holds '" + name + "', which no component of this run reads");
  f.close();
  auto st = r->st;
  Kokkos::fence();
  MPI_Barrier(comm);
  st.seconds = MPI_Wtime() - t0;
  MPI_Allreduce(MPI_IN_PLACE, &st.io_seconds, 1, MPI_DOUBLE, MPI_MAX, comm);
  return st;
}

void Model::restore_process(Process& p) {
  RestartFields f;
  p.restart_fields(f);
  auto items = process_items(p.name(), f, m_fields, m_c.nz);
  for (auto& x : items) { read_item(m_reader->file, m_d, x, m_reader->buf, m_reader->host, m_reader->st); m_reader->used.insert(x.name); }
  for (const auto& [name, v] : f.scalars()) *v = m_reader->file.att_double(NcFile::global, scalar_name(p, name));
  fill_halos(m_d, items);
}

#endif

} // namespace cm1k
