#include "io/cm1k_restart.hpp"

#include "driver/cm1k_model.hpp"

#include <algorithm>
#include <cerrno>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <set>
#include <sstream>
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
void Model::restore_process(Process&, const std::vector<std::string>&) {}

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
  Part(const Decomp& d, const Item& x, bool reading)
    : ni(d.ni + (x.stag == Stagger::U && (reading || d.myi2 == d.nx))),
      nj(d.nj + (x.stag == Stagger::V && (reading || d.myj2 == d.ny))), nk(x.nk) {}
  std::size_t level() const { return std::size_t(ni)*std::size_t(nj); }
  std::size_t size() const { return level()*std::size_t(nk); }
};

using Buffer = Kokkos::View<Real*, Device>;
using HostBuffer = Buffer::host_mirror_type;

// host data (i fastest) to a(1:ni, 1:nj, 1:nk), a few levels at a time so that
// it needs little GPU memory
void unpack(const FArray3& a, const Part& p, const HostBuffer& host, Buffer& buf) {
  const int per = int(std::min(std::size_t(p.nk), std::max(std::size_t(1), FieldWriter::buffer_points/p.level())));
  if (buf.extent(0) < p.level()*per) {
    buf = Buffer();                            // free the old one first
    buf = Buffer(Kokkos::view_alloc("restart_buffer", Kokkos::WithoutInitializing), p.level()*per);
  }
  const int ni = p.ni, nj = p.nj;
  const auto b = buf;
  for (int ka = 1; ka <= p.nk; ka += per) {
    const int kb = std::min(p.nk, ka + per - 1);
    const std::size_t first = p.level()*(ka - 1), n = p.level()*(kb - ka + 1);
    Kokkos::deep_copy(Kokkos::subview(b, Kokkos::make_pair(std::size_t(0), n)), Kokkos::subview(host, Kokkos::make_pair(first, first + n)));
    Kokkos::parallel_for("restart_unpack", box3(1, ni, 1, nj, ka, kb), KOKKOS_LAMBDA(int i, int j, int k) {
      a(i, j, k) = b((i - 1) + ni*((j - 1) + nj*(k - ka)));
    });
    Kokkos::fence();
  }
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

// FNV-1a, for what is the same on all ranks
struct Hash {
  std::uint64_t h = 0xCBF29CE484222325ull;
  void add(std::uint64_t x) { h = (h ^ x)*0x100000001B3ull; }
  void add(double x) { add(Kokkos::bit_cast<std::uint64_t>(x)); }
  void add(const std::string& s) { for (const char c : s) add(std::uint64_t(static_cast<unsigned char>(c))); add(std::uint64_t(256)); }
};
std::uint64_t column_checksum(const FArray<1, HostSpace>& c) {
  Hash h;
  for (int k = c.lb(0); k <= c.ub(0); ++k) h.add(double(c(k)));
  return h.h;
}

using Numbers = std::vector<std::pair<std::string, double>>;
std::uint64_t checksum_of(const Numbers& numbers) {
  Hash h;
  for (const auto& [name, v] : numbers) { h.add(name); h.add(v); }
  return h.h;
}

// The options that change the solution. The first kRequired must be the same
// after a restart; a change of the others is reported (RestartStats::changed).
constexpr std::size_t kRequired = 6;
Numbers options(const Config& c) {
  const auto& t = c.sgs;
  const auto& f = c.surface;
  const auto& r = c.radiation;
  return {{"dx", c.dx}, {"dy", c.dy}, {"dz", c.dz}, {"ptype", c.ptype}, {"testcase", c.testcase}, {"cm1setup", c.cm1setup},
          {"dtl", c.dtl}, {"sgsmodel", c.sgsmodel}, {"radopt", c.radopt}, {"apmasscon", c.apmasscon}, {"irdamp", c.irdamp},
          {"icor", c.icor}, {"lspgrad", c.lspgrad}, {"bbc", c.bbc}, {"tbc", c.tbc}, {"advwenos", c.advwenos},
          {"advwenov", c.advwenov}, {"fcor", c.fcor}, {"kdiv", c.kdiv}, {"alph", c.alph}, {"rdalpha", c.rdalpha}, {"zd", c.zd},
          {"imove", c.imove}, {"umove", c.umove}, {"vmove", c.vmove}, {"ihail", c.ihail}, {"irain", c.irain}, {"ndcnst", c.ndcnst},
          {"tconfig", t.tconfig}, {"ramp_sgs", t.ramp_sgs}, {"ramp_time", t.ramp_time}, {"sfcmodel", f.sfcmodel},
          {"isfcflx", f.isfcflx}, {"cecd", f.cecd}, {"set_flx", f.set_flx}, {"set_znt", f.set_znt}, {"set_ust", f.set_ust},
          {"cnstcd", f.cnstcd}, {"cnstce", f.cnstce}, {"cnst_shflx", f.cnst_shflx}, {"cnst_lhflx", f.cnst_lhflx},
          {"cnst_znt", f.cnst_znt}, {"cnst_ust", f.cnst_ust}, {"tsk0", f.tsk0},
          {"viscosity", c.viscosity}, {"pr_num", c.pr_num}, {"output_rain", c.output_rain},
          {"adapt_dt", c.adapt_dt}, {"tapfrq", c.tapfrq}, {"rstfrq", c.rstfrq}, {"statfrq", c.statfrq}, {"diagfrq", c.diagfrq},
          {"dtrad", r.dtrad}, {"ctrlat", r.ctrlat}, {"ctrlon", r.ctrlon}, {"year", r.year}, {"month", r.month}, {"day", r.day},
          {"hour", r.hour}, {"minute", r.minute}, {"second", r.second}, {"rad_full_sun", r.full_sun},
          {"rad_index_seeds", r.index_seeds}, {"fix_wdiff", c.fix_wdiff}, {"fix_free_slip", c.fix_free_slip}, {"fix_calm_znt", c.fix_calm_znt}};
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

// Collective: reads a column and verifies it.
void read_column(const NcFile& f, const Decomp& d, const std::string& name, const FArray1& a) {
  const int id = f.var(name);
  if (f.type(id) != nctype_of<Real>()) throw std::runtime_error("cm1k restart: column " + name + " has another precision than this build");
  if (f.shape(id) != std::vector<std::int64_t>{a.extent(0)})
    throw std::runtime_error("cm1k restart: column " + name + " has another number of levels than in this run");
  auto col = a.to_host();
  f.get(id, {0}, {a.extent(0)}, col.data());
  int bad = column_checksum(col) != get_checksum(f, id);
  MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_MAX, comm_of(d));
  if (bad) damaged(name);
  a.deep_copy_from(col);
}

// Collective: reads one array into owned points and verifies it.
void read_item(const NcFile& f, const Decomp& d, Item& x, Buffer& buf, HostBuffer& host, RestartStats& st) {
  x.varid = f.var(x.name);
  if (f.type(x.varid) != nctype_of<Real>())
    throw std::runtime_error("cm1k restart: field " + x.name + " has another precision than this build");
  const auto shape = extents(x, x.nk, d.ny + (x.stag == Stagger::V), d.nx + (x.stag == Stagger::U));
  if (f.shape(x.varid) != shape) throw std::runtime_error("cm1k restart: field " + x.name + " has another shape than in this run");

  const Part p(d, x, true);
  if (host.extent(0) < p.size()) {
    host = HostBuffer();                       // free the old one first
    host = HostBuffer(Kokkos::view_alloc("restart_host", Kokkos::WithoutInitializing), p.size());
  }
  {
    Stopwatch t(st.io_seconds);
    f.get(x.varid, extents(x, 0, d.myj1 - 1, d.myi1 - 1), extents(x, p.nk, p.nj, p.ni), host.data());
  }
  unpack(x.a, p, host, buf);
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
  Kokkos::fence("restart_halo");               // e owns the buffers
}

// What goes into the file, or one component's part of it.
struct Contents {
  std::vector<std::pair<std::string, FArray1>> columns;
  std::vector<Item> items;
  Numbers scalars;
  std::set<std::string> optional;              // names of fields that a run can do without
};

// An array must hold the points that the file and the halo exchange touch.
void check_bounds(const Decomp& d, const Item& x) {
  const int h = x.halo ? 1 : 0, u = x.stag == Stagger::U, v = x.stag == Stagger::V;
  const auto& a = x.a;
  if (!a.is_allocated() || a.lb(0) > 1 - h || a.ub(0) < d.ni + u + h || a.lb(1) > 1 - h || a.ub(1) < d.nj + v + h || a.lb(2) > 1 || a.ub(2) < x.nk)
    throw std::runtime_error("cm1k restart: field '" + x.name + "' is smaller than its staggering and halo need");
}

// Collective: throws on all ranks if one of them has an error, or if they
// disagree on what to store, which would hang or mix up fields. `writing`: the
// values that only one rank writes must agree too.
void check_agreement(const Decomp& d, const Contents& c, const std::string& error, bool writing) {
  Hash h;
  if (error.empty()) {
    for (const auto& [name, a] : c.columns) {
      h.add(name); h.add(std::uint64_t(a.extent(0)));
      if (writing) h.add(column_checksum(a.to_host()));
    }
    for (const auto& x : c.items) { h.add(x.name); h.add(std::uint64_t(x.nk)); h.add(std::uint64_t(x.stag)); h.add(std::uint64_t(x.halo)); h.add(std::uint64_t(x.flat)); }
    for (const auto& [name, v] : c.scalars) { h.add(name); if (writing) h.add(v); }
  }
  std::uint64_t r[3] = {h.h, ~h.h, error.empty()};
  MPI_Allreduce(MPI_IN_PLACE, r, 3, MPI_UINT64_T, MPI_MIN, comm_of(d));
  if (!error.empty()) throw std::runtime_error(error);
  if (r[2] == 0) throw std::runtime_error("cm1k restart: another rank cannot save or restore its fields");
  if (r[0] != ~r[1]) throw std::runtime_error("cm1k restart: the ranks do not have the same fields, columns and scalars (Process::restart_fields)");
}

// The columns, the prognostic fields and what else the dynamics carries from
// step to step. Dyncore::initialize fills the halos.
Contents core_contents(const Config& c, const Decomp& d, const FieldRegistry& f, const std::set<std::string>& core) {
  Contents out;
  for (const auto& [name, a] : f.f1) if (core.count(name)) out.columns.emplace_back(name, a);
  std::vector<std::string> names{"ua", "va", "wa", "ppi", "tha", "rho", "prs", "ppx"};
  for (const auto& q : c.qname) names.push_back("qa_" + q);
  if (c.use_tke()) names.push_back("tkea");
  if (c.ptype >= 1) for (const char* n : {"qpten", "qtten", "qvten", "qcten"}) names.push_back(n);
  for (const auto& n : names) {
    const auto& e = f.f3.at(n);
    out.items.push_back(item3(n, e.a, e.stag, 0, c.nz));
    check_bounds(d, out.items.back());
  }
  return out;
}

std::string scalar_name(const Process& p, const std::string& name) { return p.name() + "." + name; }

// What process p adds. Throws if it left out a field that it registered.
Contents process_contents(Process& p, const std::vector<std::string>& owned, const Decomp& d, const FieldRegistry& f, int nz, RestartFields& r) {
  p.restart_fields(r);
  std::set<std::string> named(r.derived().begin(), r.derived().end());
  for (const auto& x : r.carried())
    if (!named.insert(x.name).second) throw std::runtime_error("cm1k restart: process '" + p.name() + "' declares '" + x.name + "' twice");
  for (const auto& n : owned)
    if (!named.count(n))
      throw std::runtime_error("cm1k restart: process '" + p.name() + "' does not say whether its field '" + n +
                               "' is carried or derived (Process::restart_fields)");
  Contents out;
  for (const auto& x : r.carried()) {
    if (r.optional(x.name)) out.optional.insert(x.name);
    if (const auto c = f.f1.find(x.name); c != f.f1.end()) {
      if (!c->second.is_allocated()) throw std::runtime_error("cm1k restart: column '" + x.name + "' is not allocated");
      out.columns.emplace_back(x.name, c->second);
      continue;
    }
    if (const auto i = f.f2.find(x.name); i != f.f2.end()) out.items.push_back(item2(x.name, i->second, x.halo));
    else if (const auto k = f.f3.find(x.name); k != f.f3.end()) out.items.push_back(item3(x.name, k->second.a, k->second.stag, x.halo, nz));
    else throw std::runtime_error("cm1k restart: process '" + p.name() + "' carries '" + x.name + "', which is not a registered field");
    check_bounds(d, out.items.back());
  }
  for (const auto& [name, v] : r.scalars()) {
    out.scalars.emplace_back(scalar_name(p, name), *v);
    if (out.scalars.back().first.find_first_of(" \t\n") != std::string::npos)
      throw std::runtime_error("cm1k restart: the name '" + out.scalars.back().first + "' of a scalar has a space");
  }
  return out;
}

// Everything that a restart file of this model holds.
Contents local_contents(const Config& c, const Decomp& d, const FieldRegistry& f, const std::set<std::string>& core,
                      const std::vector<std::unique_ptr<Process>>& proc, const std::vector<std::vector<std::string>>& owned) {
  Contents out = core_contents(c, d, f, core);
  std::set<std::string> known = core, scalars;
  for (std::size_t n = 0; n < proc.size(); ++n) {
    RestartFields r;
    auto x = process_contents(*proc[n], owned[n], d, f, c.nz, r);
    known.insert(owned[n].begin(), owned[n].end());
    out.columns.insert(out.columns.end(), x.columns.begin(), x.columns.end());
    out.items.insert(out.items.end(), x.items.begin(), x.items.end());
    out.scalars.insert(out.scalars.end(), x.scalars.begin(), x.scalars.end());
    out.optional.insert(x.optional.begin(), x.optional.end());
  }
  for (const auto& [name, v] : out.scalars)
    if (!scalars.insert(name).second) throw std::runtime_error("cm1k restart: two scalars are called '" + name + "'");
  auto check = [&](const auto& fields) {
    for (const auto& [name, a] : fields)
      if (!known.count(name))
        throw std::runtime_error("cm1k restart: field '" + name + "' was not registered by a process in initialize(), so it is unknown whether it must be saved");
  };
  check(f.f1); check(f.f2); check(f.f3);
  return out;
}

// Runs make() and compares the result between ranks. Collective.
template <typename Make>
Contents agreed(const Decomp& d, bool writing, const Make& make) {
  Contents c;
  std::string error;
  try { c = make(); } catch (const std::exception& e) { error = e.what(); }
  check_agreement(d, c, error, writing);
  return c;
}

} // namespace

struct RestartReader {
  NcFile file;
  RestartStats st;
  Buffer buf;
  HostBuffer host;
  std::set<std::string> used;
  std::map<std::string, double> numbers = {};
  double number(const std::string& name) const {
    const auto n = numbers.find(name);
    if (n == numbers.end()) throw std::runtime_error("cm1k restart: the file has no " + name);
    return n->second;
  }
  void read(const Decomp& d, Contents& c) {
    for (const auto& [name, a] : c.columns) { read_column(file, d, name, a); used.insert(name); }
    for (auto& x : c.items) { read_item(file, d, x, buf, host, st); used.insert(x.name); }
  }
};

std::map<std::string, std::uint64_t> Model::restart_checksums() {
  const auto [columns, items, scalars, optional] = agreed(m_d, true, [&] { return local_contents(m_c, m_d, m_fields, m_core, m_proc, m_owned); });
  const auto s = checksums(m_d, items);
  std::map<std::string, std::uint64_t> out;
  for (const auto& [name, a] : columns) out["column " + name] = column_checksum(a.to_host());
  Numbers numbers{{"nstep", m_nstep}, {"mtime", m_mtime}, {"mass1", m_dyn->mass1()}};
  for (const double x : m_time.pack()) numbers.emplace_back("time_control_" + std::to_string(numbers.size() - 3), x);
  numbers.insert(numbers.end(), scalars.begin(), scalars.end());
  for (const auto& [name, v] : numbers) out["number " + name] = Kokkos::bit_cast<std::uint64_t>(v);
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

  auto [columns, items, scalars, optional] = agreed(m_d, true, [&] { return local_contents(m_c, m_d, m_fields, m_core, m_proc, m_owned); });
  {
    const auto s = checksums(m_d, items);      // attributes come before the data
    for (std::size_t n = 0; n < items.size(); ++n) items[n].sum = s[n];
  }
  for (const auto& x : items)
    st.bytes += double(x.nk)*double(m_d.ny + (x.stag == Stagger::V))*double(m_d.nx + (x.stag == Stagger::U))*sizeof(Real);

  const std::string tmp = path + ".tmp";       // renamed when it is complete
  double t1 = MPI_Wtime();
  NcFile f = NcFile::create(comm, tmp, NcFile::Format::Large, default_stripes(st.bytes, comm), hints);
  const int g = NcFile::global;
  f.att(g, "title", "cm1k restart file");
  f.att(g, "format_version", kFormatVersion);
  f.att(g, "written_by_ranks", m_d.numprocs);
  Numbers numbers{{"nstep", m_nstep}, {"mtime", m_mtime}, {"mass1", m_dyn->mass1()}};
  for (const auto& x : options(m_c)) numbers.push_back(x);
  {
    const auto t = m_time.pack();
    for (std::size_t n = 0; n < t.size(); ++n) numbers.emplace_back("time_control_" + std::to_string(n), t[n]);
  }
  for (const auto& x : scalars) numbers.push_back(x);
  std::string names;
  for (const auto& [name, v] : numbers) { f.att(g, name, v); names += (names.empty() ? "" : " ") + name; }
  f.att(g, "numbers", names);                  // those that the checksum covers
  put_checksum(f, g, checksum_of(numbers));

  const int dx = f.def_dim("ni", m_d.nx), dy = f.def_dim("nj", m_d.ny), dz = f.def_dim("nk", m_c.nz);
  const int dx1 = f.def_dim("nip1", m_d.nx + 1), dy1 = f.def_dim("njp1", m_d.ny + 1), dz1 = f.def_dim("nkp1", m_c.nz + 1);
  std::map<int, int> dim_of_length;            // columns, with their ghost levels
  std::vector<int> column_id;
  for (const auto& [name, a] : columns) {
    const int n = a.extent(0);
    if (!dim_of_length.count(n)) dim_of_length[n] = f.def_dim("column" + std::to_string(n), n);
    column_id.push_back(f.def_var(name, nctype_of<Real>(), {dim_of_length[n]}));
    put_checksum(f, column_id.back(), column_checksum(a.to_host()));
    if (optional.count(name)) f.att(column_id.back(), "optional", 1);
  }
  for (auto& x : items) {
    std::vector<int> dims{x.stag == Stagger::W ? dz1 : dz, x.stag == Stagger::V ? dy1 : dy, x.stag == Stagger::U ? dx1 : dx};
    if (x.flat) dims.erase(dims.begin());
    x.varid = f.def_var(x.name, nctype_of<Real>(), dims);
    put_checksum(f, x.varid, x.sum);
    if (optional.count(x.name)) f.att(x.varid, "optional", 1);
  }
  f.enddef();

  std::size_t n1 = 0;
  for (const auto& [name, a] : columns) {        // rank 0 writes them
    const auto col = a.to_host();
    f.put(column_id[n1++], {0}, {m_d.myid == 0 ? a.extent(0) : 0}, col.data());
  }
  st.io_seconds += MPI_Wtime() - t1;

  FieldWriter writer(m_d, NcBand{});
  for (const auto& x : items) {
    Stopwatch t(st.io_seconds);
    if (x.flat) writer.put_level(f, x.varid, -1, x.a, 1);
    else writer.put(f, x.varid, -1, x.a, x.stag, 1, x.nk);
  }
  {
    Stopwatch t(st.io_seconds);
    f.sync();
    f.close();
  }
  MPI_Barrier(comm);                           // every rank has closed it without an error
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
  m_started = false;                           // until everything has been read and verified
  m_restart.reset();
  auto r = std::make_shared<RestartReader>(RestartReader{NcFile::open(comm, path, false, hints), {}, {}, {}, {}});
  NcFile& f = r->file;
  if (!f.has_att(NcFile::global, "format_version") || int(f.att_double(NcFile::global, "format_version")) != kFormatVersion)
    throw std::runtime_error("cm1k restart: " + path + " is not a restart file of this version");
  Numbers numbers;
  {
    std::istringstream names(f.att_text(NcFile::global, "numbers"));
    for (std::string n; names >> n;) numbers.emplace_back(n, f.att_double(NcFile::global, n));
  }
  if (checksum_of(numbers) != get_checksum(f, NcFile::global)) damaged("header");
  r->numbers.insert(numbers.begin(), numbers.end());
  const auto now = options(m_c);
  for (std::size_t n = 0; n < now.size(); ++n) {
    const auto& [name, v] = now[n];
    const auto old = r->numbers.find(name);
    if (old != r->numbers.end() && old->second == v) continue;
    if (n < kRequired) throw std::runtime_error("cm1k restart: " + path + " was written with another " + name);
    if (old == r->numbers.end()) continue;     // an option that the old version did not have
    char line[160];
    std::snprintf(line, sizeof line, "%s from %.9g to %.9g", name.c_str(), old->second, v);
    r->st.changed.push_back(line);
  }

  auto core = core_contents(m_c, m_d, m_fields, m_core);
  r->read(m_d, core);
  m_reader = r;                                // start() restores each process after initializing it
  m_saved_time.clear();
  for (int n = 0; r->numbers.count("time_control_" + std::to_string(n)); ++n) m_saved_time.push_back(r->number("time_control_" + std::to_string(n)));
  try { start(int(r->number("nstep")), r->number("mtime"), r->number("mass1")); }
  catch (...) { m_reader.reset(); m_started = false; throw; }
  m_reader.reset();
  m_started = false;

  // A field that nobody reads means that the options differ.
  for (const auto& name : f.var_names())
    if (!r->used.count(name) && !f.has_att(f.var(name), "optional"))
      throw std::runtime_error("cm1k restart: " + path + " holds '" + name + "', which no component of this run reads");
  for (const auto& [name, v] : r->numbers)
    if (name.find('.') != std::string::npos && !r->used.count(name) && name.rfind("budget.", 0) != 0)   // budgets may be switched off
      throw std::runtime_error("cm1k restart: " + path + " holds '" + name + "', which no process of this run reads");
  m_from_restart = m_started = true;
  f.close();
  auto st = r->st;
  Kokkos::fence();
  MPI_Barrier(comm);
  st.seconds = MPI_Wtime() - t0;
  MPI_Allreduce(MPI_IN_PLACE, &st.io_seconds, 1, MPI_DOUBLE, MPI_MAX, comm);
  return st;
}

void Model::restore_process(Process& p, const std::vector<std::string>& owned) {
  RestartFields r;
  auto c = agreed(m_d, false, [&] { return process_contents(p, owned, m_d, m_fields, m_c.nz, r); });
  std::erase_if(c.columns, [&](const auto& x) { return c.optional.count(x.first) && !m_reader->file.has_var(x.first); });
  std::erase_if(c.items, [&](const Item& x) { return c.optional.count(x.name) && !m_reader->file.has_var(x.name); });
  m_reader->read(m_d, c);
  for (const auto& [name, v] : r.scalars()) {
    if (r.optional_scalar(name) && !m_reader->numbers.count(scalar_name(p, name))) continue;
    *v = m_reader->number(scalar_name(p, name)); m_reader->used.insert(scalar_name(p, name));
  }
  fill_halos(m_d, c.items);
}

#endif

} // namespace cm1k
