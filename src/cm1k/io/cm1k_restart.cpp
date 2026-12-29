#include "io/cm1k_restart.hpp"

#include "driver/cm1k_model.hpp"

#include <algorithm>
#include <cerrno>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <map>
#include <memory>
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
RestartStats Model::write_restart(const std::string&, const RestartOptions&) { unavailable(); }
std::string restart_part(const std::string& path, int) { return path; }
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
    sum += restart_point_hash(a(i, j, k), i0 + std::uint64_t(i), j0 + std::uint64_t(j), std::uint64_t(k), nx, ny);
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
  const auto sum = [](const auto& file) { return file ? file->checksum() : 0.0; };
  return {{"dx", c.dx}, {"dy", c.dy}, {"dz", c.dz}, {"ptype", c.ptype}, {"testcase", c.testcase}, {"cm1setup", c.cm1setup},
          {"dtl", c.dtl}, {"sgsmodel", c.sgsmodel}, {"radopt", c.radopt}, {"apmasscon", c.apmasscon}, {"irdamp", c.irdamp},
          {"icor", c.icor}, {"lspgrad", c.lspgrad}, {"bbc", c.bbc}, {"tbc", c.tbc}, {"advwenos", c.advwenos},
          {"advwenov", c.advwenov}, {"advords", c.advords}, {"advordv", c.advordv}, {"fcor", c.fcor}, {"kdiv", c.kdiv}, {"alph", c.alph}, {"rdalpha", c.rdalpha}, {"zd", c.zd},
          {"imove", c.imove}, {"umove", c.umove}, {"vmove", c.vmove}, {"ihail", c.ihail}, {"irain", c.irain}, {"ndcnst", c.ndcnst},
          {"tconfig", t.tconfig}, {"ramp_sgs", t.ramp_sgs}, {"ramp_time", t.ramp_time}, {"sfcmodel", f.sfcmodel},
          {"isfcflx", f.isfcflx}, {"cecd", f.cecd}, {"set_flx", f.set_flx}, {"set_znt", f.set_znt}, {"set_ust", f.set_ust},
          {"cnstcd", f.cnstcd}, {"cnstce", f.cnstce}, {"cnst_shflx", f.cnst_shflx}, {"cnst_lhflx", f.cnst_lhflx},
          {"cnst_znt", f.cnst_znt}, {"sfc_z0h", f.z0h}, {"cnst_ust", f.cnst_ust}, {"tsk0", f.tsk0},
          {"viscosity", c.viscosity}, {"pr_num", c.pr_num}, {"output_rain", c.output_rain},
          {"adapt_dt", c.adapt_dt}, {"cfl_sum", c.cfl_sum}, {"tapfrq", c.tapfrq}, {"rstfrq", c.rstfrq}, {"statfrq", c.statfrq}, {"diagfrq", c.diagfrq}, {"hifrqfrq", c.hifrqfrq},
          {"dtrad", r.dtrad}, {"ctrlat", r.ctrlat}, {"ctrlon", r.ctrlon}, {"year", r.year}, {"month", r.month}, {"day", r.day},
          {"hour", r.hour}, {"minute", r.minute}, {"second", r.second}, {"rad_full_sun", r.full_sun}, {"fix_rad_heating", r.fix_heating}, {"fix_rad_clouds", r.fix_clouds}, {"fix_first_dt", c.fix_first_dt},
          {"rad_index_seeds", r.index_seeds}, {"tke_shear", c.tke_shear}, {"smag_cs", c.smag_cs}, {"smag_wall", c.smag_wall}, {"rain_fall", c.rain_fall}, {"rain_vent", c.rain_vent}, {"weno_rain", c.weno_rain}, {"drop_fall", c.drop_fall}, {"drop_law", c.drop_law}, {"auto_fac", c.auto_fac}, {"auto_nd", c.auto_nd}, {"ft_qt_fac", c.ft_qt_fac}, {"fix_wdiff", c.fix_wdiff}, {"fix_free_slip", c.fix_free_slip}, {"fix_calm_znt", c.fix_calm_znt},
          {"input_sounding", c.sounding.checksum()}, {"sounding_thl_qt", !c.sounding.empty() && c.sounding.thetal_qt}, {"lsforce_tv", sum(c.lsforce_tv)}, {"radheat_tv", sum(c.radheat_tv)}, {"lsnudge_tv", sum(c.lsnudge_tv)}, {"lsnudge_tv_rate", sum(c.lsnudge_rate)},
          {"sst_tv", sum(c.sst_tv)}, {"fix_cloud_start", c.fix_cloud_start}, {"fix_clip_water", c.fix_clip_water}, {"fix_mp_rounding", c.fix_mp_rounding}, {"fix_top_subsidence", c.fix_top_subsidence}, {"fix_water_mass", c.fix_water_mass},
          {"do_subcloud_homog", c.subcloud_homog}, {"homog_vapour", c.homog_vapour}, {"fix_homog_means", c.fix_homog_means},
          {"ps_tv", sum(c.ps_tv)}, {"rad_tv", sum(r.above_tv)}, {"sun_lat_tv", sum(r.lat_tv)}, {"sun_lon_tv", sum(r.lon_tv)}, {"sfc_albedo", r.albedo}, {"sfc_emiss", r.emiss}, {"co2_ppm", r.co2_ppm}, {"ch4_ppm", r.ch4_ppm},
          {"n2o_ppm", r.n2o_ppm}, {"sfc_qsat_factor", f.qsat_factor},
          {"psolver", c.psolver}, {"idiss", c.idiss}, {"lsnudge_qv", c.nudging.do_qv}, {"lsnudge_tau", c.nudging.tau}, {"lsnudge_zmin", c.nudging.zmin},
          {"lsnudge_start", c.nudging.start}, {"lsnudge_end", c.nudging.end}, {"prcl_start", c.parcels.start},
          {"lsnudge_ramp_time", c.nudging.ramp}, {"lsnudge_file", c.nudging.checksum}, {"lsnudge_u", c.nudging.do_u}, {"lsnudge_v", c.nudging.do_v}, {"lsnudge_th", c.nudging.do_th},
          {"lu0", f.lu0}, {"lba_flx_const", f.lba_const}, {"lba_shflx", f.lba_shflx}, {"lba_lhflx", f.lba_lhflx}, {"shflx_tv", sum(c.shflx_tv)}, {"lhflx_tv", sum(c.lhflx_tv)},
          {"rad_fixed_sza", r.fixed_sza}, {"rad_sza_deg", r.sza_deg}, {"rad_fixed_solcon", r.fixed_solcon}, {"rad_rcemip_ozone", r.rcemip_ozone},
          {"rad_no_cfc", r.no_cfc}, {"sfc_min_wind", f.min_wind}, {"fix_bomex_cooling", c.fix_bomex_cooling}};
}

// fix_water_mass: the water made and not yet removed, and the water removed (kg/m2)
Numbers water_account(const Config& c, const Dyncore& d) {
  if (!c.fix_water_mass) return {};
  return {{"water_made", d.water_made()}, {"water_removed", d.water_removed()}};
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

// The file or files of one restart, as this rank sees them. A part holds whole
// rows of the domain, and this rank opens those that hold some of its rows,
// together with the other ranks that need them. The parts are taken in rounds:
// in each round a rank has at most one part, so all ranks of a part meet there.
struct RestartPart {
  NcFile file;
  int j0 = 0, ny = 0;                          // rows of the domain in this file, from 0
  MPI_Comm comm = MPI_COMM_NULL;
};

std::vector<RestartPart> open_parts(const Decomp& d, const std::string& path, const IoHints& hints) {
  const MPI_Comm comm = comm_of(d);
  std::vector<RestartPart> out;
  // how many, and the first row of each (rank 0 looks): nothing if it is one file
  int n = 0;
  std::vector<int> first;
  std::string error, id;
  if (d.myid == 0 && !std::ifstream(path).good()) {
    try {
      NcFile f = NcFile::open(MPI_COMM_SELF, restart_part(path, 0));
      n = int(f.att_double(NcFile::global, "parts"));
      id = f.att_text(NcFile::global, "restart_id");
      f.close();
      for (int p = 0; p < n; ++p) {
        NcFile g = NcFile::open(MPI_COMM_SELF, restart_part(path, p));
        if (int(g.att_double(NcFile::global, "part")) != p || int(g.att_double(NcFile::global, "parts")) != n || g.att_text(NcFile::global, "restart_id") != id)
          throw std::runtime_error("cm1k restart: " + restart_part(path, p) + " belongs to another restart than part 0");
        first.push_back(int(g.att_double(NcFile::global, "first_row")) - 1);
        const int rows = int(g.dim_len("nj")), end = first.back() + rows;
        if (p == 0) first[0] = 0;
        if (p == n - 1 && end != d.ny) throw std::runtime_error("cm1k restart: the parts of " + path + " hold " + std::to_string(end) + " rows, and this run has " + std::to_string(d.ny));
        g.close();
      }
    } catch (const std::exception& e) { error = e.what(); n = -1; }
  }
  MPI_Bcast(&n, 1, MPI_INT, 0, comm);
  if (n < 0) throw std::runtime_error(d.myid == 0 ? error : "cm1k restart: rank 0 cannot read " + path);
  if (n == 0) {
    out.push_back({NcFile::open(comm, path, false, hints), 0, d.ny, MPI_COMM_NULL});
    return out;
  }
  first.resize(std::size_t(n));
  MPI_Bcast(first.data(), n, MPI_INT, 0, comm);
  first.push_back(d.ny);
  // u is read up to ni + 1 and v up to nj + 1
  const int low = d.myj1 - 1, high = std::min(d.myj2, d.ny - 1);      // rows this rank needs, from 0
  auto part_of = [&](int row) { return int(std::upper_bound(first.begin(), first.end() - 1, row) - first.begin()) - 1; };
  const int p1 = part_of(low), p2 = part_of(high);
  int rounds = p2 - p1 + 1;
  MPI_Allreduce(MPI_IN_PLACE, &rounds, 1, MPI_INT, MPI_MAX, comm);
  for (int r = 0; r < rounds; ++r) {
    int mine = MPI_UNDEFINED;
    for (int p = p1; p <= p2; ++p) if (p % rounds == r) mine = p;
    MPI_Comm c;
    MPI_Comm_split(comm, mine, d.myid, &c);
    if (c == MPI_COMM_NULL) continue;
    out.push_back({NcFile::open(c, restart_part(path, mine), false, hints), first[std::size_t(mine)], first[std::size_t(mine) + 1] - first[std::size_t(mine)], c});
  }
  // the opened files are the ones that rank 0 saw
  int length = int(id.size()), other = 0;
  MPI_Bcast(&length, 1, MPI_INT, 0, comm);
  id.resize(std::size_t(length));
  MPI_Bcast(id.data(), length, MPI_CHAR, 0, comm);
  for (const auto& p : out) if (p.file.att_text(NcFile::global, "restart_id") != id) other = 1;
  MPI_Allreduce(MPI_IN_PLACE, &other, 1, MPI_INT, MPI_MAX, comm);
  if (other) throw std::runtime_error("cm1k restart: " + path + " was replaced while it was opened");
  return out;
}

// Collective: reads a column and verifies it.
void read_column(const std::vector<RestartPart>& parts, const Decomp& d, const std::string& name, const FArray1& a) {
  int bad = 0;
  auto col = a.to_host();
  for (const auto& p : parts) {
    const NcFile& f = p.file;
    const int id = f.var(name);
    if (f.type(id) != nctype_of<Real>()) throw std::runtime_error("cm1k restart: column " + name + " has another precision than this build");
    if (f.shape(id) != std::vector<std::int64_t>{a.extent(0)})
      throw std::runtime_error("cm1k restart: column " + name + " has another number of levels than in this run");
    f.get(id, {0}, {a.extent(0)}, col.data());
    bad |= column_checksum(col) != get_checksum(f, id);
  }
  MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_MAX, comm_of(d));
  if (bad) damaged(name);
  a.deep_copy_from(col);
}

// Collective: reads one array into owned points and verifies it.
void read_item(const std::vector<RestartPart>& parts, const Decomp& d, Item& x, Buffer& buf, HostBuffer& host, RestartStats& st) {
  const Part p(d, x, true);
  if (host.extent(0) < p.size()) {
    host = HostBuffer();                       // free the old one first
    host = HostBuffer(Kokkos::view_alloc("restart_host", Kokkos::WithoutInitializing), p.size());
  }
  std::vector<Real> some;
  for (const auto& q : parts) {
    const NcFile& f = q.file;
    const int id = f.var(x.name);
    const bool last = q.j0 + q.ny == d.ny;
    if (f.type(id) != nctype_of<Real>())
      throw std::runtime_error("cm1k restart: field " + x.name + " has another precision than this build");
    const int rows = q.ny + (x.stag == Stagger::V && last);
    if (f.shape(id) != extents(x, x.nk, rows, d.nx + (x.stag == Stagger::U))) throw std::runtime_error("cm1k restart: field " + x.name + " has another shape than in this run");
    // the rows of this rank that the file holds: from j1 on, counted in the rank
    const int j1 = std::max(0, q.j0 - (d.myj1 - 1)), j2 = std::min(p.nj, q.j0 + rows - (d.myj1 - 1)), nj = std::max(0, j2 - j1);
    Stopwatch t(st.io_seconds);
    const auto start = extents(x, 0, nj > 0 ? d.myj1 - 1 + j1 - q.j0 : 0, d.myi1 - 1), count = extents(x, nj > 0 ? p.nk : 0, nj, p.ni);
    if (nj == p.nj) { f.get(id, start, count, host.data()); continue; }
    some.resize(std::size_t(p.ni)*std::size_t(nj)*std::size_t(p.nk) + 1);
    f.get(id, start, count, some.data());
    const std::size_t line = std::size_t(p.ni)*std::size_t(nj);
    for (int k = 0; k < p.nk; ++k) std::copy_n(some.data() + line*std::size_t(k), line, host.data() + p.level()*std::size_t(k) + std::size_t(p.ni)*std::size_t(j1));
  }
  unpack(x.a, p, host, buf);
  x.sum = get_checksum(parts.front().file, parts.front().file.var(x.name));
  if (checksums(d, {x})[0] != x.sum) damaged(x.name);
  st.bytes += double(x.nk)*double(d.ny + (x.stag == Stagger::V))*double(d.nx + (x.stag == Stagger::U))*sizeof(Real);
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
  std::vector<RestartPart> parts;
  RestartStats st;
  Buffer buf;
  HostBuffer host;
  std::set<std::string> used;
  std::map<std::string, double> numbers = {};
  RestartReader(const Decomp& d, const std::string& path, const IoHints& hints) : parts(open_parts(d, path, hints)) {}
  void close() {
    for (auto& p : parts) { p.file.close(); if (p.comm != MPI_COMM_NULL) MPI_Comm_free(&p.comm); }
  }
  bool has(const std::string& name) const { return parts.front().file.has_var(name); }
  double number(const std::string& name) const {
    const auto n = numbers.find(name);
    if (n == numbers.end()) throw std::runtime_error("cm1k restart: the file has no " + name);
    return n->second;
  }
  void read(const Decomp& d, Contents& c) {
    for (const auto& [name, a] : c.columns) { read_column(parts, d, name, a); used.insert(name); }
    for (auto& x : c.items) { read_item(parts, d, x, buf, host, st); used.insert(x.name); }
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
  for (const auto& x : water_account(m_c, *m_dyn)) numbers.push_back(x);
  for (const auto& [name, v] : numbers) out["number " + name] = Kokkos::bit_cast<std::uint64_t>(v);
  for (std::size_t n = 0; n < items.size(); ++n) out[items[n].name] = s[n];
  return out;
}

RestartStats Model::write_restart(const std::string& path, const RestartOptions& o) {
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

  // What the files hold besides the fields, in host memory. From here on
  // nothing but FieldWriter uses Kokkos, so the rest may run in the background.
  struct Column { std::string name; std::vector<Real> x; std::uint64_t sum; bool optional; };
  struct Field { std::string name; Stagger stag; bool flat; std::uint64_t sum; bool optional; };
  std::vector<Column> col;
  std::vector<Field> field;
  for (const auto& [name, a] : columns) {
    const auto h = a.to_host();
    col.push_back({name, std::vector<Real>(h.data(), h.data() + a.extent(0)), column_checksum(h), optional.count(name) > 0});
  }
  for (const auto& x : items) field.push_back({x.name, x.stag, x.flat, x.sum, optional.count(x.name) > 0});
  Numbers numbers{{"nstep", m_nstep}, {"mtime", m_mtime}, {"mass1", m_dyn->mass1()}};
  for (const auto& x : options(m_c)) numbers.push_back(x);
  {
    const auto t = m_time.pack();
    for (std::size_t n = 0; n < t.size(); ++n) numbers.emplace_back("time_control_" + std::to_string(n), t[n]);
  }
  for (const auto& x : scalars) numbers.push_back(x);
  for (const auto& x : water_account(m_c, *m_dyn)) numbers.push_back(x);
  Hash id;                                     // the same in all parts of one restart
  id.add(checksum_of(numbers));
  for (const auto& x : col) { id.add(x.name); id.add(x.sum); }
  for (const auto& x : field) { id.add(x.name); id.add(x.sum); }

  auto band = std::make_shared<NcBand>(NcBand::make(m_d, o.files));      // part of the domain in this rank's file
  const bool split = o.files > 1;
  const auto write = [=, d = m_d, nz = m_c.nz, hints = o.hints, files = o.files, bytes = st.bytes](MPI_Comm all, const std::function<void(NcFile&, const std::vector<int>&)>& fields) {
    const std::string mine = split ? restart_part(path, band->index) : path, tmp = mine + ".tmp";    // renamed when all are complete
    const MPI_Comm bc = band->comm;
    int rank = 0;
    MPI_Comm_rank(bc, &rank);
    NcFile f = NcFile::create(bc, tmp, NcFile::Format::Large, default_stripes(bytes/files, bc), hints);
    const int g = NcFile::global;
    f.att(g, "title", "cm1k restart file");
    f.att(g, "format_version", kFormatVersion);
    f.att(g, "written_by_ranks", d.numprocs);
    if (split) {
      f.att(g, "part", band->index);
      f.att(g, "parts", files);
      f.att(g, "first_row", band->j0 + 1);
      char s[17];
      std::snprintf(s, sizeof s, "%016" PRIx64, id.h);
      f.att(g, "restart_id", s);
    }
    std::string names;
    for (const auto& [name, v] : numbers) { f.att(g, name, v); names += (names.empty() ? "" : " ") + name; }
    f.att(g, "numbers", names);                  // those that the checksum covers
    put_checksum(f, g, checksum_of(numbers));

    const int dx = f.def_dim("ni", d.nx), dy = f.def_dim("nj", band->ny), dz = f.def_dim("nk", nz);
    const int dx1 = f.def_dim("nip1", d.nx + 1), dy1 = f.def_dim("njp1", band->ny + band->last), dz1 = f.def_dim("nkp1", nz + 1);
    std::map<int, int> dim_of_length;            // columns, with their ghost levels
    std::vector<int> column_id, field_id;
    for (const auto& x : col) {
      const int n = int(x.x.size());
      if (!dim_of_length.count(n)) dim_of_length[n] = f.def_dim("column" + std::to_string(n), n);
      column_id.push_back(f.def_var(x.name, nctype_of<Real>(), {dim_of_length[n]}));
      put_checksum(f, column_id.back(), x.sum);
      if (x.optional) f.att(column_id.back(), "optional", 1);
    }
    for (const auto& x : field) {
      std::vector<int> dims{x.stag == Stagger::W ? dz1 : dz, x.stag == Stagger::V ? dy1 : dy, x.stag == Stagger::U ? dx1 : dx};
      if (x.flat) dims.erase(dims.begin());
      field_id.push_back(f.def_var(x.name, nctype_of<Real>(), dims));
      put_checksum(f, field_id.back(), x.sum);
      if (x.optional) f.att(field_id.back(), "optional", 1);
    }
    f.enddef();
    for (std::size_t n = 0; n < col.size(); ++n)   // the first rank of the file writes them
      f.put(column_id[n], {0}, {rank == 0 ? std::int64_t(col[n].x.size()) : 0}, col[n].x.data());
    fields(f, field_id);
    f.sync();
    f.close();
    MPI_Barrier(all);                            // every rank has closed its file without an error
    // Parts of an earlier restart at this path must not mix with these: the first
    // part goes first and comes back last, and reading starts with it.
    auto on_all = [&](int err, const std::string& what) {
      MPI_Allreduce(MPI_IN_PLACE, &err, 1, MPI_INT, MPI_MAX, all);
      if (err) throw std::runtime_error("cm1k restart: cannot " + what + ": " + std::strerror(err));
    };
    if (split) {
      int err = 0;
      // a restart in one file at this path too, because reading looks for that first
      for (const std::string& old : {mine, path})
        if (rank == 0 && band->index == 0 && std::remove(old.c_str()) && errno != ENOENT) err = errno;
      on_all(err, "replace " + restart_part(path, 0));
    }
    for (const bool first : {false, true}) {
      int err = 0;
      if (rank == 0 && (band->index == 0) == first && std::rename(tmp.c_str(), mine.c_str())) err = errno ? errno : 1;
      on_all(err, "rename " + path + ".tmp or one of its parts");
    }
  };

  FieldWriter writer(m_d, *band);
  const auto put_fields = [&](NcFile& f, const std::vector<int>& var) {
    for (std::size_t n = 0; n < items.size(); ++n) {
      const auto& x = items[n];
      if (x.flat) writer.put_level(f, var[n], -1, x.a, 1);
      else writer.put(f, var[n], -1, x.a, x.stag, 1, x.nk);
    }
  };
  if (o.queue && o.queue->room(st.bytes)) {
    auto pieces = std::make_shared<std::vector<FieldWriter::Piece>>();
    writer.collect(pieces.get());
    NcFile none = NcFile::none();
    std::vector<int> number;
    for (std::size_t n = 0; n < items.size(); ++n) number.push_back(int(n));
    put_fields(none, number);
    st.background = true;
    st.seconds = st.io_seconds = MPI_Wtime() - t0;
    o.queue->submit([=, all = o.queue->comm(), done = o.done] {
      const double t1 = MPI_Wtime();
      write(all, [&](NcFile& f, const std::vector<int>& var) { FieldWriter::write(f, *pieces, var); });
      band->free();
      auto s = st;
      s.io_seconds = MPI_Wtime() - t1;
      MPI_Allreduce(MPI_IN_PLACE, &s.io_seconds, 1, MPI_DOUBLE, MPI_MAX, all);
      if (done) done(s);
    });
    return st;
  }
  if (o.queue) o.queue->wait();
  const double t1 = MPI_Wtime();
  write(comm, put_fields);
  band->free();
  st.seconds = MPI_Wtime() - t0;
  st.io_seconds = MPI_Wtime() - t1;
  MPI_Allreduce(MPI_IN_PLACE, &st.io_seconds, 1, MPI_DOUBLE, MPI_MAX, comm);
  if (o.done) o.done(st);
  return st;
}

std::string restart_part(const std::string& path, int part) {
  char s[16];
  std::snprintf(s, sizeof s, "_part%04d", part);
  const bool nc = path.size() > 3 && path.compare(path.size() - 3, 3, ".nc") == 0;
  return (nc ? path.substr(0, path.size() - 3) : path) + s + ".nc";
}

RestartStats Model::load_restart(const std::string& path, const IoHints& hints) {
  const MPI_Comm comm = comm_of(m_d);
  MPI_Barrier(comm);
  const double t0 = MPI_Wtime();
  m_started = false;                           // until everything has been read and verified
  m_restart.reset();
  auto r = std::make_shared<RestartReader>(m_d, path, hints);
  const NcFile& f = r->parts.front().file;     // attributes are the same in all parts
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
  // what a file without the name was run with: it is from before the option
  const std::map<std::string, double> before_option = {{"cfl_sum", 0}, {"fix_rad_heating", 0}, {"fix_rad_clouds", 0}, {"fix_first_dt", 0}, {"hifrqfrq", 0}, {"fix_free_slip", 0}, {"fix_calm_znt", 0}, {"fix_clip_water", 0}, {"fix_mp_rounding", 0}, {"fix_top_subsidence", 0}, {"fix_water_mass", 0}, {"sfc_z0h", 0},
                                                       {"advords", 5}, {"advordv", 5}, {"ps_tv", 0}, {"radheat_tv", 0}, {"rad_tv", 0}, {"sun_lat_tv", 0}, {"sun_lon_tv", 0},
                                                       {"sfc_albedo", double(8.0_r/100.0_r)}, {"sfc_emiss", double(0.98_r)}, {"co2_ppm", -1}, {"ch4_ppm", -1}, {"n2o_ppm", -1}, {"sfc_qsat_factor", 1}, {"rain_fall", 0}, {"rain_vent", 1}, {"weno_rain", 0}, {"drop_fall", 1}, {"drop_law", 0}, {"auto_fac", 1}, {"auto_nd", 0}, {"ft_qt_fac", 1},
                                                       {"do_subcloud_homog", 0}, {"smag_cs", 0}, {"smag_wall", 0}, {"homog_vapour", 1}, {"fix_homog_means", 0}};
  for (std::size_t n = 0; n < now.size(); ++n) {
    const auto& [name, v] = now[n];
    auto old = r->numbers.find(name);
    if (const auto before = before_option.find(name); old == r->numbers.end() && before != before_option.end())
      old = r->numbers.emplace(name, before->second).first;
    if (old != r->numbers.end() && old->second == v) continue;
    if (n < kRequired) throw std::runtime_error("cm1k restart: " + path + " was written with another " + name);
    if (old == r->numbers.end()) continue;     // an option that the old version did not have
    // the base state in the file is that of the old sounding; the radiation would use the new one above the model top
    if (name == "input_sounding") throw std::runtime_error("cm1k restart: " + path + " was written with another input_sounding");
    if (name == "sounding_thl_qt") throw std::runtime_error("cm1k restart: " + path + " was written with another snd_thl_qt or isnd");
    // the columns of the file are part of the restart state and nothing would replace them
    if (name == "lsforce_tv" && v == 0.0) throw std::runtime_error("cm1k restart: " + path + " was written with do_lsforce_tv; it cannot be switched off");
    if (name == "radheat_tv" && v == 0.0) throw std::runtime_error("cm1k restart: " + path + " was written with do_radheat_tv; it cannot be switched off");
    char line[200];
    const bool new_step_rule = name == "cfl_sum" && old->second == 0.0 && v != 0.0;
    std::snprintf(line, sizeof line, "%s from %.9g to %.9g%s", name.c_str(), old->second, v,
                  new_step_rule ? ": the time step now also limits the sum of the Courant numbers; cfl_sum = 0 in &param2 keeps the old rule" : "");
    r->st.changed.push_back(line);
  }

  auto core = core_contents(m_c, m_d, m_fields, m_core);
  r->read(m_d, core);
  m_reader = r;                                // start() restores each process after initializing it
  m_saved_time.clear();
  for (int n = 0; r->numbers.count("time_control_" + std::to_string(n)); ++n) m_saved_time.push_back(r->number("time_control_" + std::to_string(n)));
  try { start(int(r->number("nstep")), r->number("mtime"), r->number("mass1"));
    if (m_c.fix_water_mass && r->numbers.count("water_made")) m_dyn->set_water_account(r->number("water_made"), r->number("water_removed")); }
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
  r->close();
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
  std::erase_if(c.columns, [&](const auto& x) { return c.optional.count(x.first) && !m_reader->has(x.first); });
  std::erase_if(c.items, [&](const Item& x) { return c.optional.count(x.name) && !m_reader->has(x.name); });
  m_reader->read(m_d, c);
  for (const auto& [name, v] : r.scalars()) {
    if (r.optional_scalar(name) && !m_reader->numbers.count(scalar_name(p, name))) continue;
    *v = m_reader->number(scalar_name(p, name)); m_reader->used.insert(scalar_name(p, name));
  }
  fill_halos(m_d, c.items);
}

#endif

} // namespace cm1k
