#include "cm1k_dump_io.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace cm1k {

namespace fs = std::filesystem;

std::string DumpReader::step_dir(const std::string& root, int nstep, const std::string& stage, int rank) {
  char buf[32];
  fs::path p(root);
  if (multi_rank(root)) {
    std::snprintf(buf, sizeof(buf), "rank_%04d", rank);
    p /= buf;
  }
  std::snprintf(buf, sizeof(buf), "step_%06d", nstep);
  return (p / (std::string(buf) + (stage.empty() ? "" : "." + stage))).string();
}

bool DumpReader::multi_rank(const std::string& root) { return fs::is_directory(fs::path(root) / "rank_0000"); }

DumpReader::DumpReader(const std::string& step_dir) : m_dir(step_dir) {
  std::ifstream f(fs::path(step_dir) / "index.txt");
  if (!f) throw std::runtime_error("cm1k: cannot open dump index in '" + step_dir + "'");
  std::string line;
  while (std::getline(f, line)) {
    std::istringstream is(line);
    std::string name;
    if (!(is >> name)) continue;
    if (name == "#step_time") { is >> m_nstep >> m_mtime; continue; }
    if (name == "#mass") { is >> m_mass1 >> m_mass2; continue; }
    if (name == "#decomp") { for (int v; is >> v;) m_decomp.push_back(v); continue; }
    if (name == "#time_control") { for (double v; is >> v;) m_time_control.push_back(v); continue; }
    if (name == "#after_diagnose") { m_after_diagnose = true; continue; }
    if (name[0] == '#') continue;   // other comment lines
    DumpEntry e;
    e.name = name;
    int nd = 0;
    is >> e.kind >> nd;
    e.lb.resize(nd); e.ub.resize(nd);
    for (int d = 0; d < nd; ++d) is >> e.lb[d] >> e.ub[d];
    if (!is) throw std::runtime_error("cm1k: bad dump index line: " + line);
    m_entries[name] = e;
  }
}

const DumpEntry& DumpReader::entry(const std::string& name) const {
  auto it = m_entries.find(name);
  if (it == m_entries.end()) throw std::runtime_error("cm1k: '" + name + "' not in dump " + m_dir);
  return it->second;
}

std::vector<std::string> DumpReader::names() const {
  std::vector<std::string> n;
  for (auto& [k, v] : m_entries) n.push_back(k);
  return n;
}

std::vector<double> DumpReader::read_raw(const std::string& name) const {
  const auto& e = entry(name);
  std::ifstream f(fs::path(m_dir) / (name + ".bin"), std::ios::binary);
  if (!f) throw std::runtime_error("cm1k: cannot open dump file for '" + name + "'");
  std::vector<double> buf(e.size());
  if (e.kind == 8) {
    f.read(reinterpret_cast<char*>(buf.data()), std::streamsize(buf.size() * 8));
  } else if (e.kind == 4) {
    std::vector<float> b4(e.size());
    f.read(reinterpret_cast<char*>(b4.data()), std::streamsize(b4.size() * 4));
    std::copy(b4.begin(), b4.end(), buf.begin());
  } else {
    throw std::runtime_error("cm1k: dump '" + name + "' has an unknown real kind");
  }
  if (!f) throw std::runtime_error("cm1k: short read for '" + name + "'");
  return buf;
}

template <int Rank>
FArray<Rank, HostSpace> DumpReader::read_host(const std::string& name) const {
  const auto& e = entry(name);
  if (int(e.lb.size()) != Rank)
    throw std::runtime_error("cm1k: dump '" + name + "' has rank " + std::to_string(e.lb.size()));
  std::array<int, Rank> lb, ub;
  for (int d = 0; d < Rank; ++d) { lb[d] = e.lb[d]; ub[d] = e.ub[d]; }
  FArray<Rank, HostSpace> h(name, lb, ub);
  auto raw = read_raw(name);
  std::copy(raw.begin(), raw.end(), h.data());
  return h;
}

template <int Rank>
void DumpReader::read_into(const std::string& name, const FArray<Rank>& dst) const {
  auto h = read_host<Rank>(name);
  for (int d = 0; d < Rank; ++d)
    if (h.lb(d) != dst.lb(d) || h.ub(d) != dst.ub(d))
      throw std::runtime_error("cm1k: bounds mismatch reading '" + name + "' (dim " + std::to_string(d + 1) +
                               ": dump " + std::to_string(h.lb(d)) + ":" + std::to_string(h.ub(d)) +
                               ", cm1k " + std::to_string(dst.lb(d)) + ":" + std::to_string(dst.ub(d)) + ")");
  Kokkos::deep_copy(dst.view(), h.view());
}

DumpWriter::DumpWriter(const std::string& step_dir, int nstep, double mtime) : m_dir(step_dir) {
  fs::create_directories(step_dir);
  fs::remove(fs::path(step_dir) / "index.txt");   // an older dump of this step is being replaced
  char buf[128];
  std::snprintf(buf, sizeof(buf), "#step_time %10d %24.16e\n", nstep, mtime);
  m_index = buf;
}

void DumpWriter::comment(const std::string& line) { m_index += line + "\n"; }

template <int Rank>
void DumpWriter::write(const std::string& name, const FArray<Rank>& a) {
  auto h = a.to_host();
  const auto path = fs::path(m_dir) / (name + ".bin");
  std::ofstream f(path, std::ios::binary);
  f.write(reinterpret_cast<const char*>(h.data()), std::streamsize(h.size() * sizeof(Real)));
  f.close();
  if (!f) throw std::runtime_error("cm1k: cannot write " + path.string());
  std::ostringstream line;
  line << name << " " << sizeof(Real) << " " << Rank;
  for (int d = 0; d < Rank; ++d) line << " " << a.lb(d) << " " << a.ub(d);
  comment(line.str());
}

void DumpWriter::close() {
  const auto path = fs::path(m_dir) / "index.txt";
  std::ofstream f(path);
  f << m_index;
  f.close();
  if (!f) throw std::runtime_error("cm1k: cannot write " + path.string());
}

template <int Rank>
DiffStats diff(const FArray<Rank, HostSpace>& a, const FArray<Rank, HostSpace>& ref,
               const std::array<int, Rank>& lo, const std::array<int, Rank>& hi) {
  DiffStats s;
  std::array<int, 4> l{0, 0, 0, 0}, h{0, 0, 0, 0};
  for (int d = 0; d < Rank; ++d) { l[d] = lo[d]; h[d] = hi[d]; }
  for (int n = l[3]; n <= h[3]; ++n)
  for (int k = l[2]; k <= h[2]; ++k)
  for (int j = l[1]; j <= h[1]; ++j)
  for (int i = l[0]; i <= h[0]; ++i) {
    double x, r;
    if constexpr (Rank == 1) { x = a(i); r = ref(i); }
    if constexpr (Rank == 2) { x = a(i, j); r = ref(i, j); }
    if constexpr (Rank == 3) { x = a(i, j, k); r = ref(i, j, k); }
    if constexpr (Rank == 4) { x = a(i, j, k, n); r = ref(i, j, k, n); }
    const double d = std::abs(x - r);
    s.ref_max = std::max(s.ref_max, std::abs(r));
    if (d > s.max_abs || std::isnan(d)) {
      s.max_abs = std::isnan(d) ? INFINITY : d;
      s.where = {i, j, k, n};
      s.where.resize(Rank);
    }
  }
  s.rel = s.ref_max > 0 ? s.max_abs / s.ref_max : s.max_abs;
  return s;
}

#define CM1K_INST(R)                                                                              \
  template FArray<R, HostSpace> DumpReader::read_host<R>(const std::string&) const;               \
  template void DumpReader::read_into<R>(const std::string&, const FArray<R>&) const;             \
  template void DumpWriter::write<R>(const std::string&, const FArray<R>&);                       \
  template DiffStats diff<R>(const FArray<R, HostSpace>&, const FArray<R, HostSpace>&,             \
                             const std::array<int, R>&, const std::array<int, R>&);
CM1K_INST(1)
CM1K_INST(2)
CM1K_INST(3)
CM1K_INST(4)
#undef CM1K_INST

} // namespace cm1k
