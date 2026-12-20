#ifndef CM1K_ROUTINE_DUMP_HPP
#define CM1K_ROUTINE_DUMP_HPP

// Reads one per-routine dump of the Fortran (see oracle/): <dir>/index.txt
// (name kind ndims lb ub ...), <name>.bin (raw, i fastest) and scalars.txt
// (name type value bits). In a packed dump (tools/pack_routine_dump.py) the
// arrays follow one another in data.bin, in the order of the index.
#include "share/cm1k_farray.hpp"

#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace cm1k::testing {

class RoutineDump {
public:
  explicit RoutineDump(const std::string& dir) : m_dir(dir) {
    std::ifstream ix(dir + "/index.txt"), sc(dir + "/scalars.txt");
    if (!ix || !sc) throw std::runtime_error("no routine dump in " + dir);
    m_packed = bool(std::ifstream(dir + "/data.bin"));
    std::streamoff offset = 0;
    std::string line;
    while (std::getline(ix, line)) {
      std::istringstream s(line);
      std::string n;
      int nd = 0;
      if (!(s >> n) || n[0] == '#') continue;
      Array a;
      s >> a.kind >> nd;
      a.lb.resize(nd); a.ub.resize(nd);
      a.offset = m_packed ? offset : 0;
      std::streamoff bytes = a.kind;
      for (int d = 0; d < nd; ++d) { s >> a.lb[d] >> a.ub[d]; bytes *= a.ub[d] - a.lb[d] + 1; }
      offset += bytes;
      m_arrays[n] = a;
    }
    while (std::getline(sc, line)) {
      std::istringstream s(line);
      std::string n, t, v, bits;
      if (s >> n >> t >> v >> bits) m_scalars[n] = {t, std::stoull(bits, nullptr, 16)};
    }
  }
  bool has(const std::string& n) const { return m_arrays.count(n) > 0; }
  int geti(const std::string& n) const { return int(std::uint32_t(scalar(n).second)); }
  Real getr(const std::string& n) const {
    const auto& s = scalar(n);
    if (s.first != (sizeof(Real) == 4 ? "r4" : "r8")) throw std::runtime_error(n + ": precision of the dump and the build differ");
    Real v;
    std::memcpy(&v, &s.second, sizeof v);      // low bytes, little endian
    return v;
  }
  // first_layer: accept more than one layer beyond dimension R and read the first (rain(:,:,1:2) with imove = 1)
  template <int R> FArray<R, HostSpace> read(const std::string& n, bool first_layer = false) const {
    const auto it = m_arrays.find(n);
    if (it == m_arrays.end()) throw std::runtime_error(m_dir + ": no array " + n);
    const Array& a = it->second;
    if (a.kind != int(sizeof(Real)) || (a.lb.size() != 3 && int(a.lb.size()) != R)) throw std::runtime_error(n + ": unexpected kind or rank");
    std::array<int, R> lb, ub;
    for (int d = 0; d < R; ++d) { lb[d] = a.lb[d]; ub[d] = a.ub[d]; }
    for (int d = R; d < int(a.lb.size()); ++d)
      if (a.lb[d] != a.ub[d] && !first_layer) throw std::runtime_error(n + ": has more dimensions than expected");
    FArray<R, HostSpace> h(n, lb, ub);
    const std::string file = m_dir + "/" + (m_packed ? "data" : n) + ".bin";
    std::ifstream f(file, std::ios::binary);
    f.seekg(a.offset);
    f.read(reinterpret_cast<char*>(h.data()), std::streamsize(h.size() * sizeof(Real)));
    if (size_t(f.gcount()) != h.size() * sizeof(Real)) throw std::runtime_error(file + ": too short");
    return h;
  }

private:
  struct Array { int kind = 0; std::streamoff offset = 0; std::vector<int> lb, ub; };
  const std::pair<std::string, std::uint64_t>& scalar(const std::string& n) const {
    const auto it = m_scalars.find(n);
    if (it == m_scalars.end()) throw std::runtime_error(m_dir + ": no scalar " + n);
    return it->second;
  }
  std::string m_dir;
  bool m_packed = false;
  std::map<std::string, Array> m_arrays;
  std::map<std::string, std::pair<std::string, std::uint64_t>> m_scalars;
};

} // namespace cm1k::testing

#endif
