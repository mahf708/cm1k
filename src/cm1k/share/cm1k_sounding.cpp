#include "cm1k_sounding.hpp"

#include "cm1k_constants.hpp"
#include "cm1k_input_file.hpp"
#include "cm1k_saturation.hpp"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <type_traits>

namespace cm1k {

namespace {
// straight to working precision, as Fortran's read: no double rounding
Real to_real(const std::string& s, const std::string& where) {
  char* end = nullptr;
  Real x;
  if constexpr (sizeof(Real) == 4) x = Real(std::strtof(s.c_str(), &end));
  else x = Real(std::strtod(s.c_str(), &end));
  if (end == s.c_str() || *end != 0 || !std::isfinite(x)) throw std::runtime_error("cm1k: " + where + ": something is not a number");
  return x;
}
} // namespace

InputSounding InputSounding::read(const std::string& path, bool thetal_qt) {
  std::ifstream f = open_input_file(path);
  InputSounding s;
  s.thetal_qt = thetal_qt;
  long number = 0;                      // of the line: messages do not repeat what it holds, which may be unpublished
  bool surface = true;
  for (std::string line; std::getline(f, line);) {
    const std::string where = path + ", line " + std::to_string(++number);
    std::istringstream words(line);
    std::vector<Real> x;
    const std::size_t need = surface ? 3 : 5;
    for (std::string w; x.size() < need && words >> w;) x.push_back(to_real(w, where));
    if (x.empty()) continue;
    if (x.size() < need) throw std::runtime_error("cm1k: " + where + ": fewer than " + std::to_string(need) + " numbers");
    if (surface) {
      s.p_sfc = x[0]*100.0_r;
      s.z = {0.0_r}; s.thl = {x[1]}; s.qt = {x[2]/1000.0_r}; s.u = {0.0_r}; s.v = {0.0_r};
      surface = false;
    } else {
      if (!(x[0] > s.z.back()) && !(!thetal_qt && s.levels() == 1 && x[0] == 0.0_r)) throw std::runtime_error("cm1k: " + where + ": the heights do not increase");
      s.z.push_back(x[0]); s.thl.push_back(x[1]); s.qt.push_back(x[2]/1000.0_r); s.u.push_back(x[3]); s.v.push_back(x[4]);
    }
  }
  if (s.levels() < 3) throw std::runtime_error("cm1k: " + path + " needs at least two levels above the surface");
  for (auto* w : {&s.u, &s.v}) {
    auto& a = *w;
    a[0] = a[1]-(s.z[1]-s.z[0])*(a[2]-a[1])/(s.z[2]-s.z[1]);
  }
  return s;
}

double InputSounding::checksum() const {
  if (empty()) return 0.0;
  std::uint64_t h = 1469598103934665603ull;       // FNV-1a over the numbers
  auto mix = [&](Real x) {
    const auto bits = Kokkos::bit_cast<std::conditional_t<sizeof(Real) == 4, std::uint32_t, std::uint64_t>>(x);
    for (unsigned n = 0; n < 8*sizeof bits; n += 8) h = (h^((bits >> n) & 255u))*1099511628211ull;
  };
  mix(p_sfc);
  for (const auto* a : {&z, &thl, &qt, &u, &v}) for (Real x : *a) mix(x);
  if (!thetal_qt) mix(7.0_r);
  return double(h >> 12);
}

SoundingLevels SoundingLevels::of(const InputSounding& s, const Constants& c) {
  const std::size_t n = s.z.size();
  SoundingLevels l;
  l.qv = s.qt;
  std::vector<Real> thv, pi{std::pow(s.p_sfc/phys::p00, c.rovcp)};
  for (std::size_t k = 0; k < n; ++k) thv.push_back(s.thl[k]*(1.0_r+c.reps*s.qt[k])/(1.0_r+s.qt[k]));
  for (std::size_t k = 1; k < n; ++k) pi.push_back(pi[k - 1]-c.g*(s.z[k]-s.z[k - 1])/(c.cp*0.5_r*(thv[k]+thv[k - 1])));
  for (std::size_t k = 0; k < n; ++k) {
    l.p.push_back(phys::p00*std::pow(pi[k], c.cpdrd));
    l.t.push_back(s.thl[k]*pi[k]);
    const Real qvs = rslf(l.p[k], l.t[k], c.eps);
    if (l.qv[k] < 1.0e-12_r) l.qv[k] = 0.001_r*qvs;
    l.rh.push_back(l.qv[k]/qvs);
  }
  l.pi_sfc = pi[0];
  l.thv_sfc = thv[0];
  return l;
}

} // namespace cm1k
