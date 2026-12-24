#include "cm1k_profile_file.hpp"

#include "cm1k_input_file.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>

namespace cm1k {

namespace {

// Lines of a file, split into items by blanks, tabs and commas (an empty item between two commas counts)
class Reader {
public:
  explicit Reader(const std::string& path) : m_path(path), m_file(open_input_file(path)) {}
  [[noreturn]] void fail(const std::string& what) const { throw std::runtime_error("cm1k: " + m_path + ", line " + std::to_string(m_line) + ": " + what); }

  std::string text(const std::string& what) {
    std::string s;
    if (!std::getline(m_file, s)) throw std::runtime_error("cm1k: " + m_path + ": the file ends (after line " + std::to_string(m_line) + ") before " + what);
    ++m_line;
    return s;
  }
  std::vector<std::string> items(const std::string& what) { return split(text(what)); }
  std::vector<double> numbers(const std::string& what, std::size_t count) {
    const auto w = items(what);
    if (w.size() != count) fail(what + " needs " + std::to_string(count) + " numbers on its line, found " + std::to_string(w.size()) + " items");
    std::vector<double> v;
    for (std::size_t n = 0; n < count; ++n) v.push_back(number(w[n], n + 1));
    return v;
  }
  std::vector<int> counts(const std::string& what, std::size_t count) {
    std::vector<int> v;
    for (double x : numbers(what, count)) {
      if (x != std::trunc(x) || std::fabs(x) > double(std::numeric_limits<int>::max())) fail(what + ": not a whole number");
      v.push_back(int(x));
    }
    return v;
  }
  void names(const std::vector<std::string>& want) {
    if (items("the column names") == want) return;
    std::string s;
    for (const auto& w : want) s += " " + w;
    fail("the columns must be named, in this order:" + s);
  }
  void end(const std::string& what) {
    for (std::string s; std::getline(m_file, s);) { ++m_line; if (!split(s).empty()) fail("data after the last " + what); }
  }

private:
  static std::vector<std::string> split(const std::string& s) {
    std::vector<std::string> w;
    std::string cur;
    bool comma = true;                             // as if one started the line
    auto close = [&] { if (!cur.empty()) w.push_back(cur); cur.clear(); };
    for (char c : s) {
      if (c == ',') { close(); if (comma) w.push_back(","); comma = true; }
      else if (c == ' ' || c == '\t' || c == '\r') close();
      else { cur += c; comma = false; }
    }
    close();
    return w;
  }
  double number(std::string s, std::size_t item) const {
    // plain decimal numbers only. A sign inside a number without an exponent letter (1.0-5) is a typo more often than a number
    bool ok = s.find_first_not_of("0123456789+-.eEdD") == std::string::npos;
    for (std::size_t n = 1; n < s.size(); ++n) ok = ok && !((s[n] == '+' || s[n] == '-') && std::strchr("0123456789.", s[n - 1]));
    std::replace(s.begin(), s.end(), 'd', 'e');
    std::replace(s.begin(), s.end(), 'D', 'e');
    char* last = nullptr;
    const double x = std::strtod(s.c_str(), &last);
    if (!ok || last == s.c_str() || *last != 0 || !(std::fabs(x) <= double(std::numeric_limits<float>::max())))
      fail("item " + std::to_string(item) + " is not a number that is finite in single precision");
    return x;
  }
  std::string m_path;
  std::ifstream m_file;
  long m_line = 0;
};

template <typename T> double hash(std::initializer_list<const std::vector<T>*> all) {
  std::uint64_t h = 1469598103934665603ull;       // FNV-1a over the numbers
  for (const auto* a : all)
    for (double x : *a) {
      std::uint64_t bits;
      std::memcpy(&bits, &x, sizeof bits);
      for (int n = 0; n < 64; n += 8) h = (h^((bits >> n) & 255u))*1099511628211ull;
    }
  return double(h >> 12);
}

} // namespace

ProfileFile ProfileFile::read(const std::string& path, const std::vector<std::string>& names, int min_times) {
  Reader r(path);
  ProfileFile p;
  r.text("the title");
  const auto n = r.counts("nz nt", 2);
  if (n[0] < 2 || n[1] < min_times) r.fail("nz must be at least 2 and nt at least " + std::to_string(min_times));
  const std::size_t nz = std::size_t(n[0]), nt = std::size_t(n[1]), nc = names.size();
  std::vector<std::string> all{"z"};
  all.insert(all.end(), names.begin(), names.end());
  r.names(all);
  p.columns = int(nc);
  for (std::size_t it = 0; it < nt; ++it) {
    const std::string block = " of block " + std::to_string(it + 1);
    p.t.push_back(r.numbers("the time" + block, 1)[0]);
    if (it > 0 && !(p.t[it] > p.t[it - 1])) r.fail("the times must increase");
    const std::size_t base = p.x.size();
    p.x.resize(base + nz*nc);
    for (std::size_t k = 0; k < nz; ++k) {
      const auto v = r.numbers("row " + std::to_string(k + 1) + block, nc + 1);
      if (it == 0) {
        p.z.push_back(v[0]);
        if (k > 0 && !(p.z[k] > p.z[k - 1])) r.fail("the heights must increase");
      } else if (v[0] != p.z[k]) r.fail("every block must have the heights of the first");
      for (std::size_t m = 0; m < nc; ++m) p.x[base + k + nz*m] = v[m + 1];
    }
  }
  r.end("block (nt = " + std::to_string(nt) + ", nz = " + std::to_string(nz) + ")");
  return p;
}

std::vector<SeriesFile> SeriesFile::read_columns(const std::string& path, const std::vector<std::string>& names) {
  Reader r(path);
  std::vector<SeriesFile> s(names.size());
  r.text("the title");
  const int nt = r.counts("nt", 1)[0];
  if (nt < 2) r.fail("nt must be at least 2");
  std::vector<std::string> header{"t"};
  header.insert(header.end(), names.begin(), names.end());
  r.names(header);
  for (int n = 0; n < nt; ++n) {
    const auto v = r.numbers("row " + std::to_string(n + 1), 1 + names.size());
    if (n > 0 && !(v[0] > s[0].t.back())) r.fail("the times must increase");
    for (std::size_t c = 0; c < s.size(); ++c) { s[c].t.push_back(v[0]); s[c].x.push_back(v[c + 1]); }
  }
  r.end("row (nt = " + std::to_string(nt) + ")");
  return s;
}

double ProfileFile::checksum() const { return hash<double>({&z, &t, &x}); }
double checksum(std::initializer_list<const std::vector<Real>*> columns) { return hash<Real>(columns); }
double SeriesFile::checksum() const { return hash<double>({&t, &x}); }
double SeriesFile::at(double time, const std::string& what) const {
  const auto [n, a] = time_interval(t, time, what);
  return x[std::size_t(n)] + a*(x[std::size_t(n) + 1]-x[std::size_t(n)]);
}

double interpolate_height(const std::vector<double>& z, const double* p, double zt) {
  std::size_t j = 0;
  while (j + 2 < z.size() && z[j + 1] < zt) ++j;
  const double w = (zt-z[j])/(z[j + 1]-z[j]);
  return (1.0-w)*p[j] + w*p[j + 1];
}

TimeInterval time_interval(const std::vector<double>& times, double time, const std::string& what) {
  std::size_t n = 0;
  while (n + 2 < times.size() && times[n + 1] <= time) ++n;
  const double a = (time-times[n])/(times[n + 1]-times[n]);
  if (!(a >= 0.0 && a <= 1.0)) throw std::runtime_error("cm1k: the model time " + std::to_string(time) + " s is outside the times of " + what);
  return {int(n), a};
}

void require_times(const std::vector<double>& times, double start, double end, const std::string& what) {
  if (times.front() > start || times.back() < end)
    throw std::runtime_error("cm1k: the times of " + what + " do not cover this run, from " + std::to_string(start) + " s to timax = " + std::to_string(end) +
                             " s (seconds since the start of the run)");
}

} // namespace cm1k
