#include "cm1k_random.hpp"

#include <cmath>
#include <vector>

namespace cm1k {

namespace {
using State = std::array<std::uint64_t, 4>;
using Matrix = std::array<State, 256>;

constexpr std::uint64_t rotl(std::uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

void advance(State& s) {
  const std::uint64_t t = s[1] << 17;
  s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
  s[2] ^= t;
  s[3] = rotl(s[3], 45);
}

State image(const Matrix& m, const State& s) {
  State r{};
  for (int b = 0; b < 256; ++b)
    if ((s[b / 64] >> (b % 64)) & 1u)
      for (int w = 0; w < 4; ++w) r[w] ^= m[b][w];
  return r;
}

Matrix multiply(const Matrix& a, const Matrix& b) {   // a after b
  Matrix r;
  for (int i = 0; i < 256; ++i) r[i] = image(a, b[i]);
  return r;
}

Matrix identity() {
  Matrix m{};
  for (int b = 0; b < 256; ++b) m[b][b / 64] = std::uint64_t(1) << (b % 64);
  return m;
}

// The matrix of 2^p steps.
const Matrix& power(int p) {
  static std::vector<Matrix> table;
  if (table.empty()) {
    Matrix m = identity();
    for (auto& c : m) advance(c);
    table.push_back(m);
  }
  while (int(table.size()) <= p) { const Matrix next = multiply(table.back(), table.back()); table.push_back(next); }
  return table[p];
}
} // namespace

FortranRandom::FortranRandom(int member) {
  // init3d.F: sand(n) = nint( 2.0e9*(2.0*float(n-1)/float(k-1)-1.0) ), k = 8.
  // random_seed(put=) stores the integers in reverse order and combines them
  // with fixed keys (libgfortran, intrinsics/random.c).
  constexpr int k = 8;
  constexpr std::uint64_t key[4] = {0xbd0c5b6e50c2df49u, 0xd46061cd46e1df38u, 0xbb4f4d4ed6103544u, 0x114a583d0756ad39u};
  std::uint32_t sand[k];
  for (int n = 1; n <= k; ++n)
  {
    std::int64_t s = std::lround(2.0e9_r*(2.0_r*Real(n - 1)/Real(k - 1)-1.0_r));
    if (member != 0) s = (s+std::int64_t(member)*1009*(104729+7919*std::int64_t(n))) % 2000000000;
    sand[k - n] = std::uint32_t(std::int32_t(s));
  }
  for (int i = 0; i < 4; ++i) m_s[i] = (std::uint64_t(sand[2 * i]) | (std::uint64_t(sand[2 * i + 1]) << 32)) ^ key[i];
  if (member != 0) for (int n = 0; n < 1000; ++n) next();
  next();   // init3d.F draws one number and prints it
}

std::uint64_t FortranRandom::next_bits() {
  const std::uint64_t r = rotl(m_s[1] * 5, 7) * 9;
  advance(m_s);
  ++m_pos;
  return r;
}

Real FortranRandom::next() {
  const std::uint64_t r = next_bits();
  // the leading 24 or 53 bits, so the result is below 1
  if constexpr (sizeof(Real) == 4) return Real(std::uint32_t(r >> 32) & 0xffffff00u) * Real(0x1p-32);
  else return Real(r & ~std::uint64_t(0x7ff)) * Real(0x1p-64);
}

FortranRandom::Jump::Jump(std::uint64_t n) : m_n(n), m_col(identity()) {
  for (int p = 0; n; ++p, n >>= 1)
    if (n & 1u) m_col = multiply(power(p), m_col);
}

void FortranRandom::skip(const Jump& j) {
  m_s = image(j.m_col, m_s);
  m_pos += j.m_n;
}

} // namespace cm1k
