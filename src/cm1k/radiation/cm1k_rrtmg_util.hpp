#ifndef CM1K_RRTMG_UTIL_HPP
#define CM1K_RRTMG_UTIL_HPP

// Building blocks of the RRTMG port (radiation/):
//
//  * FA<N>/IA<N>: a table in device memory with Fortran bounds. The ported code
//    indexes the k-distributions as the Fortran does, absa(ind0, ig).
//  * CArr<T, N> and ColumnPool: work arrays of a block of columns, a(c, lay) or
//    a(c, lay, ig), with the column c fastest (neighbouring threads of a GPU
//    read neighbouring words). They live in one allocation.
//  * HView/HArr/fset/TabBinder: host arrays and the table layout used to build
//    the tables.

#include "share/cm1k_comm.hpp"
#include "share/cm1k_types.hpp"

#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <string>
#include <type_traits>
#include <vector>

namespace cm1k::rrtmg {

template <typename T, int N>
struct FAcc {
  T* p = nullptr;
  int lb[N] = {};
  int st[N] = {};
  KOKKOS_FORCEINLINE_FUNCTION T& operator()(int i) const requires(N == 1) { return p[(i - lb[0]) * st[0]]; }
  KOKKOS_FORCEINLINE_FUNCTION T& operator()(int i, int j) const requires(N == 2) {
    return p[(i - lb[0]) * st[0] + (j - lb[1]) * st[1]];
  }
  KOKKOS_FORCEINLINE_FUNCTION T& operator()(int i, int j, int k) const requires(N == 3) {
    return p[(i - lb[0]) * st[0] + (j - lb[1]) * st[1] + (k - lb[2]) * st[2]];
  }
  KOKKOS_FORCEINLINE_FUNCTION T& operator()(int i, int j, int k, int l) const requires(N == 4) {
    return p[(i - lb[0]) * st[0] + (j - lb[1]) * st[1] + (k - lb[2]) * st[2] + (l - lb[3]) * st[3]];
  }
};
template <int N> using FA = FAcc<Real, N>;
template <int N> using IA = FAcc<int, N>;

// Points a at element offset `off` of a pool, with the given bounds.
template <typename T, int N>
void bind_at(FAcc<T, N>& a, T* base, long off, const int (&lb)[N], const int (&ub)[N]) {
  a.p = base + off;
  int s = 1;
  for (int d = 0; d < N; ++d) {
    a.lb[d] = lb[d];
    a.st[d] = s;
    s *= ub[d] - lb[d] + 1;
  }
}
template <int N>
long count_of(const int (&lb)[N], const int (&ub)[N]) {
  long s = 1;
  for (int d = 0; d < N; ++d) s *= ub[d] - lb[d] + 1;
  return s;
}

// N = 0: one value per column, a(c); N = 1: a(c, i); N = 2: a(c, i, j).
template <typename T, int N>
struct CArr {
  T* p = nullptr;     // where a(0, 0, 0) is or would be
  int nc = 0, n0 = 0;
  KOKKOS_FORCEINLINE_FUNCTION T& operator()(int c) const requires(N == 0) { return p[c]; }
  KOKKOS_FORCEINLINE_FUNCTION T& operator()(int c, int i) const requires(N == 1) { return p[c + nc*i]; }
  KOKKOS_FORCEINLINE_FUNCTION T& operator()(int c, int i, int j) const requires(N == 2) { return p[c + nc*(i + n0*j)]; }
};
using C0 = CArr<Real, 0>;
using C1 = CArr<Real, 1>;
using C2 = CArr<Real, 2>;
using CI0 = CArr<int, 0>;
using CI1 = CArr<int, 1>;

// Lays CArr's out one after another. With base = nullptr it only counts bytes.
class ColumnPool {
public:
  ColumnPool(int nc, char* base) : m_nc(nc), m_base(base) {}
  template <typename T> void add(CArr<T, 0>& a) { a.p = take<T>(1); a.nc = m_nc; }
  template <typename T> void add(CArr<T, 1>& a, int lb, int ub) {
    a.p = shift(take<T>(ub - lb + 1), -long(lb)); a.nc = m_nc;
  }
  template <typename T> void add(CArr<T, 2>& a, int lb0, int ub0, int lb1, int ub1) {
    const long n0 = ub0 - lb0 + 1;
    a.p = shift(take<T>(n0*(ub1 - lb1 + 1)), -(lb0 + n0*lb1)); a.nc = m_nc; a.n0 = int(n0);
  }
  size_t bytes() const { return m_bytes; }

private:
  template <typename T> T* take(long n) {
    T* p = m_base ? reinterpret_cast<T*>(m_base + m_bytes) : nullptr;
    m_bytes += (size_t(n)*size_t(m_nc)*sizeof(T) + 63)/64*64;
    return p;
  }
  template <typename T> T* shift(T* p, long n) const { return p ? p + n*m_nc : nullptr; }
  int m_nc;
  char* m_base;
  size_t m_bytes = 0;
};

// Fractional part of x >= 0 (the Fortran's mod(x, 1.)), exact
KOKKOS_INLINE_FUNCTION Real frac(Real x) { return x - Real(int(x)); }

// Fortran NINT (round half away from zero) and integer powers as gfortran
// expands them at -O2 (x**3 = x*x*x, x**4 = (x*x)*(x*x)).
KOKKOS_INLINE_FUNCTION int NINT(Real x) { return int(Kokkos::round(x)); }
template <int n>
KOKKOS_INLINE_FUNCTION Real POWI(Real x) {
  static_assert(n >= 2 && n <= 4, "POWI: add the gfortran expansion for this power");
  if constexpr (n == 2) return x * x;
  else if constexpr (n == 3) return x * x * x;
  else { const Real x2 = x * x; return x2 * x2; }
}

// Host view of an array with Fortran bounds and order (table setup).
template <typename T = Real>
struct HView {
  T* p = nullptr;
  std::vector<int> lb, ub;
  HView() = default;
  HView(T* p_, std::vector<int> lb_, std::vector<int> ub_) : p(p_), lb(std::move(lb_)), ub(std::move(ub_)) {}
  template <typename... I>
  T& operator()(I... idx) const {
    const int ix[] = {int(idx)...};
    size_t off = 0, s = 1;
    for (size_t d = 0; d < sizeof...(I); ++d) {
      off += size_t(ix[d] - lb[d]) * s;
      s *= size_t(ub[d] - lb[d] + 1);
    }
    return p[off];
  }
  size_t size() const {
    size_t n = 1;
    for (size_t d = 0; d < lb.size(); ++d) n *= size_t(ub[d] - lb[d] + 1);
    return n;
  }
  int extent(int d) const { return ub[d] - lb[d] + 1; }
};
// Owning host array with Fortran bounds (not copyable: the view points into it).
template <typename T = Real>
struct HArr : HView<T> {
  std::vector<T> v;
  HArr() = default;
  HArr(std::vector<int> lb_, std::vector<int> ub_) : HView<T>(nullptr, std::move(lb_), std::move(ub_)) {
    v.assign(this->size(), T(0));
    this->p = v.data();
  }
  HArr(const HArr&) = delete;
  HArr& operator=(const HArr&) = delete;
  HArr(HArr&& o) noexcept : HView<T>(o), v(std::move(o.v)) { this->p = v.data(); }
  HArr& operator=(HArr&& o) noexcept {
    HView<T>::operator=(o); v = std::move(o.v); this->p = v.data(); return *this;
  }
};

// A Fortran array section subscript: S() = ':', S(a, b) = 'a:b', S(i) = 'i'.
struct S {
  int a = 0, b = 0;
  int kind = 0; // 0 full, 1 range, 2 index
  S() = default;
  S(int a_, int b_) : a(a_), b(b_), kind(1) {}
  explicit S(int i) : a(i), b(i), kind(2) {}
};
// Fortran `h(sections) = (/ vals /)`: the values fill the section in array
// element order. Throws if the counts differ.
void fset_impl(void* p, bool is_int, const std::vector<int>& lb, const std::vector<int>& ub,
               std::initializer_list<S> sec, std::initializer_list<double> vals);
template <typename T>
void fset(const HView<T>& h, std::initializer_list<S> sec, std::initializer_list<double> vals) {
  static_assert(std::is_same_v<T, Real> || std::is_same_v<T, int>);
  fset_impl(h.p, std::is_same_v<T, int>, h.lb, h.ub, sec, vals);
}

// Lays out the tables (trivially copyable structs of FA/IA members) in a
// Real and an int pool and records every array by name. Pass 1 (null
// bases) counts; pass 2 binds to host storage; pass 3 binds the device copy.
struct TabBinder {
  struct Reg {
    std::string name;
    bool is_int;
    std::vector<int> lb, ub;
    long off, n;
  };
  Real* rbase = nullptr;
  int* ibase = nullptr;
  long nr = 0, ni = 0;
  std::vector<Reg> regs;
  template <int N>
  void arr(const std::string& name, FA<N>& a, const int (&lb)[N], const int (&ub)[N]) {
    if (rbase) bind_at(a, rbase, nr, lb, ub);
    const long n = count_of(lb, ub);
    regs.push_back({name, false, std::vector<int>(lb, lb + N), std::vector<int>(ub, ub + N), nr, n});
    nr += n;
  }
  template <int N>
  void arr(const std::string& name, IA<N>& a, const int (&lb)[N], const int (&ub)[N]) {
    if (ibase) bind_at(a, ibase, ni, lb, ub);
    const long n = count_of(lb, ub);
    regs.push_back({name, true, std::vector<int>(lb, lb + N), std::vector<int>(ub, ub + N), ni, n});
    ni += n;
  }
  const Reg& find(const std::string& name) const;
  HView<Real> rview(const std::string& name) const;
  HView<int> iview(const std::string& name) const;
};

// Reads a Fortran unformatted sequential big-endian file (gfortran record
// markers: 4-byte length before and after each record).
class FortranRecordReader {
public:
  // `name` is for messages
  FortranRecordReader(std::vector<unsigned char> bytes, const std::string& name) : m_path(name), m_data(std::move(bytes)) {}
  // Next record; throws if the file is exhausted.
  void next();
  size_t record_bytes() const { return m_rec.size(); }
  // Read consecutive 4-byte big-endian reals (widened to Real) / ints.
  void reals(Real* dst, size_t n);
  void ints(int* dst, size_t n);
  int int1() { int v; ints(&v, 1); return v; }
  Real real1() { Real v; reals(&v, 1); return v; }
  template <typename T> void into(const HView<T>& a) {
    if constexpr (std::is_same_v<T, int>) ints(a.p, a.size());
    else reals(a.p, a.size());
  }
  // Checks the whole record was consumed.
  void end_record();

private:
  std::string m_path;
  std::vector<unsigned char> m_data;
  size_t m_pos = 0;
  std::vector<unsigned char> m_rec;
  size_t m_rpos = 0;
};

// The bytes of an RRTMG data file (RRTMG_LW_DATA, RRTMG_SW_DATA). One rank
// reads it and broadcasts, so start-up does not open the file from every rank.
// Looks in `dir` if not empty, else in $CM1K_RRTMG_DATA_DIR, else in the
// working directory, as CM1 does. Every rank throws if it cannot be read.
std::vector<unsigned char> read_data_file(const std::string& name, const std::string& dir, const Decomp& d);

} // namespace cm1k::rrtmg

#endif
