#ifndef CM1K_FARRAY_HPP
#define CM1K_FARRAY_HPP

#include "cm1k_types.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace cm1k {

namespace impl {
template <typename T, int N> struct AddPtr { using type = typename AddPtr<T, N - 1>::type*; };
template <typename T> struct AddPtr<T, 0> { using type = T; };
} // namespace impl

// A device array with Fortran index bounds, e.g. ua(ib:ie+1, jb:je, kb:ke).
//
//   FArray<3> ua("ua", {ib, jb, kb}, {ie + 1, je, ke});
//   Kokkos::parallel_for(box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
//     ua(i, j, k) = ...;   // same indices as the Fortran
//   });
//
// FArray is a lightweight handle (copies share data, like Kokkos::View), so
// capture it by value in lambdas.
//
// Kokkos indexes device Views with 32 bits, and one of more than 2^31 elements
// fails on a GPU with an illegal memory access. A rank-4 array (species) can be
// that large, so its offset is computed here: 32 bits within a species, 64 bits
// between species. Do not index view() of a rank-4 array or take a subview of
// it; use operator() and slice(). Larger arrays of lower rank throw.
template <int Rank, typename Space = Device>
class FArray {
public:
  static_assert(Rank >= 1 && Rank <= 4, "FArray supports rank 1..4");
  using data_type = typename impl::AddPtr<Real, Rank>::type;
  using view_type = Kokkos::View<data_type, Kokkos::LayoutLeft, Space>;

  FArray() = default;

  FArray(const std::string& name, const std::array<int, Rank>& lb, const std::array<int, Rank>& ub)
  {
    for (int d = 0; d < Rank; ++d) { m_lb[d] = lb[d]; m_ub[d] = ub[d]; }
    alloc(name);
  }

  // Wrap an existing view (e.g. a host mirror) with the given lower bounds.
  FArray(const view_type& v, const std::array<int, Rank>& lb) : m_view(v)
  {
    for (int d = 0; d < Rank; ++d) { m_lb[d] = lb[d]; m_ub[d] = lb[d] + int(v.extent(d)) - 1; }
  }

  KOKKOS_FORCEINLINE_FUNCTION Real& operator()(int i) const
    requires(Rank == 1) { return m_view(i - m_lb[0]); }
  KOKKOS_FORCEINLINE_FUNCTION Real& operator()(int i, int j) const
    requires(Rank == 2) { return m_view(i - m_lb[0], j - m_lb[1]); }
  KOKKOS_FORCEINLINE_FUNCTION Real& operator()(int i, int j, int k) const
    requires(Rank == 3) { return m_view(i - m_lb[0], j - m_lb[1], k - m_lb[2]); }
  KOKKOS_FORCEINLINE_FUNCTION Real& operator()(int i, int j, int k, int n) const
    requires(Rank == 4) {
      return m_view.data()[(i - m_lb[0]) + extent(0)*((j - m_lb[1]) + extent(1)*(k - m_lb[2]))
                           + stride3()*(n - m_lb[3])]; }

  // Address of a point and the distance of its neighbours in j and k: for a
  // kernel that reads many points around one, cheaper than one index
  // computation each.
  KOKKOS_FORCEINLINE_FUNCTION Real* at(int i, int j, int k) const requires(Rank == 3) { return &(*this)(i, j, k); }
  KOKKOS_FORCEINLINE_FUNCTION Real* at(int i, int j, int k, int n) const requires(Rank == 4) { return &(*this)(i, j, k, n); }
  KOKKOS_FORCEINLINE_FUNCTION int stride_j() const requires(Rank >= 3) { return extent(0); }
  KOKKOS_FORCEINLINE_FUNCTION int stride_k() const requires(Rank >= 3) { return extent(0)*extent(1); }

  KOKKOS_FORCEINLINE_FUNCTION int lb(int d) const { return m_lb[d]; }
  KOKKOS_FORCEINLINE_FUNCTION int ub(int d) const { return m_ub[d]; }
  KOKKOS_FORCEINLINE_FUNCTION int extent(int d) const { return m_ub[d] - m_lb[d] + 1; }
  // elements per species of a rank-4 array
  KOKKOS_FORCEINLINE_FUNCTION std::int64_t stride3() const
    requires(Rank == 4) { return std::int64_t(extent(0)) * extent(1) * extent(2); }
  // All of a(:,:,:,n), sharing the data but not the ownership: the rank-4 array
  // must outlive it.
  FArray<3, Space> slice(int n) const requires(Rank == 4) {
    using V = typename FArray<3, Space>::view_type;
    return FArray<3, Space>(V(m_view.data() + stride3()*(n - m_lb[3]), extent(0), extent(1), extent(2)),
                            {m_lb[0], m_lb[1], m_lb[2]});
  }
  size_t size() const {
    size_t n = 1;
    for (int d = 0; d < Rank; ++d) n *= size_t(std::max(extent(d), 0));
    return is_allocated() ? n : 0;
  }
  KOKKOS_FUNCTION bool is_allocated() const { return m_view.is_allocated(); }
  std::string label() const { return m_view.label(); }
  Real* data() const { return m_view.data(); }

  const view_type& view() const { return m_view; }

  // Host copy with the same bounds (allocates; use for I/O and tests).
  FArray<Rank, HostSpace> to_host() const {
    auto h = Kokkos::create_mirror_view_and_copy(HostSpace(), m_view);
    std::array<int, Rank> lb;
    for (int d = 0; d < Rank; ++d) lb[d] = m_lb[d];
    return FArray<Rank, HostSpace>(h, lb);
  }

  template <typename OtherSpace>
  void deep_copy_from(const FArray<Rank, OtherSpace>& src) const { Kokkos::deep_copy(m_view, src.view()); }

  void fill(Real v) const { Kokkos::deep_copy(m_view, v); }

private:
  void alloc(const std::string& name) {
    size_t n = 1;   // a(:,:,:,n) of a rank-4 array
    for (int d = 0; d < (Rank < 3 ? Rank : 3); ++d) n *= size_t(std::max(extent(d), 0));
    if (n > 2147483647u) throw std::runtime_error("cm1k: array '" + name + "' has more than 2^31 - 1 points; use more ranks");
    if constexpr (Rank == 1) m_view = view_type(name, extent(0));
    if constexpr (Rank == 2) m_view = view_type(name, extent(0), extent(1));
    if constexpr (Rank == 3) m_view = view_type(name, extent(0), extent(1), extent(2));
    if constexpr (Rank == 4) m_view = view_type(name, extent(0), extent(1), extent(2), extent(3));
  }

  view_type m_view;
  Kokkos::Array<int, Rank> m_lb{}, m_ub{};
};

// The values of a 3-d array above one point (i, j), as a function of k.
struct ColumnOf {
  Real* p;        // at k = 0, which may lie outside the array
  int stride;
  KOKKOS_FORCEINLINE_FUNCTION ColumnOf(const FArray<3>& a, int i, int j)
    : p(a.at(i, j, a.lb(2)) - std::ptrdiff_t(a.lb(2))*a.stride_k()), stride(a.stride_k()) {}
  KOKKOS_FORCEINLINE_FUNCTION Real& operator()(int k) const { return p[k*stride]; }
};

using FArray1 = FArray<1>;
using FArray2 = FArray<2>;
using FArray3 = FArray<3>;
using FArray4 = FArray<4>;

// A 2-d (surface) array as a 3-d array with the single level k = 1, sharing
// its data: what HaloExchange and the dump reader take. `a` must outlive it.
inline FArray3 as_level(const FArray2& a) {
  return FArray3(FArray3::view_type(a.data(), a.extent(0), a.extent(1), 1), {a.lb(0), a.lb(1), 1});
}

} // namespace cm1k

#endif
