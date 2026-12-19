// Species arrays of more than 2^31 and 2^32 elements. Needs up to 36 GB of device
// memory, so it is hidden: run it with  big_array_tests "[big]"
#include <catch2/catch.hpp>

#include "share/cm1k_state.hpp"

#include <cstdio>

using namespace cm1k;

namespace {
constexpr int N1 = 806, N2 = 806, N3 = 152;

Real value(int i, int j, int k, int n) { return Real((i + 7*j + 31*k + 1009*n) % 100003); }

// points of species n that do not hold value(i, j, k, n)
template <typename A> long count_bad(const A& a, int n) {
  long bad = 0;
  Kokkos::parallel_reduce("check", box3(0, N1 - 1, 0, N2 - 1, 0, N3 - 1), KOKKOS_LAMBDA(int i, int j, int k, long& b) {
    if (a(i, j, k) != Real((i + 7*j + 31*k + 1009*n) % 100003)) ++b;
  }, bad);
  return bad;
}

void check(int ns) {
  const FArray4 q("q", {0, 0, 0, 1}, {N1 - 1, N2 - 1, N3 - 1, ns});
  REQUIRE(q.size() == size_t(N1) * N2 * N3 * ns);
  for (int n = 1; n <= ns; ++n)
    Kokkos::parallel_for("set", box3(0, N1 - 1, 0, N2 - 1, 0, N3 - 1), KOKKOS_LAMBDA(int i, int j, int k) {
      q(i, j, k, n) = Real((i + 7*j + 31*k + 1009*n) % 100003);
    });
  for (int n = 1; n <= ns; ++n) REQUIRE(count_bad(species(q, n), n) == 0);
  // the last element, through the pointer
  Real last = 0;
  Kokkos::deep_copy(last, Kokkos::View<Real, Device, Kokkos::MemoryUnmanaged>(q.data() + q.size() - 1));
  REQUIRE(last == value(N1 - 1, N2 - 1, N3 - 1, ns));
  {
    const FArray4 c("c", {0, 0, 0, 1}, {N1 - 1, N2 - 1, N3 - 1, ns});   // all at once, as solve3 copies species
    c.deep_copy_from(q);
    for (int n = 1; n <= ns; ++n) REQUIRE(count_bad(c.slice(n), n) == 0);
  }
  q.fill(3.0_r);
  for (int n = 1; n <= ns; ++n) {
    double sum = 0;
    const auto s = species(q, n);
    Kokkos::parallel_reduce("sum", box3(0, N1 - 1, 0, N2 - 1, 0, N3 - 1), KOKKOS_LAMBDA(int i, int j, int k, double& t) { t += s(i, j, k); }, sum);
    REQUIRE(sum == 3.0 * N1 * N2 * N3);
  }
  Kokkos::deep_copy(last, Kokkos::View<Real, Device, Kokkos::MemoryUnmanaged>(q.data() + q.size() - 1));
  REQUIRE(last == 3.0_r);
}
} // namespace

TEST_CASE("species array of 2.2e9 elements", "[.][big]") { check(22); }
TEST_CASE("species array of 4.4e9 elements", "[.][big]") { check(45); }
