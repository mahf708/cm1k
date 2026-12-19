#include <catch2/catch.hpp>

#include "share/cm1k_farray.hpp"

namespace cm1k { int precision_bytes(); }

TEST_CASE("FArray keeps Fortran bounds and i-fastest layout", "[core]") {
  using namespace cm1k;
  // A halo-padded field like ua(ib:ie+1, jb:je, kb:ke) with ngxy = 3.
  FArray<3> a("a", {-2, -2, 0}, {9, 7, 5});
  REQUIRE(a.extent(0) == 12);
  REQUIRE(a.extent(1) == 10);
  REQUIRE(a.extent(2) == 6);

  Kokkos::parallel_for(box3(-2, 9, -2, 7, 0, 5), KOKKOS_LAMBDA(int i, int j, int k) {
    a(i, j, k) = Real(i + 100 * j + 10000 * k);
  });
  auto h = a.to_host();
  REQUIRE(h(-2, -2, 0) == Real(-202));
  REQUIRE(h(9, 7, 5) == Real(9 + 700 + 50000));
  // LayoutLeft: stepping i moves by one element in memory.
  REQUIRE(&h(0, 0, 0) + 1 == &h(1, 0, 0));
}

TEST_CASE("Working precision matches the build option", "[core]") {
#ifdef CM1K_DOUBLE_PRECISION
  REQUIRE(cm1k::precision_bytes() == 8);
#else
  REQUIRE(cm1k::precision_bytes() == 4);
#endif
}
