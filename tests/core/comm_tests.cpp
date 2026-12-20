#include <cmath>
#include <catch2/catch.hpp>

#include "cm1k_testing.hpp"
#include "share/cm1k_comm.hpp"

using namespace cm1k;

namespace {
// a value that names the global point, periodic in x and y
KOKKOS_INLINE_FUNCTION Real tag(int ig, int jg, int k, int nx, int ny, int f) {
  const int i = (ig - 1 + 2*nx) % nx, j = (jg - 1 + 2*ny) % ny;
  return Real(i + nx*(j + ny*(k + 4*f)));
}
} // namespace

TEST_CASE("Rank layout covers the domain once", "[comm]") {
  for (int np : {1, 2, 3, 6, 12, 16}) {
    long n = 0;
    for (int r = 0; r < np; ++r) {
      const Decomp d = Decomp::layout(np, r, 64, 64);
      n += long(d.ni)*d.nj;
      REQUIRE(d.neighbour(0, 0) == r);
      const Decomp e = Decomp::layout(np, d.neighbour(1, 0), 64, 64);
      REQUIRE(e.neighbour(-1, 0) == r);
      REQUIRE(e.myi1 == (d.myi2 % 64) + 1);
    }
    REQUIRE(n == 64*64);
  }
  REQUIRE_THROWS(Decomp::layout(64, 0, 8, 8));
  // 4096 Frontier nodes: CM1's choice, and one set by hand
  REQUIRE(Decomp::layout(32768, 0, 29240, 29240).nodex == 128);
  const Decomp f = Decomp::layout(12, 7, 64, 64, 2);
  REQUIRE(f.nodex == 2);
  REQUIRE(f.nodey == 6);
  REQUIRE(f.neighbour(0, 1) == 9);
  REQUIRE_THROWS(Decomp::layout(12, 0, 64, 64, 5));
}

TEST_CASE("Halo exchange fills exactly the requested points", "[comm]") {
  const int nx = 17, ny = 14, nk = 3;
  const Decomp d = testing::decomp(nx, ny);
  const int ni = d.ni, nj = d.nj, io = d.myi1 - 1, jo = d.myj1 - 1;
  const Stagger stag[4] = {Stagger::C, Stagger::U, Stagger::V, Stagger::C};
  std::vector<FArray3> a;
  std::vector<HaloField> fields;
  for (int f = 0; f < 4; ++f) {
    const int ei = stag[f] == Stagger::U, ej = stag[f] == Stagger::V;
    const FArray3 x("x", {-2, -2, 0}, {ni + 3 + ei, nj + 3 + ej, nk + 1});
    x.fill(-1.0_r);
    Kokkos::parallel_for(box3(1, ni + ei, 1, nj + ej, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      x(i, j, k) = tag(i + io, j + jo, k, nx, ny, f);
    });
    a.push_back(x);
    fields.push_back(HaloField{x, stag[f], f == 3 ? 1 : 3, f == 3 ? unsigned(kAll) : unsigned(kFaces), 1, nk});
  }
  HaloExchange h("test", d, fields);
  REQUIRE_THROWS(h.end());
  for (int rep = 0; rep < 2; ++rep) {
    h.start();
    REQUIRE(h.active());
    REQUIRE_THROWS(h.start());
    h.end();
  }
  for (int f = 0; f < 4; ++f) {
    const auto x = a[f].to_host();
    const int ei = stag[f] == Stagger::U, ej = stag[f] == Stagger::V, g = fields[f].width;
    long bad = 0;
    for (int k = 0; k <= nk + 1; ++k)
      for (int j = x.lb(1); j <= x.ub(1); ++j)
        for (int i = x.lb(0); i <= x.ub(0); ++i) {
          const bool in_i = i >= 1 && i <= ni + ei, in_j = j >= 1 && j <= nj + ej;
          const bool near = i >= 1 - g && i <= ni + ei + g && j >= 1 - g && j <= nj + ej + g;
          const bool filled = k >= 1 && k <= nk && near && (in_i || in_j || fields[f].faces == kAll);
          bad += x(i, j, k) != (filled ? tag(i + io, j + jo, k, nx, ny, f) : -1.0_r);
        }
    INFO("field " << f);
    REQUIRE(bad == 0);
  }
}

TEST_CASE("Halo exchange of a part of the levels", "[comm]") {
  const int nx = 17, ny = 14, nk = 6;
  const Decomp d = testing::decomp(nx, ny);
  const int ni = d.ni, nj = d.nj, io = d.myi1 - 1, jo = d.myj1 - 1;
  std::vector<FArray3> a;
  std::vector<HaloField> fields;
  for (int f = 0; f < 3; ++f) {
    const FArray3 x("x", {-2, -2, 0}, {ni + 3, nj + 3, nk + 1});
    x.fill(-1.0_r);
    Kokkos::parallel_for(box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) { x(i, j, k) = tag(i + io, j + jo, k, nx, ny, f); });
    a.push_back(x);
    fields.push_back(HaloField{x, Stagger::C, 2, kFaces, 1, nk});
  }
  HaloExchange h("levels", d, fields);
  auto wrong = [&](int f, int k1, int k2) {   // halo points that are not filled at k1..k2, or changed elsewhere
    const auto x = a[f].to_host();
    long bad = 0;
    for (int k = 1; k <= nk; ++k)
      for (int j = -1; j <= nj + 2; ++j)
        for (int i = -1; i <= ni + 2; ++i) {
          const bool in_i = i >= 1 && i <= ni, in_j = j >= 1 && j <= nj;
          if (in_i == in_j) continue;         // owned, or a corner
          bad += x(i, j, k) != (k >= k1 && k <= k2 ? tag(i + io, j + jo, k, nx, ny, f) : -1.0_r);
        }
    return bad;
  };
  h.set_levels(0, 2, 4);
  h.set_levels(1, 1, 0);       // none
  h.exchange();
  REQUIRE(wrong(0, 2, 4) == 0);
  REQUIRE(wrong(1, 1, 0) == 0);
  REQUIRE(wrong(2, 1, nk) == 0);
  h.set_levels(0, 1, nk);
  h.set_levels(1, nk, nk);
  h.set_levels(2, 1, 0);
  h.exchange();
  REQUIRE(wrong(0, 1, nk) == 0);
  REQUIRE(wrong(1, nk, nk) == 0);
  h.start();
  REQUIRE_THROWS(h.set_levels(0, 1, 1));
  h.end();
}

TEST_CASE("ExactSum does not depend on order or ranks", "[comm]") {
  const int nx = 40, ny = 30;
  const Decomp d = testing::decomp(nx, ny);
  auto value = KOKKOS_LAMBDA(int ig, int jg) { return 1.1 + 1.0e-3*ig*jg + 1.0/(3.0*ig + jg); };
  std::vector<ExactSum> s(1);
  const int io = d.myi1 - 1, jo = d.myj1 - 1;
  Kokkos::parallel_reduce(box2(1, d.ni, 1, d.nj), KOKKOS_LAMBDA(int i, int j, std::int64_t& hi, std::int64_t& lo) {
    ExactSum::add(value(i + io, j + jo), hi, lo);
  }, s[0].hi, s[0].lo);
  allreduce(d, s);
  // the same terms in another order, on one rank
  ExactSum t;
  double plain = 0;
  for (int i = nx; i >= 1; --i)
    for (int j = 1; j <= ny; ++j) { ExactSum::add(value(i, j), t.hi, t.lo); plain += value(i, j); }
  REQUIRE(s[0].value() == t.value());
  REQUIRE(t.value() == Approx(plain).epsilon(1.0e-14));
  REQUIRE_THROWS(ExactSum::check_terms(std::int64_t(1) << 28));
}

TEST_CASE("ExactSum holds sums beyond 2^39", "[comm]") {
  // 1e12 points of about 1: the integers of one rank are far from their limits, those of a plain sum are not
  const Decomp d = testing::decomp(40, 30);
  std::vector<ExactSum> s(2);
  const std::int64_t unit = std::int64_t(1) << 24;
  s[0].hi = (std::int64_t(1) << 38)*unit + 5; s[0].lo = 7;    // 2^38 per rank, and a few of the last bits
  allreduce(d, s);
  const double n = d.numprocs;
  REQUIRE(s[0].value() == n*std::ldexp(1.0, 38) + n*5.0/double(unit));
  REQUIRE(s[1].value() == 0.0);
  // one rank, four times the sum at which 64 bits overflow
  ExactSum t;
  t.top = std::int64_t(1) << 33;
  t.hi = 3*unit;
  REQUIRE(t.value() == std::ldexp(1.0, 41) + 3.0);
  // the halves are taken apart without loss, at any size that a rank can reach
  const Decomp one = Decomp::serial(40, 30);
  for (const std::int64_t h : {std::int64_t(0), unit - 1, (std::int64_t(1) << 32) - 1, std::int64_t(1) << 32, std::int64_t(1) << 61}) {
    std::vector<ExactSum> a(1), b(1);
    a[0].hi = b[0].hi = h; a[0].lo = b[0].lo = (std::int64_t(1) << 37) + 11;
    allreduce(one, a);
    REQUIRE(a[0].hi < (std::int64_t(1) << 32));
    REQUIRE(a[0].value() == b[0].value());
  }
}

TEST_CASE("ExactSum in blocks of levels equals the sum at once", "[comm]") {
  const int nx = 40, ny = 30, nk = 23;
  const Decomp d = testing::decomp(nx, ny);
  const int io = d.myi1 - 1, jo = d.myj1 - 1, ni = d.ni, nj = d.nj;
  auto sum = [&](std::int64_t max_terms, int& blocks) {
    std::vector<ExactSum> s(1);
    blocks = 0;
    sum_blocks(std::int64_t(ni)*nj, nk, s, [&](int k1, int k2, std::vector<ExactSum>& t) {
      ++blocks;
      Kokkos::parallel_reduce("block", box3(1, ni, 1, nj, k1, k2), KOKKOS_LAMBDA(int i, int j, int k, std::int64_t& hi, std::int64_t& lo) {
        ExactSum::add(1.1 + 1.0e-3*(i + io)*(j + jo) + 1.0/(3.0*k + i + io), hi, lo);
      }, t[0].hi, t[0].lo);
    }, max_terms);
    allreduce(d, s);
    return s[0].value();
  };
  int one = 0, some = 0, all = 0;
  const double x = sum(ExactSum::max_terms, one);
  REQUIRE(x > 0);
  REQUIRE(sum(std::int64_t(ni)*nj*5, some) == x);   // the last block is smaller
  REQUIRE(sum(1, all) == x);                        // never less than a level
  REQUIRE(one == 1);
  REQUIRE(some == 5);
  REQUIRE(all == nk);
}
