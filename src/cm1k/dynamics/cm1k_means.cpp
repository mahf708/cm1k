#include "dynamics/cm1k_means.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cm1k {

namespace {
constexpr int kMeans = 4;
struct LevelSums {
  std::int64_t hi[kMeans], lo[kMeans], bad;
  KOKKOS_INLINE_FUNCTION LevelSums() : bad(0) { for (int n = 0; n < kMeans; ++n) hi[n] = lo[n] = 0; }
  KOKKOS_INLINE_FUNCTION LevelSums& operator+=(const LevelSums& o) {
    for (int n = 0; n < kMeans; ++n) { hi[n] += o.hi[n]; lo[n] += o.lo[n]; }
    bad += o.bad;
    return *this;
  }
  // |x| < 2^12, which with ExactSum's 2^27 terms stays within its integers. A NaN counts as bad.
  KOKKOS_INLINE_FUNCTION void add(int n, double x) {
    if (x > -4096.0 && x < 4096.0) ExactSum::add(x, hi[n], lo[n]);
    else ++bad;
  }
};
} // namespace

} // namespace cm1k

template <> struct Kokkos::reduction_identity<cm1k::LevelSums> {
  KOKKOS_FORCEINLINE_FUNCTION static cm1k::LevelSums sum() { return cm1k::LevelSums(); }
};

namespace cm1k {

void DomainMeans::compute(const Config& c, const Decomp& d, const Grid& g, const State& s) {
  const int ni = g.b.ni, nj = g.b.nj, nk = g.b.nk;
  if (!u.is_allocated()) {
    u = FArray1("uavg", {1}, {nk}); v = FArray1("vavg", {1}, {nk}); th = FArray1("thavg", {1}, {nk}); qv = FArray1("qvavg", {1}, {nk});
    for (auto* a : {&u_host, &v_host, &th_host, &qv_host}) a->resize(std::size_t(nk));
  }
  ExactSum::check_terms(std::int64_t(ni)*nj);
  const auto ua = s.ua, va = s.va, tha = s.tha, qa = species(s.qa, c.nqv);
  const auto th0 = g.th0;
  // each term times the area of its column, rounded as in the Fortran, then scaled by a power of two (exact)
  // to the size of the variable, for the range of ExactSum
  const Real tem = c.dx*c.dy;
  const double power = std::exp2(std::ceil(std::log2(double(tem)))), down = 1.0/power;
  using Result = Kokkos::View<LevelSums, MemSpace>;
  const Kokkos::View<LevelSums*, MemSpace> level("level_sums", std::size_t(nk));
  for (int k = 1; k <= nk; ++k)
    Kokkos::parallel_reduce("domain_means", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j, LevelSums& t) {
      t.add(0, double(ua(i, j, k)*tem)*down);
      t.add(1, double(va(i, j, k)*tem)*down);
      t.add(2, double((th0(k)+tha(i, j, k))*tem)*down);
      t.add(3, double(qa(i, j, k)*tem)*down);
    }, Kokkos::Sum<LevelSums, MemSpace>(Result(level.data() + (k - 1))));
  const auto h = Kokkos::create_mirror_view_and_copy(HostSpace(), level);
  std::vector<ExactSum> sum(std::size_t(nk)*kMeans + 1);
  for (int k = 0; k < nk; ++k) {
    for (int n = 0; n < kMeans; ++n) { auto& x = sum[std::size_t(k*kMeans + n)]; x.hi = h(k).hi[n]; x.lo = h(k).lo[n]; }
    sum.back().hi += h(k).bad;
  }
  allreduce(d, sum);
  if (sum.back().hi != 0 || sum.back().top != 0) throw std::runtime_error("cm1k: u, v, theta or qv is NaN or very large at some points; the run has failed");
  const double temd = 1.0/(double(Real(double(c.dx)*c.nx))*double(Real(double(c.dy)*c.ny)));
  std::vector<Real>* host[kMeans] = {&u_host, &v_host, &th_host, &qv_host};
  const FArray1 device[kMeans] = {u, v, th, qv};
  for (int n = 0; n < kMeans; ++n) {
    auto a = device[n].to_host();
    for (int k = 1; k <= nk; ++k) a(k) = (*host[n])[std::size_t(k - 1)] = Real(sum[std::size_t((k - 1)*kMeans + n)].value()*power*temd);
    device[n].deep_copy_from(a);
  }
}

} // namespace cm1k
