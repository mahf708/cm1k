#include "driver/cm1k_diag.hpp"

#include <cmath>

namespace cm1k {

namespace {

struct MinMax { double lo, hi; };

// Extremes of a(i,j,k) over this rank's points; a NaN makes both infinite.
MinMax extremes(const FArray3& a, int ni, int nj, int nk) {
  double lo = 0, hi = 0;
  Kokkos::parallel_reduce("extremes", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k, double& mn, double& mx) {
    const double v = a(i, j, k), w = v == v ? v : Kokkos::Experimental::infinity_v<double>;
    if (w > mx) mx = w;
    if (v == v ? v < mn : true) mn = v == v ? v : -w;
  }, Kokkos::Min<double>(lo), Kokkos::Max<double>(hi));
  return {lo, hi};
}

struct Sums {
  static constexpr int n = 7;
  double v[n];
  KOKKOS_INLINE_FUNCTION Sums() { for (double& x : v) x = 0; }
  KOKKOS_INLINE_FUNCTION Sums& operator+=(const Sums& o) { for (int i = 0; i < n; ++i) v[i] += o.v[i]; return *this; }
};

} // namespace
} // namespace cm1k

template <> struct Kokkos::reduction_identity<cm1k::Sums> {
  KOKKOS_FORCEINLINE_FUNCTION static cm1k::Sums sum() { return cm1k::Sums(); }
};

namespace cm1k {

Stats domain_stats(Model& m) {
  const auto& b = m.grid().b;
  const auto& d = m.decomp();
  const auto& s = m.state();
  Stats r{};
  auto get = [&](const FArray3& a, int nk, double& hi, double& lo) {
    const MinMax e = extremes(a, b.ni, b.nj, nk);
    hi = e.hi; lo = -e.lo;   // both as maxima, for one reduction over ranks
  };
  get(s.ua, b.nk, r.umax, r.umin);
  get(s.va, b.nk, r.vmax, r.vmin);
  get(s.wa, b.nk + 1, r.wmax, r.wmin);
  get(s.tha, b.nk, r.thpmax, r.thpmin);
  get(s.ppi, b.nk, r.ppimax, r.ppimin);
  get(species(s.qa, m.config().nqv), b.nk, r.qvmax, r.qvmin);
  std::vector<double*> all{&r.umax, &r.umin, &r.vmax, &r.vmin, &r.wmax, &r.wmin, &r.thpmax, &r.thpmin, &r.ppimax, &r.ppimin, &r.qvmax, &r.qvmin};
#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) {
    std::vector<double> v;
    for (double* x : all) v.push_back(*x);
    MPI_Allreduce(MPI_IN_PLACE, v.data(), int(v.size()), MPI_DOUBLE, MPI_MAX, d.comm);
    for (size_t n = 0; n < v.size(); ++n) *all[n] = v[n];
  }
#else
  (void)d;
#endif
  for (size_t n = 1; n < all.size(); n += 2) *all[n] = 0.0-*all[n];
  r.cflmax = m.dyn().courant(m.dt());
  r.mass_error = m.dyn().dry_mass() / m.dyn().mass1() - 1.0;
  return r;
}

Profiles horizontal_profiles(const Model& m) {
  const auto& b = m.grid().b;
  const auto& d = m.decomp();
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  const auto& st = m.state();
  const auto ua = st.ua, va = st.va, wa = st.wa, tha = st.tha, prs = st.prs, rho = st.rho, qv = species(st.qa, m.config().nqv);
  const auto th0 = m.grid().th0, c1 = m.grid().c1, c2 = m.grid().c2;

  // Several sums per level in one pass over i, j; one reduction over ranks.
  auto to_means = [&](std::vector<Sums>& s) {
#ifdef CM1K_HAVE_MPI
    if (d.numprocs > 1) MPI_Allreduce(MPI_IN_PLACE, s[0].v, int(s.size()) * Sums::n, MPI_DOUBLE, MPI_SUM, d.comm);
#endif
    for (auto& x : s) for (double& v : x.v) v /= double(d.nx) * double(d.ny);
  };
  auto unpack = [](const std::vector<Sums>& s, int n) {
    std::vector<double> v(s.size());
    for (size_t k = 0; k < s.size(); ++k) v[k] = s[k].v[n];
    return v;
  };
  Profiles p;
  std::vector<Sums> s(nk);
  for (int k = 1; k <= nk; ++k)
    Kokkos::parallel_reduce("means", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j, Sums& t) {
      t.v[0] += ua(i, j, k); t.v[1] += va(i, j, k);
      t.v[2] += double(th0(k)) + double(tha(i, j, k));
      t.v[3] += qv(i, j, k); t.v[4] += prs(i, j, k); t.v[5] += rho(i, j, k);
      t.v[6] += wa(i, j, k);
    }, Kokkos::Sum<Sums>(s[k - 1]));
  to_means(s);
  p.u = unpack(s, 0); p.v = unpack(s, 1); p.th = unpack(s, 2); p.qv = unpack(s, 3); p.prs = unpack(s, 4); p.rho = unpack(s, 5);
  const auto w = unpack(s, 6);

  for (int k = 1; k <= nk; ++k) {
    const double um = p.u[k - 1], vm = p.v[k - 1];
    Kokkos::parallel_reduce("variances", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j, Sums& t) {
      const double up = 0.5*(double(ua(i, j, k))+double(ua(i + 1, j, k)))-um, vp = 0.5*(double(va(i, j, k))+double(va(i, j + 1, k)))-vm;
      t.v[0] += up*up; t.v[1] += vp*vp;
    }, Kokkos::Sum<Sums>(s[k - 1]));
  }
  to_means(s);
  p.upup_zh = unpack(s, 0); p.vpvp_zh = unpack(s, 1);

  s[0] = Sums();
  for (int k = 2; k <= nk; ++k) {
    const double wm = w[k - 1], u1 = p.u[k - 2], u2 = p.u[k - 1], v1 = p.v[k - 2], v2 = p.v[k - 1];
    const double t1 = p.th[k - 2], t2 = p.th[k - 1], q1 = p.qv[k - 2], q2 = p.qv[k - 1];
    Kokkos::parallel_reduce("fluxes", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j, Sums& t) {
      const double wp = wa(i, j, k)-wm, a = c1(k), c = c2(k);
      auto u = [&](int kk) { return 0.5*(double(ua(i, j, kk))+double(ua(i + 1, j, kk))); };
      auto v = [&](int kk) { return 0.5*(double(va(i, j, kk))+double(va(i, j + 1, kk))); };
      t.v[0] += wp*wp;
      t.v[1] += wp*(a*(u(k - 1)-u1)+c*(u(k)-u2));
      t.v[2] += wp*(a*(v(k - 1)-v1)+c*(v(k)-v2));
      t.v[3] += wp*(a*(double(th0(k - 1))+double(tha(i, j, k - 1))-t1)+c*(double(th0(k))+double(tha(i, j, k))-t2));
      t.v[4] += wp*(a*(double(qv(i, j, k - 1))-q1)+c*(double(qv(i, j, k))-q2));
    }, Kokkos::Sum<Sums>(s[k - 1]));
  }
  to_means(s);
  p.wpwp_zf = unpack(s, 0); p.upwp_lin = unpack(s, 1); p.vpwp_lin = unpack(s, 2); p.wpthp_lin = unpack(s, 3); p.wpqvp_lin = unpack(s, 4);
  return p;
}

} // namespace cm1k
