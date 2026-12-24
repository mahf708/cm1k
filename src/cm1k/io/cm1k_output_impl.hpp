#ifndef CM1K_OUTPUT_IMPL_HPP
#define CM1K_OUTPUT_IMPL_HPP

// Reductions shared by the output files.

#include "driver/cm1k_model.hpp"
#include "io/cm1k_output.hpp"
#include "microphysics/cm1k_morrison_process.hpp"
#include "microphysics/cm1k_reflectivity.hpp"
#include "share/cm1k_comm.hpp"
#include "share/cm1k_farray.hpp"

#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace cm1k {

// A variable of the snapshot or hf file.
struct Output::Var {
  enum Dims { D2, S, U, V, W, Slab, XZ, YZ };
  std::string name, long_name, units;
  Dims dims = S;
  std::function<void(NcFile&, int)> write;   // (file, variable id)
  std::string former_name, comment;
  std::vector<int> levels = {};              // of a Slab
};

// misclibs.F, calcshflhf: heat fluxes from the kinematic fluxes that the model
// applies, the same for every surface scheme (hfx and qfx of the schemes have
// other definitions; qfx is a mass flux).
struct SurfaceHeatFluxes {
  FArray2 thflux, qvflux, tsk;
  FArray3 rf, qv;
  Real cp, lv1, lv2;
  static bool available(const FieldRegistry& r) { return r.f2.count("thflux") && r.f2.count("qvflux") && r.f2.count("tsk"); }
  static SurfaceHeatFluxes of(Model& m) {
    const auto& f = m.fields().f2;
    const Constants k = m.constants();
    return {f.at("thflux"), f.at("qvflux"), f.at("tsk"), m.state().rf, species(m.state().qa, m.config().nqv), k.cp, k.lv1, k.lv2};
  }
  KOKKOS_INLINE_FUNCTION Real sensible(int i, int j) const { return rf(i, j, 1)*cp*(1.0_r+0.8_r*qv(i, j, 1))*thflux(i, j); }
  KOKKOS_INLINE_FUNCTION Real latent(int i, int j) const { return rf(i, j, 1)*(lv1-lv2*tsk(i, j))*qvflux(i, j); }
};

// Density and liquid-water potential temperature and total water as in domaindiag.F and hifrq.F
struct DensityTheta {
  FArray3 tha, ppi;
  FArray4 q;
  FArray1 th0, pi0;
  int nqv, nql1, nql2, nqs1, nqs2;   // species: all liquid, all ice
  Real repsm1, xlv, cp;
  static DensityTheta of(Model& m) {
    const auto& st = m.state(); const auto& g = m.grid(); const auto& c = m.config(); const Constants k = m.constants();
    return {st.tha, st.ppi, st.qa, g.th0, g.pi0, c.nqv, c.nql1, c.nql2, c.nqs1, c.nqs2, k.repsm1, k.xlv, k.cp};
  }
  KOKKOS_INLINE_FUNCTION Real sum(int i, int j, int k, int first, int last) const { Real x = 0; if (first > 0) for (int n = first; n <= last; ++n) x = x+q(i, j, k, n); return x; }
  KOKKOS_INLINE_FUNCTION Real theta(int i, int j, int k) const { return th0(k)+tha(i, j, k); }
  KOKKOS_INLINE_FUNCTION Real thv(int i, int j, int k) const { return theta(i, j, k)*(1.0_r+repsm1*q(i, j, k, nqv)-sum(i, j, k, nql1, nql2)-sum(i, j, k, nqs1, nqs2)); }
  KOKKOS_INLINE_FUNCTION Real thl(int i, int j, int k) const {
    const Real th = theta(i, j, k);
    return th*(1.0_r-xlv*sum(i, j, k, nql1, nql2)/(cp*th*(pi0(k)+ppi(i, j, k))));
  }
  KOKKOS_INLINE_FUNCTION Real qt(int i, int j, int k) const { return q(i, j, k, nqv)+sum(i, j, k, nql1, nql2)+sum(i, j, k, nqs1, nqs2); }
};

// magnitude of the surface stress over density at a scalar point (turb.F)
KOKKOS_INLINE_FUNCTION Real surface_stress(const FArray3& t13, const FArray3& t23, const FArray3& rf, int i, int j) {
  const Real a = 0.5_r*(t13(i, j, 1)+t13(i + 1, j, 1)), b = 0.5_r*(t23(i, j, 1)+t23(i, j + 1, 1));
  return Kokkos::sqrt(a*a+b*b)/rf(i, j, 1);
}

// Heights found in one column (misclibs.F, calczinv and calchmix), in m above
// the lowest w level; -1 if there is none.
struct ColumnHeights {
  FArray3 tha, qv, rho;
  FArray1 th0, zh, zf;
  Real repsm1, zd;
  bool damped;   // irdamp >= 1: search below the damping layer
  int nk;
  static ColumnHeights of(Model& m) {
    const auto& st = m.state(); const auto& g = m.grid(); const auto& c = m.config();
    return {st.tha, species(st.qa, c.nqv), st.rho, g.th0, g.zh, g.zf, m.constants().repsm1, c.zd, c.irdamp >= 1, c.nz};
  }
  KOKKOS_INLINE_FUNCTION Real theta(int i, int j, int k) const { return th0(k)+tha(i, j, k); }
  // mean of theta over the levels within max(50 m, 1.5 layers) of level k
  KOKKOS_INLINE_FUNCTION Real smooth(int i, int j, int k) const {
    const Real half = 0.5_r*Kokkos::fmax(100.0_r, 3.0_r*(zf(k + 1)-zf(k)));
    Real s = 0, sw = 0;
    for (int m = k; m >= 1 && !(zh(k)-zh(m) > half); --m) { const Real w = zf(m + 1)-zf(m); s = s+theta(i, j, m)*w; sw = sw+w; }
    for (int m = k + 1; m <= nk && !(zh(m)-zh(k) > half); ++m) { const Real w = zf(m + 1)-zf(m); s = s+theta(i, j, m)*w; sw = sw+w; }
    return s/sw;
  }
  // Largest gradient of theta: first on the smoothed profile, then on the
  // profile itself near that level. -1 at the top of the search range.
  KOKKOS_INLINE_FUNCTION Real inversion(int i, int j) const {
    int ktop = nk;
    if (damped) while (ktop > 2 && zf(ktop) > zd) --ktop;
    Real gmax = -1.0e30_r, below = smooth(i, j, 1);
    int ks = nk < 2 ? nk : 2;
    for (int k = 2; k <= ktop; ++k) {
      const Real here = smooth(i, j, k), g = (here-below)/(zh(k)-zh(k - 1));
      if (g > gmax) { gmax = g; ks = k; }
      below = here;
    }
    const Real half = 0.5_r*Kokkos::fmax(100.0_r, 3.0_r*(zh(ks)-zh(ks > 1 ? ks - 1 : 1)));
    gmax = -1.0e30_r;
    int kr = ks;
    for (int k = 2; k <= ktop; ++k) {
      if (!(Kokkos::fabs(zf(k)-zf(ks)) <= half)) continue;
      const Real g = (theta(i, j, k)-theta(i, j, k - 1))/(zh(k)-zh(k - 1));
      if (g > gmax) { gmax = g; kr = k; }
    }
    return (ks >= ktop || kr >= ktop) && nk >= 3 ? -1.0_r : zf(kr)-zf(1);
  }
  // Lowest level where theta_v exceeds its mean from 20 m up by 0.2 K.
  KOKKOS_INLINE_FUNCTION Real mixed_layer(int i, int j) const {
    Real s = 0, sw = 0;
    for (int k = 1; k <= nk; ++k) {
      if (!(zh(k)-zf(1) >= 20.0_r)) continue;
      const Real thv = theta(i, j, k)*(1.0_r+repsm1*qv(i, j, k)), w = rho(i, j, k)*(zf(k + 1)-zf(k));
      s = s+w*thv; sw = sw+w;
      if (thv > s/sw+0.2_r) return zh(k)-zf(1);
    }
    return -1.0_r;
  }
};

// N sums in one reduction
template <int N> struct SumsOf {
  double v[N];
  KOKKOS_INLINE_FUNCTION SumsOf() { for (double& x : v) x = 0; }
  KOKKOS_INLINE_FUNCTION SumsOf& operator+=(const SumsOf& o) { for (int i = 0; i < N; ++i) v[i] += o.v[i]; return *this; }
};

// Extremes with the level where they occur: the lowest one if several have the
// same value. A NaN counts as infinity, so it shows.
struct Extremes {
  double max, min;
  int kmax, kmin;
  KOKKOS_INLINE_FUNCTION void add(double x, int k) {
    if (!(x == x)) { max = Kokkos::Experimental::infinity_v<double>; min = -max; kmax = kmin = k; return; }
    if (x > max || (x == max && k < kmax)) { max = x; kmax = k; }
    if (x < min || (x == min && k < kmin)) { min = x; kmin = k; }
  }
};
template <class Space> struct ExtremesReducer {
  using reducer = ExtremesReducer;
  using value_type = Extremes;
  using result_view_type = Kokkos::View<value_type, Space, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
  KOKKOS_INLINE_FUNCTION ExtremesReducer(value_type& r) : m_r(&r) {}
  KOKKOS_INLINE_FUNCTION ExtremesReducer(const Kokkos::View<value_type, Space>& r) : m_r(r), m_scalar(false) {}
  KOKKOS_INLINE_FUNCTION void join(value_type& a, const value_type& b) const {
    if (b.max > a.max || (b.max == a.max && b.kmax < a.kmax)) { a.max = b.max; a.kmax = b.kmax; }
    if (b.min < a.min || (b.min == a.min && b.kmin < a.kmin)) { a.min = b.min; a.kmin = b.kmin; }
  }
  KOKKOS_INLINE_FUNCTION void init(value_type& a) const {
    a.max = -Kokkos::Experimental::infinity_v<double>; a.min = -a.max; a.kmax = a.kmin = 2147483647;
  }
  KOKKOS_INLINE_FUNCTION value_type& reference() const { return *m_r.data(); }
  KOKKOS_INLINE_FUNCTION result_view_type view() const { return m_r; }
  KOKKOS_INLINE_FUNCTION bool references_scalar() const { return m_scalar; }
private:
  result_view_type m_r;
  bool m_scalar = true;
};

inline void sum_over_ranks(const Decomp& d, double* v, int n) {
#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) MPI_Allreduce(MPI_IN_PLACE, v, n, MPI_DOUBLE, MPI_SUM, d.comm);
#else
  (void)d; (void)v; (void)n;
#endif
}
inline void max_over_ranks(const Decomp& d, double* v, int n) {
#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) MPI_Allreduce(MPI_IN_PLACE, v, n, MPI_DOUBLE, MPI_MAX, d.comm);
#else
  (void)d; (void)v; (void)n;
#endif
}

} // namespace cm1k

template <int N> struct Kokkos::reduction_identity<cm1k::SumsOf<N>> {
  KOKKOS_FORCEINLINE_FUNCTION static cm1k::SumsOf<N> sum() { return cm1k::SumsOf<N>(); }
};

namespace cm1k {

// f(i, j, k) over 1:ni, 1:nj, k1:k2, this rank
template <typename F>
Extremes local_extremes(const Decomp& d, int k1, int k2, const F& f) {
  Extremes e{};
  Kokkos::parallel_reduce("extremes", box3(1, d.ni, 1, d.nj, k1, k2),
                          KOKKOS_LAMBDA(int i, int j, int k, Extremes& r) { r.add(double(f(i, j, k)), k); }, ExtremesReducer<HostSpace>(e));
  return e;
}
// the same over all ranks
template <typename F>
Extremes extremes_of(const Decomp& d, int k1, int k2, const F& f) {
  Extremes e = local_extremes(d, k1, k2, f);
#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) {   // MPI_MAXLOC takes the smallest index among equal values
    struct { double v; int k; } a[2]{{e.max, e.kmax}, {-e.min, e.kmin}};
    MPI_Allreduce(MPI_IN_PLACE, a, 2, MPI_DOUBLE_INT, MPI_MAXLOC, d.comm);
    e = {a[0].v, 0.0-a[1].v, a[0].k, a[1].k};
  }
#endif
  return e;
}

// Results of many small reductions, in device memory: a reduction into host
// memory waits for the device, one into at(n) does not. get() waits once.
template <class T> struct Results {
  using view_type = Kokkos::View<T, MemSpace>;
  Kokkos::View<T*, MemSpace> v;
  explicit Results(size_t n) : v("results", n) {}
  view_type at(size_t n) const { return view_type(v.data() + n); }
  std::vector<T> get() const {
    std::vector<T> r(v.extent(0));
    Kokkos::deep_copy(Kokkos::View<T*, HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(r.data(), r.size()), v);
    return r;
  }
};

// Sums of N quantities over each level k1..k2: f(i, j, k, v) adds to v[0..N-1].
// Returns them level by level, for this rank or for all ranks.
template <int N, typename F>
std::vector<SumsOf<N>> local_level_sums(const Decomp& d, int k1, int k2, const F& f) {
  const Results<SumsOf<N>> s(size_t(k2 - k1 + 1));
  for (int k = k1; k <= k2; ++k)
    Kokkos::parallel_reduce("level_sums", box2(1, d.ni, 1, d.nj),
                            KOKKOS_LAMBDA(int i, int j, SumsOf<N>& t) { f(i, j, k, t.v); }, Kokkos::Sum<SumsOf<N>, MemSpace>(s.at(size_t(k - k1))));
  return s.get();
}
// extremes of f(i, j, k) at each level, this rank
template <typename F>
std::vector<Extremes> local_level_extremes(const Decomp& d, int k1, int k2, const F& f) {
  const Results<Extremes> e(size_t(k2 - k1 + 1));
  for (int k = k1; k <= k2; ++k)
    Kokkos::parallel_reduce("level_extremes", box2(1, d.ni, 1, d.nj),
                            KOKKOS_LAMBDA(int i, int j, Extremes& r) { r.add(double(f(i, j, k)), k); }, ExtremesReducer<MemSpace>(e.at(size_t(k - k1))));
  return e.get();
}
template <int N> void sum_over_ranks(const Decomp& d, std::vector<SumsOf<N>>& s) { sum_over_ranks(d, s[0].v, int(s.size()) * N); }
template <int N, typename F>
std::vector<SumsOf<N>> level_sums(const Decomp& d, int k1, int k2, const F& f) {
  auto s = local_level_sums<N>(d, k1, k2, f);
  sum_over_ranks(d, s);
  return s;
}

// Sums over the whole domain and all ranks.
template <int N, typename F>
SumsOf<N> domain_sums(const Decomp& d, int k1, int k2, const F& f) {
  SumsOf<N> s;
  Kokkos::parallel_reduce("domain_sums", box3(1, d.ni, 1, d.nj, k1, k2),
                          KOKKOS_LAMBDA(int i, int j, int k, SumsOf<N>& t) { f(i, j, k, t.v); }, Kokkos::Sum<SumsOf<N>>(s));
  sum_over_ranks(d, s.v, N);
  return s;
}

// Radar reflectivity of the model's present state [dBZ]; needs the Morrison scheme.
struct ReflectivityField {
  morrison::Reflectivity scheme;
  FArray3 tha, ppi, rho;
  FArray1 th0, pi0;
  FArray4 q;
  int nk;
  using Levels = Kokkos::View<morrison::Reflectivity::Reference**, Device>;
  static std::optional<ReflectivityField> of(const Model& m) {
    for (const auto& p : m.processes())
      if (const auto* s = dynamic_cast<const MorrisonProcess*>(p.get())) {
        const auto& st = m.state();
        return ReflectivityField{morrison::Reflectivity(s->params()), st.tha, st.ppi, st.rho, m.grid().th0, m.grid().pi0, st.qa, m.config().nz};
      }
    return {};
  }
  KOKKOS_INLINE_FUNCTION morrison::Reflectivity::Point point(int i, int j, int k) const {
    using namespace morrison;
    return {(th0(k)+tha(i, j, k))*(pi0(k)+ppi(i, j, k)), rho(i, j, k), q(i, j, k, nqr), q(i, j, k, nqs), q(i, j, k, nqg), q(i, j, k, nncr), q(i, j, k, nncs), q(i, j, k, nncg)};
  }
  Levels melting_levels(const Decomp& d) const {
    const Levels r("melting_levels", size_t(d.ni), size_t(d.nj));
    const ReflectivityField x = *this;
    Kokkos::parallel_for("melting_levels", box2(1, d.ni, 1, d.nj), KOKKOS_LAMBDA(int i, int j) {
      r(i - 1, j - 1) = x.scheme.melting_level(x.nk, [&](int k) { return x.point(i, j, k); });
    });
    return r;
  }
  KOKKOS_INLINE_FUNCTION Real operator()(const Levels& r, int i, int j, int k) const { return scheme.dbz(point(i, j, k), k, r(i - 1, j - 1)); }
};

} // namespace cm1k

#endif
