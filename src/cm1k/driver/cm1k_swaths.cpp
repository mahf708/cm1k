#include "driver/cm1k_swaths.hpp"

#include "driver/cm1k_model.hpp"

#include <map>

namespace cm1k {

namespace {
// initial value; lower bound and WENO epsilon (over the machine epsilon) of movesfc
struct Constant { Real initial, lowest, weps; };
const std::map<std::string, Constant>& constants() {
  static const std::map<std::string, Constant> c{
      {"sws", {0.0_r, 0.0_r, 10.0_r}}, {"svs", {-1000.0_r, -1000.0_r, 1.0_r}}, {"sps", {200000.0_r, -200000.0_r, 1000.0_r}},
      {"srs", {0.0_r, 0.0_r, 0.01_r}}, {"sgs", {0.0_r, 0.0_r, 0.01_r}}, {"sus", {-1000.0_r, -1000.0_r, 10.0_r}}, {"shs", {0.0_r, 0.0_r, 100.0_r}}};
  return c;
}

// a and, if allocated, b become the extreme of themselves and value(i, j)
template <typename F>
void join(const Bounds& n, const FArray2& a, const FArray2& b, bool smallest, const F& value) {
  const bool two = b.is_allocated();
  Kokkos::parallel_for("swath", box2(1, n.ni, 1, n.nj), KOKKOS_LAMBDA(int i, int j) {
    const Real x = value(i, j);
    a(i, j) = smallest ? Kokkos::fmin(a(i, j), x) : Kokkos::fmax(a(i, j), x);
    if (two) b(i, j) = smallest ? Kokkos::fmin(b(i, j), x) : Kokkos::fmax(b(i, j), x);
  });
}
} // namespace

void Swaths::initialize(Model& m) {
  const auto& c = m.config();
  const auto& b = m.grid().b;
  if (m_f.empty())
    for (const auto& n : c.swaths) {
      const auto& x = constants().at(n);
      auto make = [&](const std::string& name) {
        FArray2 a(name, {b.ib, b.jb}, {b.ie, b.je});
        m.fields().add(name, a);
        return a;
      };
      One f;
      f.name = n;
      f.a = make(n);
      f.lowest = x.lowest;
      if (c.imove == 1) { f.translated = make(n + "2"); f.mover = SurfaceMover(m, {x.weps}); }
      m_f.push_back(std::move(f));
    }
  for (const auto& f : m_f) {
    f.a.fill(constants().at(f.name).initial);
    if (f.translated.is_allocated()) f.translated.fill(constants().at(f.name).initial);
  }
}

void Swaths::restart_fields(RestartFields& r) {
  for (const auto& f : m_f) {
    r.optional_carry(f.name);
    if (f.translated.is_allocated()) r.optional_carry(f.name + "2");
  }
}

void Swaths::diagnose(Model& m) {
  for (auto& f : m_f) {
    update(m, f.name, f.a, f.translated);
    if (f.mover.active()) f.mover.move(m, {f.translated}, f.lowest);
  }
}

void Swaths::update(Model& m, const std::string& which, const FArray2& a, const FArray2& translated) const {
  const auto& c = m.config();
  const auto& g = m.grid();
  const int nk = g.b.nk;
  const auto ua = m.state().ua, va = m.state().va, wa = m.state().wa, prs = m.state().prs;
  const Real rdx = g.rdx, rdy = g.rdy, umove = c.umove, vmove = c.vmove;
  const auto zeta = KOKKOS_LAMBDA(int i, int j, int k) { return (va(i, j, k)-va(i - 1, j, k))*rdx-(ua(i, j, k)-ua(i, j - 1, k))*rdy; };
  auto species_of = [&](const char* q) {
    for (int n = 1; n <= c.numq; ++n) if (c.qname[std::size_t(n - 1)] == q) return species(m.state().qa, n);
    return FArray3();
  };
  if (which == "sws") {
    join(g.b, a, translated, false, KOKKOS_LAMBDA(int i, int j) {
      const Real u = umove+0.5_r*(ua(i, j, 1)+ua(i + 1, j, 1)), v = vmove+0.5_r*(va(i, j, 1)+va(i, j + 1, 1));
      return Kokkos::sqrt(u*u+v*v);
    });
  } else if (which == "svs") {
    join(g.b, a, translated, false, KOKKOS_LAMBDA(int i, int j) { return zeta(i, j, 1); });
  } else if (which == "sps") {
    const auto prs0 = g.prs0;
    join(g.b, a, translated, true, KOKKOS_LAMBDA(int i, int j) { return prs(i, j, 1)-prs0(1); });
  } else if (which == "srs" || which == "sgs") {
    const auto q = species_of(which == "srs" ? "qr" : "qg");
    if (q.is_allocated()) join(g.b, a, translated, false, KOKKOS_LAMBDA(int i, int j) { return q(i, j, 1); });
  } else if (which == "sus") {
    const auto zf = g.zf.to_host();
    int k = 2;
    while (zf(k) < 5000.0_r && k < nk) ++k;
    join(g.b, a, translated, false, KOKKOS_LAMBDA(int i, int j) { return wa(i, j, k); });
  } else if (which == "shs") {
    const auto zh = g.zh, zf = g.zf;
    join(g.b, a, translated, false, KOKKOS_LAMBDA(int i, int j) {
      constexpr Real low = 2000.0_r, high = 5000.0_r;
      Real uh = 0.0_r;
      for (int k = 1; k <= nk; ++k) {
        if (!(zh(k) >= low && zh(k) <= high)) continue;
        const Real wbar = Kokkos::fmax(0.0_r, 0.5_r*(wa(i, j, k)+wa(i, j, k + 1)));
        const Real zbar = Kokkos::fmax(0.0_r, 0.25_r*(zeta(i, j, k)+zeta(i + 1, j, k)+zeta(i, j + 1, k)+zeta(i + 1, j + 1, k)));
        uh = uh+(Kokkos::fmin(zf(k + 1), high)-Kokkos::fmax(zf(k), low))*wbar*zbar;
      }
      return uh;
    });
  }
}

} // namespace cm1k
