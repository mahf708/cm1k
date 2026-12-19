#ifndef CM1K_ISENTROPIC_HPP
#define CM1K_ISENTROPIC_HPP

// A simple initial state for tests that run the model without reference data.

#include "cm1k_testing.hpp"
#include "driver/cm1k_model.hpp"
#include "share/cm1k_math.hpp"

#include <cmath>

namespace cm1k::testing {

// Dry atmosphere of constant potential temperature (300 K) at rest or in
// uniform flow, hydrostatic in the model's discrete sense, plus a warm bubble.
inline void isentropic(Model& m, double u, double v, double bubble, bool default_processes = true) {
  const auto& c = m.config();
  const auto& k = m.constants();
  const auto& g = m.grid();
  const auto& b = g.b;
  auto set = [&](const FArray1& a, auto f) {
    auto h = a.to_host();
    for (int n = h.lb(0); n <= h.ub(0); ++n) h(n) = Real(f(n));
    Kokkos::deep_copy(a.view(), h.view());
  };
  const double th = 300.0, dz = c.dz;
  auto pi = [&](double z) { return 1.0 - double(k.g)*z/(double(k.cp)*th); };
  auto rho = [&](double z) { return 1.0e5*std::pow(pi(z), double(k.cpdrd))/(double(k.rd)*th*pi(z)); };
  auto zs = [&](int n) { return (n - 0.5)*dz; };
  for (const auto& a : {g.mh, g.rmh, g.mf, g.rmf}) set(a, [](int) { return 1.0; });
  for (const auto& a : {g.c1, g.c2}) set(a, [](int) { return 0.5; });
  set(g.zh, zs);
  set(g.zf, [&](int n) { return (n - 1)*dz; });
  set(g.pi0, [&](int n) { return pi(zs(n)); });
  for (const auto& a : {g.th0, g.thv0}) set(a, [&](int) { return th; });
  set(g.rth0, [&](int) { return 1.0/th; });
  set(g.rho0, [&](int n) { return rho(zs(n)); });
  set(g.rr0, [&](int n) { return 1.0/rho(zs(n)); });
  set(g.rf0, [&](int n) { return 0.5*(rho(zs(n - 1)) + rho(zs(n))); });
  set(g.rrf0, [&](int n) { return 2.0/(rho(zs(n - 1)) + rho(zs(n))); });
  set(g.prs0, [&](int n) { return 1.0e5*std::pow(pi(zs(n)), double(k.cpdrd)); });
  set(g.u0, [&](int) { return u; });
  set(g.v0, [&](int) { return v; });

  const auto& s = m.state();
  const auto& d = m.decomp();
  s.ua.fill(Real(u)); s.va.fill(Real(v)); s.wa.fill(0.0_r); s.ppi.fill(0.0_r); s.ppx.fill(0.0_r);
  Kokkos::deep_copy(s.qa.view(), 0.0_r);
  const auto tha = s.tha, rh = s.rho, prs = s.prs;
  const auto pi0 = g.pi0;
  const int io = d.myi1 - 1, jo = d.myj1 - 1;
  const Real cx = 0.5_r*Real(d.nx + 1), cy = 0.5_r*Real(d.ny + 1), cz = 0.4_r*Real(b.nk), amp = Real(bubble);
  const Constants kc = k;
  Kokkos::parallel_for(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int kk) {
    const Real x = (Real(i + io)-cx)/4.0_r, y = (Real(j + jo)-cy)/4.0_r, z = (Real(kk)-cz)/3.0_r;
    const Real r2 = x*x+y*y+z*z;
    tha(i, j, kk) = r2 < 1.0_r ? amp*(1.0_r-r2) : 0.0_r;
    prs(i, j, kk) = 1.0e5_r*pow_pos(pi0(kk), kc.cpdrd);
    rh(i, j, kk) = prs(i, j, kk)/(kc.rd*(300.0_r+tha(i, j, kk))*pi0(kk));
  });
  m.start();
  if (default_processes) m.add_default_processes();
}

inline double maxabs(const Model& m, const FArray3& a, double ref) {
  const auto& b = m.grid().b;
  double x = 0;
  Kokkos::parallel_reduce(box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k, double& mx) {
    const double v = Kokkos::fabs(double(a(i, j, k)) - ref);
    if (!(v <= mx)) mx = v;
  }, Kokkos::Max<double>(x));
  return allreduce_max(m.decomp(), x);
}

} // namespace cm1k::testing

#endif
