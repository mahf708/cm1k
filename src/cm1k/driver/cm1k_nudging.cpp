#include "driver/cm1k_nudging.hpp"

#include "driver/cm1k_model.hpp"

#include <algorithm>
#include <cmath>

namespace cm1k {

void Nudging::initialize(Model& m) {
  const auto& b = m.grid().b;
  const auto zh = m.grid().zh.to_host(), zf = m.grid().zf.to_host();
  auto z = m.config().nudging.z, q = m.config().nudging.qv;
  if (z.front() > 0.0_r) {
    q.insert(q.begin(), q[0]-z[0]*(q[1]-q[0])/(z[1]-z[0]));
    z.insert(z.begin(), 0.0_r);
  }
  if (const Real top = zf(b.nk + 1); z.back() < top) {
    const std::size_t n = z.size();
    q.push_back(q[n - 1]+(top-z[n - 1])*(q[n - 1]-q[n - 2])/(z[n - 1]-z[n - 2]));
    z.push_back(top);
  }
  m_tend = FArray1("nudging_tendency", {1}, {b.nk});
  m_target = FArray<1, HostSpace>("nudging_target", {1}, {b.nk});   // not m_tend.to_host(), the same memory on a CPU
  for (int k = 1; k <= b.nk; ++k) {
    std::size_t up = 1;
    while (z[up] < zh(k)) ++up;
    const Real frac = (zh(k)-z[up - 1])/(z[up]-z[up - 1]);
    m_target(k) = q[up - 1]+(q[up]-q[up - 1])*frac;
  }
}

void Nudging::add_tendencies(Model& m) {
  const auto& c = m.config();
  const auto& p = c.nudging;
  const auto& b = m.grid().b;
  const double after = m.mtime()+m.time().dbldt();
  if (!(after > double(p.start) && after < double(p.end))) return;
  const Real time = Real(m.mtime()+double(m.dt()));
  const Real fac = p.ramp < smeps ? 1.0_r : std::min(std::max((time-p.time1)/p.ramp, 0.0_r), 1.0_r);

  // domain means, area-weighted as get_avg_uvtq has them. The power of two brings the terms below ExactSum's
  // limit without rounding
  const int ni = b.ni, nj = b.nj, nk = b.nk, nqv = c.nqv;
  const auto qv = species(m.state().qa, nqv);
  const Real area = c.dx*c.dy;
  const double scale = std::exp2(-std::ceil(std::log2(double(area))));
  const Kokkos::View<std::int64_t*, Device> hi("nudging_hi", nk), lo("nudging_lo", nk);
  for (int k = 1; k <= nk; ++k)
    Kokkos::parallel_reduce("nudging_mean", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j, std::int64_t& h, std::int64_t& l) {
      ExactSum::add(double(qv(i, j, k)*area)*scale, h, l);
    }, Kokkos::subview(hi, k - 1), Kokkos::subview(lo, k - 1));
  const auto hh = Kokkos::create_mirror_view_and_copy(HostSpace(), hi), hl = Kokkos::create_mirror_view_and_copy(HostSpace(), lo);
  std::vector<ExactSum> s(nk);
  for (int k = 0; k < nk; ++k) { s[k].hi = hh(k); s[k].lo = hl(k); s[k].carry(); }
  allreduce(m.decomp(), s);

  const double per_area = 1.0/(double(c.dx*Real(c.nx))*double(c.dy*Real(c.ny)));
  const auto zh = m.grid().zh.to_host();
  const auto tend = m_tend.to_host();
  for (int k = 1; k <= nk; ++k) {
    const Real mean = Real(s[k - 1].value()/scale*per_area);
    tend(k) = zh(k) > p.zmin ? -fac*( mean-m_target(k) )/(p.tau) : 0.0_r;
  }
  m_tend.deep_copy_from(tend);
  const auto t = m_tend;
  const auto qten = m.ten().qten;
  Kokkos::parallel_for("nudging", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    qten(i, j, k, nqv) = qten(i, j, k, nqv)+t(k);
  });
}

} // namespace cm1k
