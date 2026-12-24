#include "driver/cm1k_nudging.hpp"

#include "driver/cm1k_model.hpp"

#include <algorithm>

namespace cm1k {

void Nudging::initialize(Model& m) {
  const int nk = m.grid().b.nk;
  const auto zh = m.grid().zh.to_host(), zf = m.grid().zf.to_host();
  const auto& p = m.config().nudging;
  const std::vector<Real>* const profile[4] = {&p.th, &p.qv, &p.u, &p.v};
  for (int n = 0; n < 4; ++n) {
    auto z = p.z, x = *profile[n];
    if (z.front() > 0.0_r) {
      x.insert(x.begin(), x[0]-z[0]*(x[1]-x[0])/(z[1]-z[0]));
      z.insert(z.begin(), 0.0_r);
    }
    if (const Real top = zf(nk + 1); z.back() < top) {
      const std::size_t l = z.size();
      x.push_back(x[l - 1]+(top-z[l - 1])*(x[l - 1]-x[l - 2])/(z[l - 1]-z[l - 2]));
      z.push_back(top);
    }
    m_target[n].resize(std::size_t(nk));
    for (int k = 1; k <= nk; ++k) {
      std::size_t up = 1;
      while (z[up] < zh(k)) ++up;
      const Real frac = (zh(k)-z[up - 1])/(z[up]-z[up - 1]);
      m_target[n][std::size_t(k - 1)] = x[up - 1]+(x[up]-x[up - 1])*frac;
    }
  }
}

void Nudging::add_tendencies(Model& m) {
  const auto& c = m.config();
  const auto& p = c.nudging;
  const double after = m.mtime()+m.time().dbldt();
  if (!(after > double(p.start) && after < double(p.end))) return;
  const Real time = Real(m.mtime()+double(m.dt()));
  const Real fac = p.ramp < smeps ? 1.0_r : std::min(std::max((time-p.time1)/p.ramp, 0.0_r), 1.0_r);

  const auto& mean = m.dyn().means();   // set by begin_tendencies
  const std::vector<Real>* const now[4] = {&mean.th_host, &mean.qv_host, &mean.u_host, &mean.v_host};
  const bool on[4] = {p.do_th, p.do_qv, p.do_u, p.do_v};
  const Real move[4] = {0.0_r, 0.0_r, c.umove, c.vmove};
  const int ni = m.grid().b.ni, nj = m.grid().b.nj, nk = m.grid().b.nk, nqv = c.nqv;
  const auto zh = m.grid().zh.to_host();
  const Kokkos::View<Real*[4], Device> ten("nudging", std::size_t(nk));
  const auto h = Kokkos::create_mirror_view(ten);
  for (std::size_t n = 0; n < 4; ++n)
    for (std::size_t k = 0; k < std::size_t(nk); ++k)
      h(k, n) = on[n] && zh(int(k) + 1) > p.zmin ? -fac*( (move[n]+(*now[n])[k])-m_target[n][k] )/(p.tau) : 0.0_r;
  Kokkos::deep_copy(ten, h);

  const auto uten1 = m.ten().uten1, vten1 = m.ten().vten1, thten1 = m.ten().thten1;
  const auto qten = m.ten().qten;
  const bool th = p.do_th, qv = p.do_qv, u = p.do_u, v = p.do_v;
  Kokkos::parallel_for("nudging", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    if (u && j <= nj) uten1(i, j, k) = uten1(i, j, k)+ten(k - 1, 2);
    if (v && i <= ni) vten1(i, j, k) = vten1(i, j, k)+ten(k - 1, 3);
    if (th && i <= ni && j <= nj) thten1(i, j, k) = thten1(i, j, k)+ten(k - 1, 0);
    if (qv && i <= ni && j <= nj) qten(i, j, k, nqv) = qten(i, j, k, nqv)+ten(k - 1, 1);
  });
}

} // namespace cm1k
