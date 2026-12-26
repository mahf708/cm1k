#include "driver/cm1k_time_varying.hpp"

#include "driver/cm1k_model.hpp"

#include <algorithm>
#include <stdexcept>

namespace cm1k {

namespace {
void require_levels(const ProfileFile& f, Real lowest, Real highest, const std::string& name) {
  if (f.z.front() > double(lowest) || f.z.back() < double(highest))
    throw std::runtime_error("cm1k: the heights of " + name + " do not cover the levels of the model, from zh = " + std::to_string(lowest) + " to " + std::to_string(highest) +
                             " m (there is no extrapolation)");
}
} // namespace

void TimeVaryingForcing::initialize(Model& m) {
  const auto& c = m.config();
  const auto zh = m.grid().zh.to_host(), zf = m.grid().zf.to_host();
  const int nk = c.nz;
  const double start = m.mtime(), end = c.end_time(start);
  // all columns of a file at the model's levels; column `at_w` at zf(2..nk), and 0 at the ground and the top
  auto on_grid = [&](const ProfileFile& f, int at_w) {
    std::vector<double> x;
    for (int n = 0; n < f.nt(); ++n)
      for (int q = 0; q < f.columns; ++q)
        for (int k = 1; k <= nk; ++k) x.push_back(q == at_w && k == 1 ? 0.0 : interpolate_height(f.z, f.profile(q, n), double(q == at_w ? zf(k) : zh(k))));
    return x;
  };
  if (c.ps_tv) require_times(c.ps_tv->t, start, end, "ps_tv.dat");
  if (c.lsforce_tv) {
    require_levels(*c.lsforce_tv, zh(1), zh(nk), "lsforce_tv.dat");
    require_times(c.lsforce_tv->t, start, end, "lsforce_tv.dat");
    m_forcing = on_grid(*c.lsforce_tv, 0);
    update_forcing(m, start);
  }
  if (c.radheat_tv) {
    require_levels(*c.radheat_tv, zh(1), zh(nk), "radheat_tv.dat");
    require_times(c.radheat_tv->t, start, end, "radheat_tv.dat");
    m_heating = on_grid(*c.radheat_tv, -1);
    update_heating(m, start);
  }
  if (c.lsnudge_tv) {
    require_levels(*c.lsnudge_tv, zh(1), zh(nk), "lsnudge_tv.dat");
    require_times(c.lsnudge_tv->t, start, end, "lsnudge_tv.dat");
    require_levels(*c.lsnudge_rate, zh(1), zh(nk), "lsnudge_tv_rate.dat");
    m_targets = on_grid(*c.lsnudge_tv, -1);
    const auto r = on_grid(*c.lsnudge_rate, -1);
    m_max_rate = 0;
    for (std::size_t q = 0; q < 4; ++q) {
      m_rate[q].assign(r.begin() + long(q)*nk, r.begin() + long(q + 1)*nk);
      m_max_rate = std::max(m_max_rate, *std::max_element(m_rate[q].begin(), m_rate[q].end()));
      m_tendency[q].assign(std::size_t(nk), 0.0_r);
      m_target[q].resize(std::size_t(nk));
    }
    update_targets(m, start);
    if (c.fix_top_subsidence == 2) {
      const double above = double(zh(nk))+(double(zf(nk + 1))-double(zf(nk)));   // where the start profile is taken with 1
      if (c.lsnudge_tv->z.back() < above) throw std::runtime_error("cm1k: fix_top_subsidence = 2 needs lsnudge_tv.dat up to " + std::to_string(above) + " m, one level above the top (without fix_top_subsidence in &cm1k, 2 is the default with do_lsnudge_tv and subsidence)");
      m_above.clear();
      for (int n = 0; n < c.lsnudge_tv->nt(); ++n)
        for (int q = 0; q < 4; ++q) m_above.push_back(interpolate_height(c.lsnudge_tv->z, c.lsnudge_tv->profile(q, n), above));
      update_above(m, start);
    }
  }
}

void TimeVaryingForcing::update_above(Model& m, double mtime) {
  if (m_above.empty()) return;
  const auto& c = m.config();
  const auto [n, a] = time_interval(c.lsnudge_tv->t, mtime, "lsnudge_tv.dat");
  const auto at = [&, n = std::size_t(n), a = a](std::size_t q) { return (1.0-a)*m_above[q + 4*n]+a*m_above[q + 4*(n + 1)]; };
  m.dyn().set_above(Real(at(0)), Real(at(1)), Real(at(2)-double(c.umove)), Real(at(3)-double(c.vmove)));
}

void TimeVaryingForcing::update_mass(Model& m) {
  const auto& s = m.config().ps_tv;
  if (!s) return;
  constexpr double tau = 600.0;          // s: much longer than the sound takes to the lid and back, much shorter than the changes of ps
  const double p = m.dyn().mean_surface_pressure();
  m.dyn().set_mass1(m.dyn().mass1()*(1.0+std::min(double(m.dt())/tau, 1.0)*(s->at(m.mtime(), "ps_tv.dat")/p-1.0)));
}

void TimeVaryingForcing::update_forcing(Model& m, double mtime) {
  const auto& c = m.config();
  if (!c.lsforce_tv) return;
  const int nk = c.nz;
  const auto [n, a] = time_interval(c.lsforce_tv->t, mtime, "lsforce_tv.dat");
  const double b = 1.0-a;                           // exactly the file's profile at a time of the file
  const double *p1 = m_forcing.data() + std::size_t(nk)*7*std::size_t(n), *p2 = p1 + std::size_t(nk)*7;
  const auto& f = m.forcing();
  const FArray1 columns[7] = {f.wprof, f.thfrc, f.qvfrc, f.ufrc, f.vfrc, f.ug, f.vg};
  for (int q = 0; q < 7; ++q) {
    const auto x = columns[q].to_host();
    for (int k = 1; k <= nk; ++k) x(k) = Real(b*p1[k - 1 + nk*q] + a*p2[k - 1 + nk*q]);
    if (q == 0) { x(1) = 0.0_r; x(nk + 1) = 0.0_r; }
    if (q >= 5) {
      for (int k = 1; k <= nk; ++k) x(k) = x(k)-(q == 5 ? c.umove : c.vmove);
      for (int k = x.lb(0); k < 1; ++k) x(k) = x(1);
      for (int k = nk + 1; k <= x.ub(0); ++k) x(k) = x(nk);
    }
    columns[q].deep_copy_from(x);
  }
}

void TimeVaryingForcing::update_heating(Model& m, double mtime) {
  if (m_heating.empty()) return;
  const int nk = m.config().nz;
  const auto [n, a] = time_interval(m.config().radheat_tv->t, mtime, "radheat_tv.dat");
  const double *p1 = m_heating.data() + std::size_t(nk)*std::size_t(n), *p2 = p1 + nk;
  const auto pi0 = m.grid().pi0.to_host();
  const auto x = m.forcing().thfrc.to_host();
  for (int k = 1; k <= nk; ++k) x(k) = Real(((1.0-a)*p1[k - 1] + a*p2[k - 1])/double(pi0(k)));   // from temperature to theta
  m.forcing().thfrc.deep_copy_from(x);
}

void TimeVaryingForcing::update_targets(const Model& m, double mtime) {
  const std::size_t nk = std::size_t(m.config().nz);
  const auto [n, a] = time_interval(m.config().lsnudge_tv->t, mtime, "lsnudge_tv.dat");
  const double b = 1.0-a;
  const double *p1 = m_targets.data() + nk*4*std::size_t(n), *p2 = p1 + nk*4;
  for (std::size_t q = 0; q < 4; ++q)
    for (std::size_t k = 0; k < nk; ++k) m_target[q][k] = Real(b*p1[k + nk*q] + a*p2[k + nk*q]);
}

void TimeVaryingForcing::prepare(Model& m) {
  update_forcing(m, m.mtime());
  update_heating(m, m.mtime());
  update_above(m, m.mtime());
  update_mass(m);
}

void TimeVaryingForcing::add_tendencies(Model& m) {
  const auto& c = m.config();
  if (!c.lsnudge_tv) return;
  // the tendency holds for the whole step: a larger rate would overshoot the target
  if (m_max_rate*double(m.dt()) > 1.0)
    throw std::runtime_error("cm1k: the largest nudging rate of lsnudge_tv_rate.dat times the time step (" + std::to_string(double(m.dt())) + " s) is above 1");
  update_targets(m, m.mtime());
  const auto& mean = m.dyn().means();
  const std::vector<Real>* now[4] = {&mean.th_host, &mean.qv_host, &mean.u_host, &mean.v_host};
  const int nk = c.nz, ni = m.grid().b.ni, nj = m.grid().b.nj, nqv = c.nqv;
  const Kokkos::View<Real*[4], Device> ten("nudging", std::size_t(nk));
  const auto h = Kokkos::create_mirror_view(ten);
  for (std::size_t q = 0; q < 4; ++q)
    for (std::size_t k = 0; k < std::size_t(nk); ++k) {
      double x = double((*now[q])[k]);
      if (q == 2) x = x+double(c.umove);
      if (q == 3) x = x+double(c.vmove);
      h(k, q) = m_tendency[q][k] = Real(-m_rate[q][k]*(x-double(m_target[q][k])));
    }
  Kokkos::deep_copy(ten, h);
  const auto uten1 = m.ten().uten1, vten1 = m.ten().vten1, thten1 = m.ten().thten1;
  const auto qten = m.ten().qten;
  Kokkos::parallel_for("nudging", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    if (j <= nj) uten1(i, j, k) = uten1(i, j, k)+ten(k - 1, 2);
    if (i <= ni) vten1(i, j, k) = vten1(i, j, k)+ten(k - 1, 3);
    if (i <= ni && j <= nj) {
      thten1(i, j, k) = thten1(i, j, k)+ten(k - 1, 0);
      qten(i, j, k, nqv) = qten(i, j, k, nqv)+ten(k - 1, 1);
    }
  });
}

} // namespace cm1k
