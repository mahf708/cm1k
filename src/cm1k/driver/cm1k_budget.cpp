#include "driver/cm1k_budget.hpp"

#include "driver/cm1k_model.hpp"
#include "io/cm1k_output.hpp"
#include "io/cm1k_output_impl.hpp"

#include <algorithm>

namespace cm1k {

namespace {
const char* const kTerm[Budget::NTerm] = {"damp", "rad", "sgs", "frc", "other", "dyn", "mp"};
const char* const kTermText[Budget::NTerm] = {"Rayleigh damping", "radiation", "sub-grid scheme with the surface fluxes", "large-scale forcing and nudging", "other processes",
                                              "dynamics: advection, divergence, pressure, subsidence, mass correction", "microphysics"};
} // namespace

void Budget::initialize(Model& m) {
  m_nk = m.config().nz;
  const std::size_t n = std::size_t(m_nk)*NQuantity;
  m_step.assign(n*NTerm, 0.0);
  m_mean.assign(n*NTerm, 0.0);
  m_total = {};
  m_rain = m_rain_energy = m_interval = 0;
  m_valid = false;
  const char* names[3] = {"budget_part1", "budget_part2", "budget_part3"};
  for (int p = 0; p < 3; ++p) {
    if (!m_part[p].is_allocated()) {
      m_part[p] = FArray1(names[p], {1}, {int(n*NTerm)});
      m.fields().add(names[p], m_part[p]);
    }
    m_part[p].fill(0.0_r);
  }
  m_unpack = m.restoring();
}

void Budget::pack() {
  auto a = m_part[0].to_host(), b = m_part[1].to_host(), c = m_part[2].to_host();
  for (std::size_t i = 0; i < m_mean.size(); ++i) {
    const int n = int(i) + 1;
    double x = m_mean[i];
    a(n) = Real(x); x -= double(a(n));
    b(n) = Real(x); x -= double(b(n));
    c(n) = Real(x);
  }
  m_part[0].deep_copy_from(a); m_part[1].deep_copy_from(b); m_part[2].deep_copy_from(c);
}
void Budget::unpack() {
  if (!m_unpack) return;
  m_unpack = false;
  if (!(m_interval > 0)) return;                 // also after a state dump, which does not hold the interval and the totals
  const auto a = m_part[0].to_host(), b = m_part[1].to_host(), c = m_part[2].to_host();
  for (std::size_t i = 0; i < m_mean.size(); ++i) m_mean[i] = (double(c(int(i) + 1)) + double(b(int(i) + 1))) + double(a(int(i) + 1));
}

void Budget::restart_fields(RestartFields& r) {
  if (!m_unpack) pack();
  for (const auto& p : m_part) r.optional_carry(p.label());
  for (int t = 0; t < NTerm; ++t)
    for (int q = 0; q < 2; ++q) r.optional_scalar(std::string(kTerm[t]) + (q ? "_energy" : "_water"), &m_total[std::size_t(t)][std::size_t(q)]);
  r.optional_scalar("rain_water", &m_rain);
  r.optional_scalar("rain_energy", &m_rain_energy);
  r.optional_scalar("interval", &m_interval);
}

// Sums over this rank's part of each level: of the state, or of the tendencies
// that have been added up to now. Water and energy (as statpack.F defines them)
// are per m2 of ground.
void Budget::sum_levels(Model& m, bool of_tendencies, std::vector<double>& out) const {
  const auto& c = m.config();
  const auto& g = m.grid();
  const auto& s = m.state();
  const Constants K = m.constants();
  const int nk = c.nz, nqv = c.nqv;
  const int l1 = c.nql1 > 0 ? c.nql1 : 1, l2 = c.nql1 > 0 ? c.nql2 : 0, i1 = c.nqs1 > 0 ? c.nqs1 : 1, i2 = c.nqs1 > 0 ? c.nqs2 : 0;
  const auto rho = s.rho, th = s.th3d, pp = s.pp3d, u = s.u3d, v = s.v3d, w = s.w3d;
  const auto q3d = s.q3d;
  const auto th0 = g.th0, pi0 = g.pi0, rmh = g.rmh, zh = g.zh;
  const double dz = c.dz, cv = K.cv, cvv = K.cvv, cpl = K.cpl, cpi = K.cpi, lv1 = K.lv1, ls1 = K.ls1, rddcv = K.rddcv, rd = K.rd, rv = K.rv, grav = K.g;
  std::vector<SumsOf<NQuantity>> r;
  if (!of_tendencies) {
    r = local_level_sums<NQuantity>(m.decomp(), 1, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) {
      double ql = 0, qi = 0;
      for (int n = l1; n <= l2; ++n) ql += q3d(i, j, k, n);
      for (int n = i1; n <= i2; ++n) qi += q3d(i, j, k, n);
      const double q = q3d(i, j, k, nqv), qt = q+ql+qi, mass = double(rho(i, j, k))*double(rmh(k))*dz;
      const double T = (double(th0(k))+double(th(i, j, k)))*(double(pi0(k))+double(pp(i, j, k)));
      auto sq = [](double x) { return x*x; };
      const double ek = 0.25*(sq(u(i, j, k))+sq(u(i + 1, j, k))+sq(v(i, j, k))+sq(v(i, j + 1, k))+sq(w(i, j, k))+sq(w(i, j, k + 1)));
      t[Theta] += th(i, j, k); t[Qv] += q; t[U] += u(i, j, k); t[V] += v(i, j, k);
      t[Water] += mass*qt;
      t[Energy] += mass*((1.0+qt)*(ek+grav*double(zh(k)))+(cv+cvv*q)*T+ql*(cpl*T-lv1)+qi*(cpi*T-ls1));
    });
  } else {
    // a change of theta and qv at constant density changes the temperature
    // through the Exner function too: pi = (rho theta (rd + rv qv)/p00)**(rd/cv)
    const auto tt = m.ten().thten1, ut = m.ten().uten1, vt = m.ten().vten1, wt = m.ten().wten1;
    const auto qten = m.ten().qten;
    r = local_level_sums<NQuantity>(m.decomp(), 1, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) {
      double ql = 0, qi = 0, dql = 0, dqi = 0;
      for (int n = l1; n <= l2; ++n) { ql += q3d(i, j, k, n); dql += qten(i, j, k, n); }
      for (int n = i1; n <= i2; ++n) { qi += q3d(i, j, k, n); dqi += qten(i, j, k, n); }
      const double q = q3d(i, j, k, nqv), dq = qten(i, j, k, nqv), dqt = dq+dql+dqi, mass = double(rho(i, j, k))*double(rmh(k))*dz;
      const double theta = double(th0(k))+double(th(i, j, k)), T = theta*(double(pi0(k))+double(pp(i, j, k))), dth = tt(i, j, k);
      const double dT = T*(dth/theta+rddcv*(dth/theta+rv*dq/(rd+rv*q)));
      const double du = 0.5*(double(u(i, j, k))*ut(i, j, k)+double(u(i + 1, j, k))*ut(i + 1, j, k)), dv = 0.5*(double(v(i, j, k))*vt(i, j, k)+double(v(i, j + 1, k))*vt(i, j + 1, k));
      const double dw = 0.5*(double(w(i, j, k))*wt(i, j, k)+double(w(i, j, k + 1))*wt(i, j, k + 1));
      auto sq = [](double x) { return x*x; };
      const double ek = 0.25*(sq(u(i, j, k))+sq(u(i + 1, j, k))+sq(v(i, j, k))+sq(v(i, j + 1, k))+sq(w(i, j, k))+sq(w(i, j, k + 1)));
      t[Theta] += dth; t[Qv] += dq; t[U] += ut(i, j, k); t[V] += vt(i, j, k);
      t[Water] += mass*dqt;
      t[Energy] += mass*((1.0+q+ql+qi)*(du+dv+dw)+dqt*(ek+grav*double(zh(k)))+(cv+cvv*q+cpl*ql+cpi*qi)*dT+cvv*T*dq+dql*(cpl*T-lv1)+dqi*(cpi*T-ls1));
    });
  }
  out.resize(std::size_t(nk)*NQuantity);
  for (std::size_t k = 0; k < r.size(); ++k) std::copy(r[k].v, r[k].v + NQuantity, out.begin() + std::ptrdiff_t(k*NQuantity));
}

// Rain of this step, this rank: kg/m2/s, and its energy as liquid water of the
// lowest level's temperature
std::array<double, 2> Budget::sum_rain(Model& m) const {
  const auto& f2 = m.fields().f2;
  if (!f2.count("prate")) return {0.0, 0.0};
  const auto prate = f2.at("prate");
  const auto th = m.state().th3d, pp = m.state().pp3d;
  const auto th0 = m.grid().th0, pi0 = m.grid().pi0;
  const double cpl = m.constants().cpl, lv1 = m.constants().lv1;
  SumsOf<2> s;
  Kokkos::parallel_reduce("budget_rain", box2(1, m.grid().b.ni, 1, m.grid().b.nj), KOKKOS_LAMBDA(int i, int j, SumsOf<2>& t) {
    const double T = (double(th0(1))+double(th(i, j, 1)))*(double(pi0(1))+double(pp(i, j, 1))), p = prate(i, j);
    t.v[0] += p; t.v[1] += p*(cpl*T-lv1);
  }, Kokkos::Sum<SumsOf<2>>(s));
  return {s.v[0], s.v[1]};
}

void Budget::begin(Model& m) {
  unpack();
  if (!m_valid) sum_levels(m, false, m_state);
  m_valid = true;
  m_tend.assign(std::size_t(m_nk)*NQuantity, 0.0);
  std::fill(m_step.begin(), m_step.end(), 0.0);
}

void Budget::tendencies(Model& m, const std::string& process) {
  const Term t = process.empty() ? Damp : process == "rrtmg" || process == "simple_radiation" ? Rad : process == "tke_turbulence" || process == "smagorinsky" ? Sgs : process == "large_scale_forcing" || process == "time_varying_forcing" || process == "large_scale_nudging" ? Frc : Other;
  sum_levels(m, true, m_tend_next);
  for (int k = 0; k < m_nk; ++k)
    for (int q = 0; q < NQuantity; ++q) {
      const std::size_t n = std::size_t(k)*NQuantity + std::size_t(q);
      step(t, k, q) += (m_tend_next[n] - m_tend[n])*double(m.dt());
    }
  std::swap(m_tend, m_tend_next);
}

void Budget::state(Model& m, Term after) {
  sum_levels(m, false, m_next);
  for (int k = 0; k < m_nk; ++k)
    for (int q = 0; q < NQuantity; ++q) {
      const std::size_t n = std::size_t(k)*NQuantity + std::size_t(q);
      double change = m_next[n] - m_state[n];
      if (after == Dyn) change -= m_tend[n]*double(m.dt());     // m_tend: all tendencies of this step
      step(after, k, q) += change;
    }
  std::swap(m_state, m_next);
}

void Budget::end(Model& m) {
  const auto r = sum_rain(m);
  const std::size_t n = m_step.size();
  m_step.push_back(r[0]); m_step.push_back(r[1]);
  sum_over_ranks(m.decomp(), m_step.data(), int(m_step.size()));
  const double points = double(m.config().nx)*m.config().ny, dt = m.dt();
  m_rain += m_step[n]/points*dt;
  m_rain_energy += m_step[n + 1]/points*dt;
  m_step.resize(n);
  for (std::size_t i = 0; i < n; ++i) m_mean[i] += m_step[i]/points;
  for (int t = 0; t < NTerm; ++t)
    for (int k = 0; k < m_nk; ++k)
      for (int q = 0; q < 2; ++q) m_total[std::size_t(t)][std::size_t(q)] += step(Term(t), k, Water + q)/points;
  m_interval += dt;
}

std::vector<Series> Budget::profiles(const Model& m, bool keep) {
  unpack();
  SeriesList out;
  const struct { const char *prefix, *what, *units; Quantity q; } quantity[] = {{"thb_", "theta", "K/s", Theta}, {"qvb_", "qv", "kg/kg/s", Qv}, {"ub_", "u", "m/s^2", U}, {"vb_", "v", "m/s^2", V}};
  const bool forced = m.config().lspgrad != 0;
  for (const auto& x : quantity) {
    std::vector<double> sum(std::size_t(m_nk), m_interval > 0 ? 0.0 : double(missing_value));
    const bool wind = x.q == U || x.q == V;
    for (int t = 0; t < NTerm; ++t) {
      std::vector<double> v;
      for (int k = 0; k < m_nk; ++k) {
        v.push_back(m_interval > 0 ? mean(Term(t), k, x.q)/m_interval : double(missing_value));
        if (m_interval > 0) sum[std::size_t(k)] += v.back();
      }
      const std::string text = t == Damp && wind && forced ? "Rayleigh damping and geostrophic forcing" : kTermText[t];
      out.push_back({x.prefix + std::string(kTerm[t]), std::string(x.what) + " budget, mean since the last output: " + text, x.units, Series::AtS, std::move(v), ""});
    }
    out.push_back({x.prefix + std::string("tot"), std::string(x.what) + " budget, mean since the last output: sum of all terms = change of the mean", x.units, Series::AtS, std::move(sum), ""});
  }
  if (!keep) { std::fill(m_mean.begin(), m_mean.end(), 0.0); m_interval = 0; }
  return out;
}

std::vector<Series> Budget::totals(const Model&) const {
  SeriesList out;
  const struct { const char *prefix, *what, *units; } x[2] = {{"wat_", "water", "kg/m^2"}, {"ene_", "energy", "J/m^2"}};
  for (int q = 0; q < 2; ++q) {
    double sum = 0;
    auto add = [&](const std::string& n, const std::string& l, double v) { out.push_back({x[q].prefix + n, l, x[q].units, Series::Scalar, {v}, ""}); };
    for (int t = 0; t < NTerm; ++t) {
      const double v = m_total[std::size_t(t)][std::size_t(q)];
      sum += v;
      add(kTerm[t], std::string("domain-mean ") + x[q].what + " brought since the start by " + kTermText[t], v);
    }
    add("tot", std::string("domain-mean ") + x[q].what + ": change since the start", sum);
    add("rain", q ? "energy that the surface precipitation took along, as liquid water" : "surface precipitation since the start", q ? m_rain_energy : m_rain);
  }
  return out;
}

} // namespace cm1k
