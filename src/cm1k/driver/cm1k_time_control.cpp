#include "driver/cm1k_time_control.hpp"

#include "dynamics/cm1k_sound.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cm1k {

TimeControl::TimeControl(const Config& c)
  : m_adapt(c.adapt_dt == 1), m_limit_k(c.cm1setup >= 1), m_dtl(c.dtl), m_dx(c.dx), m_dy(c.dy),
    m_dz(c.psolver == 2 ? c.dz : 0.0_r),
    m_k0(std::max(c.viscosity, c.viscosity/c.pr_num)), m_dt(c.dtl), m_dbldt(double(c.dtl)), m_last_dt(m_dbldt)
{
  if (!m_adapt) m_nsound = acoustic_steps(m_dx, m_dy, m_dbldt, nullptr, m_dz);   // adaptive: start() or restart() finds it
  const double every[5] = {c.tapfrq, c.rstfrq, c.statfrq, c.diagfrq, c.hifrqfrq};
  for (int n = 0; n < 5; ++n) m_alarm[n].every = std::max(0.0, every[n]);
}

void TimeControl::set_next(Alarm& a, double mtime) const {
  a.next = a.every > 0 ? (std::floor((mtime + 0.1*m_dbldt)/a.every) + 1.0)*a.every : 0.0;
}

void TimeControl::start(double cfl) {
  for (auto& a : m_alarm) { a.next = a.every; a.fired = a.every > 0; }
  m_alarm[Restart].fired = false;
  m_count = m_sum_dt = m_sum_cfl = 0;
  m_last_cfl = cfl;
  m_reset = true;
  m_dt = m_dtl;
  m_dbldt = double(m_dt);
  if (m_adapt) {
    // calcksquick before the sub-grid scheme has run: cm1.F sets kmh = kmv =
    // viscosity and khh = viscosity/pr_num
    const Real rdx = 1.0_r/m_dx, rdy = 1.0_r/m_dy;
    const Real a = m_k0*(m_dt*rdx*rdx), b = m_k0*(m_dt*rdy*rdy);
    new_dt(0.0, Real(cfl), std::sqrt(a*a+b*b), true);
  } else {
    m_nsound = acoustic_steps(m_dx, m_dy, m_dbldt, nullptr, m_dz);
  }
  m_last_dt = m_dbldt;
}

// order of pack(): dbldt, count, sum_dt, sum_cfl, reset, every and next of the first four alarms, then the
// length and Courant number of the last step (files of before 20 Dec 2026 end without them), then the fifth alarm if in use
std::vector<double> TimeControl::pack() const {
  std::vector<double> v{m_dbldt, m_count, m_sum_dt, m_sum_cfl, m_reset ? 1.0 : 0.0};
  for (int n = 0; n < 4; ++n) { v.push_back(m_alarm[n].every); v.push_back(m_alarm[n].next); }
  v.push_back(m_last_dt); v.push_back(m_last_cfl);
  if (const auto& a = m_alarm[Hifrq]; a.every > 0) { v.push_back(a.every); v.push_back(a.next); }
  return v;
}

void TimeControl::restart(double mtime, const std::vector<double>& v) {
  for (auto& a : m_alarm) a.fired = false;
  if (v.empty()) {
    if (m_adapt) throw std::runtime_error("cm1k: with adapt_dt = 1 a run can only continue from a state that cm1k wrote (it holds the time step)");
    for (auto& a : m_alarm) set_next(a, mtime);
    return;
  }
  if (v.size() != 13 && v.size() != 15 && v.size() != 17) throw std::runtime_error("cm1k: the saved time step data have the wrong length");
  if (m_adapt) {
    m_dbldt = v[0];
    m_dt = Real(m_dbldt);
    double same = m_dbldt;   // already shortened, so any further change is rounding
    m_nsound = acoustic_steps(m_dx, m_dy, m_dbldt, &same, m_dz);
  }
  m_last_dt = m_dbldt;
  if (v.size() >= 15) { m_last_dt = v[13]; m_last_cfl = v[14]; }
  m_count = v[1]; m_sum_dt = v[2]; m_sum_cfl = v[3]; m_reset = v[4] != 0;
  for (int n = 0; n < 5; ++n) {
    auto& a = m_alarm[n];
    const size_t at = n < 4 ? size_t(5 + 2*n) : 15;
    if (v.size() > at + 1 && a.every == v[at] && a.every > 0) a.next = v[at + 1];
    else set_next(a, mtime);
  }
}

void TimeControl::begin_step(double mtime) {
  if (m_reset) { m_count = m_sum_dt = m_sum_cfl = 0; m_reset = false; }
  for (auto& a : m_alarm) a.fired = a.every > 0 && (mtime+m_dbldt) >= (a.next-0.1*m_dbldt);
}

void TimeControl::end_step(double mtime, double cfl, double ks) {
  m_last_dt = m_dbldt;
  if (m_adapt) {
    m_last_cfl = cfl;
    new_dt(mtime, Real(cfl), Real(ks), false);
  }
  for (auto& a : m_alarm)
    if (a.fired) do a.next += a.every; while (!(a.next > mtime));
  m_reset = m_alarm[Stat].fired;
}

// misclibs.F, getnewdt. Real and double are mixed as there. All ranks have the
// same numbers, so all get the same result.
void TimeControl::new_dt(double mtime, Real cflmax, Real ksmax, bool first) {
  constexpr Real cfl_limit = 1.00_r, max_change = 0.10_r, ks_limit = 0.18_r/2.0_r;
  const Real dtlast = m_dt;
  cflmax = std::max(cflmax, 1.0e-10_r);
  if (cflmax > cfl_limit) m_dbldt = m_dbldt*double(cfl_limit/cflmax);
  else m_dbldt = m_dbldt*double(std::min(1.0_r+max_change, cfl_limit/cflmax));
  if (m_limit_k && (double(ksmax)*m_dbldt/double(m_dt)) > double(ks_limit))
    m_dbldt = std::min(m_dbldt, double(m_dt*ks_limit/std::max(1.0e-10_r, ksmax)));
  m_dbldt = std::min(m_dbldt, double(2.0_r*m_dtl));
  if (!first)
    for (const Event e : {Tape, Restart, Stat, Diag, Hifrq}) {   // in this order: each sees the last one's result
      const Alarm& a = m_alarm[e];
      if (!(a.next > 0.0)) continue;
      double tout = a.fired ? (a.next-mtime)+a.every : a.next-mtime;
      while (!(tout > 0.0)) tout += a.every;   // the step passed several output times
      if (tout > (2.00001*m_dbldt) && tout <= (3.0*m_dbldt)) m_dbldt = tout/3.0;
      else if (tout > (1.00001*m_dbldt) && tout <= (2.0*m_dbldt)) m_dbldt = tout/2.0;
      else if (tout <= m_dbldt) m_dbldt = tout;
    }
  if (!(m_dbldt > 0.0)) throw std::runtime_error("cm1k: the adaptive time step is not positive");
  m_nsound = acoustic_steps(m_dx, m_dy, m_dbldt, &m_dbldt, m_dz);
  m_dt = Real(m_dbldt);
  const Real tem = m_dt/dtlast;
  m_count += 1;
  m_sum_dt += m_dbldt;
  m_sum_cfl += double(cflmax*tem);
}

} // namespace cm1k
