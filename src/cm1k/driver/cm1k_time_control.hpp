#ifndef CM1K_TIME_CONTROL_HPP
#define CM1K_TIME_CONTROL_HPP

#include "share/cm1k_config.hpp"

#include <array>
#include <vector>

namespace cm1k {

// The length of each step and the times of output, as in cm1.F and misclibs.F
// (getnewdt, dtsmall).
//
// With adapt_dt = 1 the step follows the Courant number (target 1) and the
// diffusion limit, grows by at most 10% at a time, stays below 2 dtl, and is
// shortened to land on each output time. So tapfrq, rstfrq, statfrq, diagfrq
// and hifrqfrq change the solution, whether or not this run writes that kind of output.
class TimeControl {
public:
  enum Event { Tape, Restart, Stat, Diag, Hifrq };

  explicit TimeControl(const Config& c);

  // Run from t = 0. cfl: Courant number of the initial state for dtl.
  void start(double cfl);
  // Run from a later time. `saved`: pack() of the earlier run, or empty; then
  // the output times are the next multiples of the intervals, and adapt_dt = 1
  // throws. An interval that has changed starts from its next multiple.
  void restart(double mtime, const std::vector<double>& saved);
  std::vector<double> pack() const;

  // Before a step: which events fall on its end.
  void begin_step(double mtime);
  // After a step and its physics, with the step's Courant number and diffusion
  // stability number (both for the old dt; ignored if adapt_dt = 0).
  void end_step(double mtime, double cfl, double ks);

  bool adaptive() const { return m_adapt; }
  Real dt() const { return m_dt; }            // of the next step
  double dbldt() const { return m_dbldt; }    // the same before rounding; advances the clock
  int nsound() const { return m_nsound; }
  bool due(Event e) const { return m_alarm[e].fired; }   // at the end of the last step
  double last_dt() const { return m_last_dt; }           // of the last step; before the first step dbldt()
  double last_cfl() const { return m_last_cfl; }         // end_step's argument
  // averages since the last statistics, as CM1 writes them (dt, cflmax)
  double mean_dt() const { return m_count > 0 ? m_sum_dt / m_count : m_dbldt; }
  double mean_cfl() const { return m_count > 0 ? m_sum_cfl / m_count : m_last_cfl; }

private:
  struct Alarm { double every = 0, next = 0; bool fired = false; };
  void new_dt(double mtime, Real cfl, Real ks, bool first);
  void set_next(Alarm& a, double mtime) const;

  bool m_adapt, m_limit_k;
  Real m_dtl, m_dx, m_dy, m_dz, m_k0;   // m_dz: 0 unless it limits the acoustic steps (psolver = 2)
  Real m_dt;
  double m_dbldt, m_last_dt = 0;
  int m_nsound = 0;
  std::array<Alarm, 5> m_alarm;
  bool m_reset = true;                        // statistics were written: start new averages
  double m_count = 0, m_sum_dt = 0, m_sum_cfl = 0, m_last_cfl = 0;
};

} // namespace cm1k

#endif
