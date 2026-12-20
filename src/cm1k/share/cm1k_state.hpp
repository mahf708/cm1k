#ifndef CM1K_STATE_HPP
#define CM1K_STATE_HPP

// Data owned by the model and shared by its components. See docs/STATE.md for
// the layout, units, halo state and time level of each field.

#include "cm1k_config.hpp"

#include <map>
#include <set>
#include <stdexcept>
#include <string>

namespace cm1k {

// Grid and base state. Without terrain every metric and base-state array of
// CM1 depends on k only, so they are columns here: mh(i,j,k) in the Fortran is
// mh(k). dx and dy are uniform (uh = vh = uf = vf = 1).
struct Grid {
  Bounds b;
  Real dx = 0, dy = 0, dz = 0, rdx = 0, rdy = 0, rdz = 0;

  // heights and metrics: zh mh rmh c1 c2 (kb:ke), zf mf rmf (kb:ke+1)
  FArray1 zh, mh, rmh, c1, c2, zf, mf, rmf;
  // 2nd-order extrapolation weights to the lowest and highest w level (param.F)
  Real cgs1 = 0, cgs2 = 0, cgs3 = 0, cgt1 = 0, cgt2 = 0, cgt3 = 0;

  // base state (kb:ke)
  FArray1 pi0, th0, rho0, prs0, thv0, rth0, qv0, qc0, qi0, rr0, rf0, rrf0, u0, v0;
  // Rayleigh damping shapes: tauh taus (kb:ke), tauf (kb:ke+1)
  FArray1 tauh, taus, tauf;

  void allocate(const Bounds& b);
  void set_spacing(Real dx, Real dy, Real dz);
  void set_extrapolation_weights();   // from zh, zf
};

// Large-scale forcing columns (kb:ke), set by the case.
struct Forcing {
  FArray1 wprof;                      // subsidence at w levels
  FArray1 ufrc, vfrc, thfrc, qvfrc;   // tendencies
  FArray1 ug, vg;                     // geostrophic wind
  void allocate(const Bounds& b);
};

struct State {
  // Time level n ("a" arrays) and the arrays being advanced ("3d").
  FArray3 ua, va, wa, ppi, tha, tkea;
  FArray4 qa;
  FArray3 u3d, v3d, w3d, pp3d, th3d, tke3d;
  FArray4 q3d;
  FArray3 rho, prs;                   // full density and pressure
  FArray3 rr, rf;                     // 1/rho at s levels, rho at w levels
  FArray3 ppx;                        // pp3d plus the divergence-damping term
  // Microphysics (diabatic) tendencies of the previous step, which solve2
  // applies during the RK steps and then removes before the microphysics.
  FArray3 qpten, qtten, qvten, qcten;

  void allocate(const Config& c, const Bounds& b);
};

// Tendencies that are constant over the RK steps (solve1.F). Processes add to
// them in Process::add_tendencies.
struct Tendencies {
  FArray3 uten1, vten1, wten1, thten1, ppten, tketen;
  FArray4 qten;
  void allocate(const Config& c, const Bounds& b);
};

// One species of a 4-d array as a 3-d array with the same bounds (shares the
// data; the 4-d array must outlive it).
inline FArray3 species(const FArray4& q, int n) { return q.slice(n); }

// Fields by their Fortran name, for I/O, restarts and tests. Species are
// registered one by one, e.g. "qa_qv".
struct FieldRegistry {
  struct Entry { FArray3 a; Stagger stag = Stagger::C; };
  std::map<std::string, Entry> f3;
  std::map<std::string, FArray2> f2;
  std::map<std::string, FArray1> f1;
  void add(const std::string& n, const FArray3& a, Stagger s = Stagger::C) { check(f3.emplace(n, Entry{a, s}).second, n); }
  void add(const std::string& n, const FArray2& a) { check(f2.emplace(n, a).second, n); }
  void add(const std::string& n, const FArray1& a) { check(f1.emplace(n, a).second, n); }
  std::set<std::string> names() const {
    std::set<std::string> s;
    for (const auto& x : f1) s.insert(x.first);
    for (const auto& x : f2) s.insert(x.first);
    for (const auto& x : f3) s.insert(x.first);
    return s;
  }
private:
  static void check(bool added, const std::string& n) {
    if (!added) throw std::runtime_error("cm1k: field '" + n + "' registered twice");
  }
};

} // namespace cm1k

#endif
