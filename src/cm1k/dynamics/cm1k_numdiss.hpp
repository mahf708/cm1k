#ifndef CM1K_NUMDISS_HPP
#define CM1K_NUMDISS_HPP

#include "driver/cm1k_process.hpp"
#include "dynamics/cm1k_transport.hpp"
#include "share/cm1k_comm.hpp"
#include "share/cm1k_math.hpp"
#include "share/cm1k_saturation.hpp"

namespace cm1k {

// Dissipation rates of kinetic energy and of the variances and the covariance of theta_l and q_t: 4 of the linear and 4
// of the nonlinear part of the advection scheme's numerical dissipation, 3 of the sub-grid scheme.
struct DissipationRates {
  enum { Eps, Thl, Qt, ThlQt };
  FArray3 lin[4], nonlin[4], sgs[3];      // sgs[n - 1] for n = Thl, Qt, ThlQt
};

// Structure parameters at a point (numdiss_cn2), from the rates and the state at the end of the step.
struct OpticalTurbulence {
  struct Name { const char *name, *long_name, *units; };
  static const Name names[10];
  enum { Ct2, Cq2, Ctq, Cn2Vis, Cn2Rf, Cn2VisSgs, Cn2RfSgs, Ct2Sgs, Cq2Sgs, CtqSgs, N };

  DissipationRates r;
  FArray3 dissten, tha, ppi, prs, qv, qc;
  FArray1 th0, pi0;
  Real xlv, cp, eps;
  int nk;
  bool moist, cloud;

  // mean of the nonlinear part over 3 x 3 x 3 points, along x, then y, then z
  KOKKOS_INLINE_FUNCTION Real smooth(const FArray3& a, int i, int j, int k) const {
    Real sum = 0.0_r;
    int n = 0;
    for (int kk = Kokkos::max(1, k - 1); kk <= Kokkos::min(nk, k + 1); ++kk, ++n) {
      const auto row = [&](int jj) { return (a(i - 1, jj, kk)+a(i, jj, kk)+a(i + 1, jj, kk))/3.0_r; };
      sum = sum+(row(j - 1)+row(j)+row(j + 1))/3.0_r;
    }
    return sum/Real(n);
  }
  struct Triple { Real t2, q2, tq; };
  KOKKOS_INLINE_FUNCTION static Triple parameters(Real eps_total, Real thl, Real qt, Real thlqt) {
    using Kokkos::fmax;
    const Real lim = Kokkos::sqrt( fmax(0.0_r, thl)*fmax(0.0_r, qt) );
    const Real cov = fmax(-lim, Kokkos::fmin(lim, thlqt));
    const Real fac = eps_total > 1.0e-12_r ? 1.6_r/pow_pos(eps_total, 1.0_r/3.0_r) : 0.0_r;
    return {fac*thl, fac*qt, fac*cov};
  }
  KOKKOS_INLINE_FUNCTION Real sgs_eps(int i, int j, int k) const {
    return k == 1 ? dissten(i, j, 2) : 0.5_r*(dissten(i, j, k)+dissten(i, j, k + 1));   // not computed at the surface
  }
  KOKKOS_INLINE_FUNCTION Triple total(int i, int j, int k) const {
    using D = DissipationRates;
    const auto num = [&](int n) { return r.lin[n](i, j, k)+smooth(r.nonlin[n], i, j, k); };
    return parameters(sgs_eps(i, j, k)+Kokkos::fmax(0.0_r, num(D::Eps)), r.sgs[0](i, j, k)+Kokkos::fmax(0.0_r, num(D::Thl)),
                      r.sgs[1](i, j, k)+Kokkos::fmax(0.0_r, num(D::Qt)), r.sgs[2](i, j, k)+num(D::ThlQt));
  }
  KOKKOS_INLINE_FUNCTION Triple subgrid(int i, int j, int k) const {
    return parameters(sgs_eps(i, j, k), r.sgs[0](i, j, k), r.sgs[1](i, j, k), r.sgs[2](i, j, k));
  }
  // derivatives of the refractive index with respect to theta_l and q_t (mixing ratio): visible light, radio waves
  struct Index { Real av, bv, ar, br; };
  KOKKOS_INLINE_FUNCTION Index index(int i, int j, int k) const {
    constexpr Real m1vis = 78.977_r, m2vis = 66.747_r;
    const Real pix = pi0(k)+ppi(i, j, k), tk = (th0(k)+tha(i, j, k))*pix, px = 0.01_r*prs(i, j, k);
    const Real q = moist ? qv(i, j, k) : 0.0_r, qcld = cloud ? qc(i, j, k) : 0.0_r;
    const Real qsp = q/(1.0_r+q), gaml = 1.0_r+0.61_r*qsp;
    const auto sq = [](Real x) { return x*x; };
    const Real dntv = -1.0e-6_r*( m1vis*px/(tk*tk) + (m2vis-m1vis)*qsp*px/(0.62197_r*tk*tk*gaml) );
    const Real dnqv =  1.0e-6_r*(m2vis-m1vis)*px/(0.62197_r*tk*gaml*gaml)/sq(1.0_r+q);
    const Real dntr = -1.0e-6_r*( 77.6_r*px/(tk*tk) + 2.0_r*3.73e5_r*qsp*px/((0.622_r+0.378_r*qsp)*tk*tk*tk) );
    const Real dnqr =  1.0e-6_r*3.73e5_r*px*0.622_r/( sq(0.622_r+0.378_r*qsp)*tk*tk )/sq(1.0_r+q);
    const Real qs = rslf(prs(i, j, k), tk, eps);
    if (!(moist && qcld >= Kokkos::fmin(1.0e-5_r, 0.01_r*qs))) return {dntv*pix, dnqv, dntr*pix, dnqr};
    // in cloud, saturation ties the fluctuations of T and q_v to each other
    const Real gam = qs*(1.0_r+qs/eps)*17.67_r*243.5_r/sq(tk-29.65_r);
    const Real den = 1.0_r+(xlv/cp)*gam;
    return {(dntv+dnqv*gam)*pix/den, (dntv+dnqv*gam)*(xlv/cp)/den, (dntr+dnqr*gam)*pix/den, (dntr+dnqr*gam)*(xlv/cp)/den};
  }
  KOKKOS_INLINE_FUNCTION static Real cn2(Real a, Real b, const Triple& c) {
    return Kokkos::fmax(0.0_r, a*a*c.t2+2.0_r*a*b*c.tq+b*b*c.q2);
  }
  // all of them, added to sum[0..N-1]
  KOKKOS_INLINE_FUNCTION void add_to(int i, int j, int k, double* sum) const {
    const Triple c = total(i, j, k), s = subgrid(i, j, k);
    const Index n = index(i, j, k);
    const Real x[N] = {c.t2, c.q2, c.tq, cn2(n.av, n.bv, c), cn2(n.ar, n.br, c), cn2(n.av, n.bv, s), cn2(n.ar, n.br, s), s.t2, s.q2, s.tq};
    for (int m = 0; m < N; ++m) sum[m] += x[m];
  }
  KOKKOS_INLINE_FUNCTION Real operator()(int i, int j, int k, int which) const {
    const bool sub = which >= Cn2VisSgs;
    const Triple c = sub ? subgrid(i, j, k) : total(i, j, k);
    switch (which) {
      case Ct2: case Ct2Sgs: return c.t2;
      case Cq2: case Cq2Sgs: return c.q2;
      case Ctq: case CtqSgs: return c.tq;
      default: break;
    }
    const Index n = index(i, j, k);
    return which == Cn2Vis || which == Cn2VisSgs ? cn2(n.av, n.bv, c) : cn2(n.ar, n.br, c);
  }
};

// Numerical and sub-grid dissipation rates and the optical-turbulence structure parameters made from them
// (cm1-ucla numdiss.F, whose header has the method; output_cn2). Diagnostic: it changes no model field, and works only in
// steps that end at an output time of the 3-d files, the profiles or the hf files. The rates are those of the last RK
// stage and cannot be had from a restart file without a time step.
//
// The Fortran catches the fluxes in the advection routines; here they are computed once more at each point, as the
// advection does (transport::ScalarTransport, VelocityTransport). Left out: output_numdiss, its check profiles included.
class NumDiss : public Process {
public:
  std::string name() const override { return "numdiss"; }
  std::string role() const override { return "output"; }
  void initialize(Model& m) override;
  void add_tendencies(Model& m) override;      // the sub-grid part, from the state and the diffusivities at the start of the step

  bool active() const { return m_active; }     // in this step
  // For Advection, in the last RK stage, before it changes the fields
  void velocities(const transport::VelocityTransport& a, const State& s);
  void theta(const transport::ScalarTransport& a, double weps, const FArray1& thoff, const State& s, const DynScratch& w);
  // one of vapour, cloud water and cloud ice, others are ignored. w2, w3 and w4 of `w` hold the masses of the
  // positive-definite limiter, with their halos, at the levels lev.
  void species(int n, const transport::ScalarTransport& a, double weps, bool pdefweno, Real dt, const Levels& lev, const State& s, const DynScratch& w);
  void finish();

  // Has the last step computed the rates? At t = 0 they are zero, as in the Fortran.
  bool valid(const Model& m) const;
  const DissipationRates& rates() const { return m_r; }
  OpticalTurbulence optical(Model& m) const;

  // for nvcc
  void level_means(const FArray3& thl, const FArray3& qt);
  template <flux::Scheme S> void velocities_kernel(const transport::VelocityTransport& a, const State& s);
  template <flux::Scheme S, int N, typename Pairs>
  void scalar_kernel(const transport::ScalarTransport& a, double weps, bool pdefweno, const FArray1& offset, const FArray3& s, const Pairs& pairs);
  template <flux::Scheme S>
  void limiter_kernel(const transport::ScalarTransport& a, double weps, bool pdefweno, Real dt, const Levels& lev, const FArray3& s, const FArray3& s0,
                      const FArray1& alat, bool condensate, const DynScratch& w);

private:
  Config m_c;
  Decomp m_d;
  Grid m_g;
  DissipationRates m_r;
  FArray1 m_zero, m_one, m_aliq, m_aice;       // Lv/(cp pi0), Ls/(cp pi0)
  FArray1 m_thlm, m_qtm;                       // horizontal means
  HaloExchange m_halo;
  int m_nqi = 0, m_step = -1;                  // m_step: the last one that computed the rates
  bool m_active = false;
};

} // namespace cm1k

#endif
