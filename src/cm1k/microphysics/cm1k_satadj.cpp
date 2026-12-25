#include "microphysics/cm1k_satadj.hpp"

#include "driver/cm1k_model.hpp"
#include "share/cm1k_math.hpp"
#include "share/cm1k_saturation.hpp"

#include <stdexcept>

namespace cm1k {

void SaturationAdjustment::adjust(Model& m) {
  clip_column_mass(m, m.config().nqv, 0.0_r);
  clip_column_mass(m, m.config().nqc, qsmall);
  const auto& b = m.grid().b;
  const auto s = m.state();
  const auto qv = species(s.q3d, m.config().nqv), qc = species(s.q3d, m.config().nqc);
  const auto th3d = s.th3d, pp3d = s.pp3d, prs = s.prs, rho = s.rho;
  const auto th0 = m.grid().th0, pi0 = m.grid().pi0;
  const Constants c = m.constants();
  constexpr Real converge = 2.0_r*tsmall;
  const bool fix_round = m.config().fix_mp_rounding;   // the end in double precision, see Column::finish_double of cm1k_morrison.cpp
  int failed = 0;
  Kokkos::parallel_reduce("satadj", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k, int& bad) {
    Real tnew = (th0(k)+th3d(i, j, k))*(pi0(k)+pp3d(i, j, k));
    Real qvs = rslf(prs(i, j, k), tnew, c.eps);
    Real qvnew = qv(i, j, k), qcnew = qc(i, j, k);
    if (!(qcnew > 1.0e-12_r || qvnew > qvs)) return;
    const Real cvml = c.cv+c.cvv*qvnew+c.cpl*Kokkos::fmax(0.0_r, qcnew);
    const Real lhv = c.lv1-c.lv2*tnew;
    const Real t1 = (lhv-c.rv*tnew)/cvml;
    const Real d1 = t1*17.67_r*243.5_r;
    const Real qvold = qvnew;
    Real tlast = tnew, pnew = 0.0_r;
    for (int n = 1;; ++n) {
      const Real x = tnew-29.65_r;
      Real dqv = (qvs-qvnew)/(1.0_r+d1*qvs/(x*x));
      dqv = Kokkos::fmin(dqv, qcnew);
      if (qvnew+dqv < 1.0e-20_r) dqv = 1.0e-20_r-qvnew;
      qvnew = qvnew+dqv;
      qcnew = qcnew-dqv;
      tnew = tnew-dqv*t1;
      pnew = rho(i, j, k)*(c.rd+c.rv*qvnew)*tnew;
      if (n == 100) { bad += 1; break; }                 // also if it converged just now, as in the Fortran
      if (!(Kokkos::fabs(tnew-tlast) > converge)) break;
      tlast = tnew;
      Real esl = 611.2_r*libm::exp( 17.67_r*( tnew-273.15_r )/( tnew-29.65_r ) );
      esl = Kokkos::fmin(esl, prs(i, j, k)*0.5_r);       // the pressure before the adjustment, as in the Fortran
      qvs = c.eps*esl/(pnew-esl);
    }
    qc(i, j, k) = qcnew;
    qv(i, j, k) = qvnew;
    if (fix_round) {
      const double t = (double(th0(k))+double(th3d(i, j, k)))*(double(pi0(k))+double(pp3d(i, j, k)))-(double(qvnew)-double(qvold))*double(t1);
      const double p = double(rho(i, j, k))*(double(c.rd)+double(c.rv)*double(qvnew))*t;
      prs(i, j, k) = Real(p);
      pp3d(i, j, k) = Real(Kokkos::pow(p/double(phys::p00), double(c.rd)/double(c.cp))-double(pi0(k)));
      th3d(i, j, k) = Real(t/(double(pi0(k))+double(pp3d(i, j, k)))-double(th0(k)));
      return;
    }
    prs(i, j, k) = pnew;
    pp3d(i, j, k) = pow_pos(pnew*phys::rp00, c.rovcp)-pi0(k);
    th3d(i, j, k) = tnew/(pi0(k)+pp3d(i, j, k))-th0(k);
  }, failed);
  if (failed != 0) throw std::runtime_error("cm1k: the saturation adjustment did not converge at " + std::to_string(failed) + " points");
}

} // namespace cm1k
