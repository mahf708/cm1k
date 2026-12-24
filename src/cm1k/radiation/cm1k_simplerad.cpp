#include "radiation/cm1k_simplerad.hpp"

#include "driver/cm1k_model.hpp"
#include "share/cm1k_math.hpp"

namespace cm1k {

void SimpleRadiation::initialize(Model& m) {
  if (!m_frad.is_allocated()) {
    const auto& b = m.grid().b;
    m_frad = FArray3("frad", {b.ib, b.jb, b.kb}, {b.ie, b.je, b.ke});
    m_zir = FArray2("zir", {b.ib, b.jb}, {b.ie, b.je});
    m.fields().add("frad", m_frad, Stagger::W);
    m.fields().add("zir", m_zir);
  }
  m_frad.fill(0.0_r);
  m_zir.fill(0.0_r);
}

// For output only: every step sets them anew. Carried so that output at the time of a restart has the last step's values.
void SimpleRadiation::restart_fields(RestartFields& r) {
  r.optional_carry("frad");
  r.optional_carry("zir");
}

void SimpleRadiation::add_tendencies(Model& m) {
  const auto& b = m.grid().b;
  const int nk = b.nk, nqv = m.config().nqv, nql1 = m.config().nql1, nql2 = m.config().nql2;
  const auto rho0 = m.grid().rho0, zh = m.grid().zh, zf = m.grid().zf, mh = m.grid().mh;
  const auto qa = m.state().qa;
  const auto thten1 = m.ten().thten1, frad = m_frad;
  const auto zir = m_zir;
  const Real cp = m.constants().cp, rdz = m.grid().rdz;
  Kokkos::parallel_for("simplerad", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) {
    const auto liquid = [&](int k) {
      Real q = 0.0_r;
      for (int n = nql1; n <= nql2; ++n) q = q+qa(i, j, k, n);
      return q;
    };
    const auto total = [&](int k) { return qa(i, j, k, nqv)+liquid(k); };
    // upward: optical depth below each w level (kept in frad for a moment), and the last level with qt > qcrit
    int kzi = 0;
    Real below = 0.0_r;
    frad(i, j, 1) = below;
    for (int k = 1; k <= nk; ++k) {
      const Real ql = liquid(k);
      if (qa(i, j, k, nqv)+ql > qcrit) kzi = k;
      below = below+kappa*rho0(k)*ql*(zf(k + 1)-zf(k));
      frad(i, j, k + 1) = below;
    }
    // the Fortran reads outside the column if no level, or the top one, is above qcrit
    Real zi = 0.0_r;
    if (kzi == nk) zi = zf(nk + 1);
    else if (kzi > 0) {
      const Real q1 = total(kzi), q2 = total(kzi + 1);
      zi = zh(kzi)+(zh(kzi + 1)-zh(kzi))*(qcrit-q1)/(q2-q1);
    }
    zir(i, j) = zi;
    // downward: optical depth above each w level, the flux, and the heating of the layer over it
    Real above = 0.0_r;
    for (int k = nk + 1; k >= 1; --k) {
      if (k <= nk) above = above+kappa*rho0(k)*liquid(k)*(zf(k + 1)-zf(k));
      const Real fr1 = f0*libm::exp(-above);
      const Real fr2 = f1*libm::exp(-frad(i, j, k));
      Real fr3 = 0.0_r;
      if (!(zf(k) < zi)) {
        const Real dz = zf(k)-zi;
        fr3 = rhoi*cp*bigd*alphaz*( 0.25_r*pow_pos(dz, 1.333333_r)+zi*pow_pos(dz, 0.333333_r) );
      }
      frad(i, j, k) = fr1+fr2+fr3;
      if (k <= nk) thten1(i, j, k) = thten1(i, j, k)-(frad(i, j, k + 1)-frad(i, j, k))*rdz*mh(k)/(cp*rhoi);
    }
  });
}

} // namespace cm1k
