#include "dynamics/cm1k_dyncore.hpp"

#include "share/cm1k_math.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cm1k {

namespace {
std::vector<HaloField> scalar_fields(const Config& c, const State& s, int nk) {
  std::vector<HaloField> f{HaloField{s.th3d, Stagger::C, 3, kFaces, 1, nk}};
  for (int n = 1; n <= c.numq; ++n) f.push_back(HaloField{species(s.q3d, n), Stagger::C, 3, kFaces, 1, nk});
  return f;
}
} // namespace

Dyncore::Dyncore(const Config& c, const Constants& k, const Decomp& d, const Grid& g, const Forcing& f,
                 const State& s, const Tendencies& t)
  : m_c(c), m_k(k), m_d(d), m_g(g), m_f(f), m_s(s), m_t(t)
{
  const auto& b = g.b;
  const int nk = b.nk;
  m_w.allocate(b);
  auto a = [&](const char* n, int ei = 0, int ej = 0, int ek = 0) {
    return FArray3(n, {b.ib, b.jb, b.kb}, {b.ie + ei, b.je + ej, b.ke + ek});
  };
  m_flux.rru = a("rru", 1); m_flux.rrv = a("rrv", 0, 1); m_flux.rrw = a("rrw", 0, 0, 1); m_flux.divx = a("divx");
  uten = a("uten", 1); vten = a("vten", 0, 1); wten = a("wten", 0, 0, 1);
  thten = vten;               // free once the acoustic steps are done
  sadv = a("sadv"); t11 = a("t11"); t22 = a("t22"); thterm = a("thterm"); buoy = a("buoy");
  m_adv = Advection(c, d, g, f, m_w);
  m_sound = Sound(d, g, m_w);

  h_thv = HaloExchange("thv", d, {HaloField{t11, Stagger::C, 1, kFaces, 1, nk}});
  h_uvw = HaloExchange("uvw", d, {HaloField{s.u3d, Stagger::U, 3, kFaces, 1, nk},
                                  HaloField{s.v3d, Stagger::V, 3, kFaces, 1, nk},
                                  HaloField{s.w3d, Stagger::W, 3, kFaces, 1, nk + 1}});
  h_pp = HaloExchange("pp3d", d, {HaloField{s.pp3d, Stagger::C, 1, kFaces, 1, nk}});
  h_scal = HaloExchange("scalars", d, scalar_fields(c, s, nk));
  if (c.use_tke()) h_tke = HaloExchange("tke3d", d, {HaloField{s.tke3d, Stagger::W, 3, kFaces, 1, nk + 1}});
  h_rho = HaloExchange("rho", d, {HaloField{s.rho, Stagger::C, 1, kAll, 1, nk}});
  h_ppx = HaloExchange("ppx", d, {HaloField{s.ppx, Stagger::C, 1, kFaces, 1, nk}});
}

//===========================================================================
// solve1

void Dyncore::begin_tendencies() {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const auto uten1 = m_t.uten1, vten1 = m_t.vten1, wten1 = m_t.wten1, thten1 = m_t.thten1;
  const auto ua = m_s.ua, va = m_s.va, wa = m_s.wa, tha = m_s.tha;
  const auto u0 = m_g.u0, v0 = m_g.v0, tauh = m_g.tauh, taus = m_g.taus, tauf = m_g.tauf;
  m_t.qten.fill(0.0_r);
  if (m_c.irdamp == 1) {
    const Real rdalpha = m_c.rdalpha;
    Kokkos::parallel_for("rdamp", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      uten1(i, j, k) = -rdalpha*tauh(k)*(ua(i, j, k)-u0(k));
      vten1(i, j, k) = -rdalpha*tauh(k)*(va(i, j, k)-v0(k));
      wten1(i, j, k) = -rdalpha*tauf(k)*wa(i, j, k);
      thten1(i, j, k) = -rdalpha*taus(k)*tha(i, j, k);
    });
  } else {
    uten1.fill(0.0_r); vten1.fill(0.0_r); wten1.fill(0.0_r); thten1.fill(0.0_r);
  }
  if (m_c.lspgrad == 2) {
    // geostrophic balance with ug, vg
    const Real fcor = m_c.fcor, umove = m_c.umove, vmove = m_c.vmove;
    const auto ug = m_f.ug, vg = m_f.vg;
    Kokkos::parallel_for("lspgrad", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      const Real ulspg = -fcor*(vg(k)+vmove);
      const Real vlspg =  fcor*(ug(k)+umove);
      uten1(i, j, k) = uten1(i, j, k)+ulspg;
      vten1(i, j, k) = vten1(i, j, k)+vlspg;
    });
  }
}

void Dyncore::end_tendencies(Real dt) {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk, nqv = m_c.nqv, nqc = m_c.nqc;
  const auto thten1 = m_t.thten1, ppten = m_t.ppten;
  const auto qten = m_t.qten, qa = m_s.qa;
  const auto tha = m_s.tha, rho = m_s.rho, ppi = m_s.ppi;
  const auto th0 = m_g.th0, pi0 = m_g.pi0;
  const Constants c = m_k;
  const Real rdt = 1.0_r/dt;
  const Real tem = 0.0001_r*tsmall;
  Kokkos::parallel_for("ppten", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    if (Kokkos::fabs(dt*thten1(i, j, k)) > tem || Kokkos::fabs(dt*qten(i, j, k, nqv)) > qsmall) {
      const Real thnew = tha(i, j, k)+dt*thten1(i, j, k);
      const Real qvnew = qa(i, j, k, nqv)+dt*qten(i, j, k, nqv);
      const Real pinew = pow_pos(rho(i, j, k)*(th0(k)+thnew)*(c.rd+c.rv*qvnew)*phys::rp00, c.rddcv)-pi0(k);
      ppten(i, j, k) = (pinew-ppi(i, j, k))*rdt;
    } else {
      ppten(i, j, k) = 0.0_r;
    }
  });
  if (m_c.ptype >= 1) {
    const auto qpten = m_s.qpten, qtten = m_s.qtten, qvten = m_s.qvten, qcten = m_s.qcten;
    Kokkos::parallel_for("diabatic_add", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      ppten(i, j, k) = ppten(i, j, k)+qpten(i, j, k);
      thten1(i, j, k) = thten1(i, j, k)+qtten(i, j, k);
      qten(i, j, k, nqv) = qten(i, j, k, nqv)+qvten(i, j, k);
      qten(i, j, k, nqc) = qten(i, j, k, nqc)+qcten(i, j, k);
    });
  }
}

//===========================================================================
// solve2

// thv (t11), ppterm (t22), thterm and buoyancy from the stage's th3d, pp3d, q3d
void Dyncore::thermo_coefficients() {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const int nqv = m_c.nqv, nql1 = m_c.nql1, nql2 = m_c.nql2, nqs1 = m_c.nqs1, nqs2 = m_c.nqs2;
  const auto th3d = m_s.th3d, pp3d = m_s.pp3d;
  const auto q3d = m_s.q3d;
  const auto th0 = m_g.th0, pi0 = m_g.pi0, rth0 = m_g.rth0, qv0 = m_g.qv0, qc0 = m_g.qc0, qi0 = m_g.qi0;
  const auto t11 = this->t11, t22 = this->t22, thterm = this->thterm, buoy = this->buoy;
  const Constants c = m_k;
  Kokkos::parallel_for("thermo", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    auto sum = [&](int n1, int n2) {
      if (n2 < n1) return Real(0);
      Real q = q3d(i, j, k, n1);
      for (int n = n1 + 1; n <= n2; ++n) q = q+q3d(i, j, k, n);
      return q;
    };
    const Real ql = sum(nql1, nql2), qs = sum(nqs1, nqs2);
    const Real qv = Kokkos::fmax(q3d(i, j, k, nqv), 0.0_r);
    const Real qli = Kokkos::fmax(0.0_r, ql+qs);
    const Real cpli = c.cpl*Kokkos::fmax(0.0_r, ql)+c.cpi*Kokkos::fmax(0.0_r, qs);
    buoy(i, j, k) = c.g*( th3d(i, j, k)*rth0(k) + c.repsm1*(qv-qv0(k)) - (qli-qc0(k)-qi0(k)) );
    t11(i, j, k) = (th0(k)+th3d(i, j, k))*(1.0_r+c.reps*qv)/(1.0_r+qv+qli);
    // terms for mass and energy conservation (Bryan and Fritsch 2002)
    const Real cpm = c.cp+c.cpv*qv+cpli;
    const Real cvm = 1.0_r/(c.cv+c.cvv*qv+cpli);
    thterm(i, j, k) = (th0(k)+th3d(i, j, k))*( c.rd+c.rv*qv-c.rovcp*cpm )*cvm;
    t22(i, j, k) = (pi0(k)+pp3d(i, j, k))*c.rovcp*cpm*cvm;
  });
}

// rru, rrv, rrw and their divergence from the stage's velocities
void Dyncore::mass_fluxes() {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const Real rdx = m_g.rdx, rdy = m_g.rdy, rdz = m_g.rdz;
  const auto rho0 = m_g.rho0, rf0 = m_g.rf0, mh = m_g.mh;
  const auto u3d = m_s.u3d, v3d = m_s.v3d, w3d = m_s.w3d;
  const auto rru = m_flux.rru, rrv = m_flux.rrv, rrw = m_flux.rrw, divx = m_flux.divx;
  Kokkos::parallel_for("rruvw", box3(0, ni + 2, 0, nj + 2, 1, nk + 1), KOKKOS_LAMBDA(int i, int j, int k) {
    if (k <= nk) {
      if (j <= nj + 1) rru(i, j, k) = rho0(k)*u3d(i, j, k);
      if (i <= ni + 1) rrv(i, j, k) = rho0(k)*v3d(i, j, k);
    }
    if (i <= ni + 1 && j <= nj + 1)
      rrw(i, j, k) = (k == 1 || k == nk + 1) ? 0.0_r : rf0(k)*w3d(i, j, k);
  });
  Kokkos::parallel_for("divx", box3(0, ni + 1, 0, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Real d = ( (rru(i + 1, j, k)-rru(i, j, k))*rdx
              +(rrv(i, j + 1, k)-rrv(i, j, k))*rdy )
              +(rrw(i, j, k + 1)-rrw(i, j, k))*rdz*mh(k);
    if (Kokkos::fabs(d) < smeps) d = 0.0_r;
    divx(i, j, k) = d;
  });
}

// After the acoustic steps: divergence of the averaged velocities (getdiv,
// into t11), then the averaged mass fluxes and theirs (getdivx).
void Dyncore::averaged_mass_fluxes() {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const Real rdx = m_g.rdx, rdy = m_g.rdy, rdz = m_g.rdz;
  const auto rho0 = m_g.rho0, rf0 = m_g.rf0, mh = m_g.mh;
  const auto rru = m_flux.rru, rrv = m_flux.rrv, rrw = m_flux.rrw, divx = m_flux.divx;
  const auto t11 = this->t11;
  Kokkos::parallel_for("rrw_bc", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) {
    rrw(i, j, 1) = 0.0_r;
    rrw(i, j, nk + 1) = 0.0_r;
  });
  auto div = KOKKOS_LAMBDA(int i, int j, int k) {
    Real d = ( (rru(i + 1, j, k)-rru(i, j, k))*rdx
              +(rrv(i, j + 1, k)-rrv(i, j, k))*rdy )
              +(rrw(i, j, k + 1)-rrw(i, j, k))*rdz*mh(k);
    if (Kokkos::fabs(d) < smeps) d = 0.0_r;
    return d;
  };
  Kokkos::parallel_for("getdiv", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    t11(i, j, k) = div(i, j, k);
  });
  Kokkos::parallel_for("getdivx_flux", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    if (j <= nj) rru(i, j, k) = rru(i, j, k)*rho0(k);
    if (i <= ni) rrv(i, j, k) = rrv(i, j, k)*rho0(k);
    if (i <= ni && j <= nj && k >= 2) rrw(i, j, k) = rrw(i, j, k)*rf0(k);
  });
  Kokkos::parallel_for("getdivx", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    divx(i, j, k) = div(i, j, k);
  });
}

void Dyncore::w_boundaries(const FArray3& w) {
  const auto& b = m_g.b;
  const int nk = b.nk;
  Kokkos::parallel_for("bcw", box2(b.ib, b.ie, b.jb, b.je), KOKKOS_LAMBDA(int i, int j) {
    w(i, j, 1) = 0.0_r;
    w(i, j, nk + 1) = 0.0_r;
  });
}

void Dyncore::advance_theta(int nrk, Real dttmp) {
  const auto& b = m_g.b;
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  const auto th0 = m_g.th0;
  const auto thten = this->thten, t11 = this->t11, thterm = this->thterm, sadv = this->sadv;
  const auto thten1 = m_t.thten1, th3d = m_s.th3d, tha = m_s.tha;
  Kokkos::parallel_for("thten", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    thten(i, j, k) = thten1(i, j, k)-t11(i, j, k)*thterm(i, j, k);
  });
  Kokkos::parallel_for("sadv_th", box3(b.ib, b.ie, b.jb, b.je, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real tem = th0(k)-phys::th0r;
    sadv(i, j, k) = tem+th3d(i, j, k);
  });
  Advection::ScalarOpts o;
  o.weps = double(10.0_r*phys::epsilon);
  m_adv.advs(nrk, o, dttmp, m_flux, tha, sadv, thten);
  Kokkos::parallel_for("th3d", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Real t = tha(i, j, k)+dttmp*thten(i, j, k);
    if (Kokkos::fabs(t) < smeps) t = 0.0_r;
    th3d(i, j, k) = t;
  });
}

void Dyncore::advance_moisture(int nrk, Real dttmp) {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const auto sten = this->thten;
  for (int n = 1; n <= m_c.numq; ++n) {
    const auto qan = species(m_s.qa, n), q3n = species(m_s.q3d, n), qtn = species(m_t.qten, n);
    Kokkos::parallel_for("sten_q", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      sten(i, j, k) = qtn(i, j, k);
    });
    Advection::ScalarOpts o;
    o.pdef = (nrk == phys::nrkmax);
    o.pdefweno = (n != m_c.nqv);
    o.weps = double(m_c.qmag[n - 1]*phys::epsilon);
    m_adv.advs(nrk, o, dttmp, m_flux, qan, q3n, sten);
    Kokkos::parallel_for("q3d", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      Real q = qan(i, j, k)+dttmp*sten(i, j, k);
      if (Kokkos::fabs(q) < smeps) q = 0.0_r;
      q3n(i, j, k) = q;
    });
  }
}

void Dyncore::advance_tke(int nrk, Real dttmp) {
  const auto& b = m_g.b;
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  const auto wten = this->wten, tketen = m_t.tketen, tke3d = m_s.tke3d, tkea = m_s.tkea;
  Kokkos::parallel_for("wten_tke", box3(1, ni, 1, nj, 2, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    wten(i, j, k) = tketen(i, j, k);
  });
  m_adv.advw(nrk, m_flux, tke3d, wten, m_c.advwenos);
  Kokkos::parallel_for("tke3d", box3(1, ni, 1, nj, 2, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Real t = tkea(i, j, k)+dttmp*wten(i, j, k);
    if (t < 1.0e-10_r) t = 0.0_r;
    tke3d(i, j, k) = t;
  });
  w_boundaries(tke3d);
  if (m_c.bbc == 3)    // semi-slip: zero vertical gradient of TKE at the surface
    Kokkos::parallel_for("tke_bc", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) {
      tke3d(i, j, 1) = tke3d(i, j, 2);
    });
}

void Dyncore::pressure_density() {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk, nqv = m_c.nqv;
  const auto prs = m_s.prs, rho = m_s.rho, pp3d = m_s.pp3d, th3d = m_s.th3d;
  const auto q3d = m_s.q3d;
  const auto th0 = m_g.th0, pi0 = m_g.pi0;
  const Constants c = m_k;
  Kokkos::parallel_for("prs_rho", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    prs(i, j, k) = phys::p00*pow_pos(pi0(k)+pp3d(i, j, k), c.cpdrd);
    rho(i, j, k) = prs(i, j, k)
                  /( (th0(k)+th3d(i, j, k))*(pi0(k)+pp3d(i, j, k))
                    *(c.rd+Kokkos::fmax(0.0_r, q3d(i, j, k, nqv))*c.rv) );
  });
}

// Take last step's microphysics tendencies out again; the arrays then hold the
// state before the microphysics, so finish() can form the new ones.
void Dyncore::hold_out_diabatic(Real dt) {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk, nqv = m_c.nqv, nqc = m_c.nqc;
  const auto pp3d = m_s.pp3d, th3d = m_s.th3d;
  const auto q3d = m_s.q3d;
  const auto qpten = m_s.qpten, qtten = m_s.qtten, qvten = m_s.qvten, qcten = m_s.qcten;
  Kokkos::parallel_for("diabatic_out", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    pp3d(i, j, k) = pp3d(i, j, k)-dt*qpten(i, j, k);
    qpten(i, j, k) = pp3d(i, j, k);
    th3d(i, j, k) = th3d(i, j, k)-dt*qtten(i, j, k);
    qtten(i, j, k) = th3d(i, j, k);
    q3d(i, j, k, nqv) = q3d(i, j, k, nqv)-dt*qvten(i, j, k);
    qvten(i, j, k) = q3d(i, j, k, nqv);
    q3d(i, j, k, nqc) = q3d(i, j, k, nqc)-dt*qcten(i, j, k);
    qcten(i, j, k) = q3d(i, j, k, nqc);
  });
}

double Dyncore::dry_mass() const {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const auto rho = m_s.rho;
  const auto rmh = m_g.rmh;
  std::vector<ExactSum> s(1);
  sum_blocks(std::int64_t(ni)*nj, nk, s, [&](int k1, int k2, std::vector<ExactSum>& t) {
    Kokkos::parallel_reduce("dry_mass", box3(1, ni, 1, nj, k1, k2),
      KOKKOS_LAMBDA(int i, int j, int k, std::int64_t& hi, std::int64_t& lo) {
        ExactSum::add(double(rho(i, j, k)*rmh(k)), hi, lo);
      }, t[0].hi, t[0].lo);
  });
  allreduce(m_d, s);
  return s[0].value();
}

// apmasscon = 1: uniform change of pp3d that restores the initial dry mass
void Dyncore::conserve_mass() {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const auto rho = m_s.rho, pp3d = m_s.pp3d;
  const auto rmh = m_g.rmh, pi0 = m_g.pi0;
  std::vector<ExactSum> s(2);
  sum_blocks(std::int64_t(ni)*nj, nk, s, [&](int k1, int k2, std::vector<ExactSum>& t) {
    Kokkos::parallel_reduce("apmasscon", box3(1, ni, 1, nj, k1, k2),
      KOKKOS_LAMBDA(int i, int j, int k, std::int64_t& mh, std::int64_t& ml, std::int64_t& ph, std::int64_t& pl) {
        ExactSum::add(double(rho(i, j, k)*rmh(k)), mh, ml);
        ExactSum::add(double(pi0(k)+pp3d(i, j, k)), ph, pl);
      }, t[0].hi, t[0].lo, t[1].hi, t[1].lo);
  });
  allreduce(m_d, s);
  m_mass2 = s[0].value();
  const double p2 = s[1].value();
  // (the Fortran forms nx*ny*nz in default integers, which overflow for
  // domains of more than 2^31 points)
  const double npts = double(m_c.nx) * double(m_c.ny) * double(m_c.nz);
  const Real tem = Real((std::pow(m_mass1/m_mass2, double(m_k.rddcv))-1.0)*p2/npts);
  Kokkos::parallel_for("apmasscon_add", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    pp3d(i, j, k) = pp3d(i, j, k)+tem;
  });
}

void Dyncore::buoyancy_coriolis() {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const auto uten = this->uten, vten = this->vten, wten = this->wten, buoy = this->buoy;
  const auto uten1 = m_t.uten1, vten1 = m_t.vten1, wten1 = m_t.wten1;
  const auto u3d = m_s.u3d, v3d = m_s.v3d;
  const bool cor = m_c.icor == 1;
  const Real fcor = m_c.fcor, umove = m_c.umove, vmove = m_c.vmove;
  Kokkos::parallel_for("ten_rk", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    uten(i, j, k) = uten1(i, j, k);
    vten(i, j, k) = vten1(i, j, k);
    wten(i, j, k) = wten1(i, j, k);
    if (cor) {
      uten(i, j, k) = uten(i, j, k)+fcor*( 0.25_r*( (v3d(i  , j, k)+v3d(i  , j + 1, k))
                                                   +(v3d(i - 1, j, k)+v3d(i - 1, j + 1, k)) ) + vmove );
      vten(i, j, k) = vten(i, j, k)-fcor*( 0.25_r*( (u3d(i, j  , k)+u3d(i + 1, j  , k))
                                                   +(u3d(i, j - 1, k)+u3d(i + 1, j - 1, k)) ) + umove );
    }
  });
}

void Dyncore::advance(Real dt, int nsound) {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  constexpr int nrkmax = phys::nrkmax;
  if (m_c.apmasscon == 1 && !(m_mass1 > 0.0))
    throw std::runtime_error("cm1k dyncore: apmasscon = 1 needs the initial dry mass (initialize)");

  for (int nrk = 1; nrk <= nrkmax; ++nrk) {
    const Real dttmp = dt/Real(nrkmax + 1 - nrk);

    thermo_coefficients();
    h_thv.start();
    if (nrk >= 2) h_uvw.end();
    mass_fluxes();
    buoyancy_coriolis();

    m_adv.advu(nrk, m_flux, m_s.u3d, uten);
    m_adv.advv(nrk, m_flux, m_s.v3d, vten);
    m_adv.advw(nrk, m_flux, m_s.w3d, wten, m_c.advwenov);

    const auto c1 = m_g.c1, c2 = m_g.c2, pi0 = m_g.pi0;
    {
      const auto wten = this->wten, buoy = this->buoy;
      Kokkos::parallel_for("buoy", box3(1, ni, 1, nj, 2, nk), KOKKOS_LAMBDA(int i, int j, int k) {
        wten(i, j, k) = wten(i, j, k)+(c1(k)*buoy(i, j, k - 1)+c2(k)*buoy(i, j, k));
      });
    }
    if (nrk >= 2) h_pp.end();
    {
      const auto sadv = this->sadv, pp3d = m_s.pp3d;
      Kokkos::parallel_for("sadv_pi", box3(0, ni + 1, 0, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
        sadv(i, j, k) = pi0(k)+pp3d(i, j, k);
      });
    }
    h_thv.end();

    Sound::Args a;
    a.nrk = nrk; a.nsound = nsound; a.dt = dt; a.alph = m_c.alph; a.kdiv = m_c.kdiv; a.cp = m_k.cp;
    a.uten = uten; a.vten = vten; a.wten = wten; a.piadv = sadv; a.thv = t11; a.ppterm = t22; a.ppten = m_t.ppten;
    m_sound.run(a, m_s, m_flux);
    w_boundaries(m_s.w3d);
    h_uvw.start();

    averaged_mass_fluxes();
    if (nrk >= 2) { h_scal.end(); if (m_c.use_tke()) h_tke.end(); }
    advance_theta(nrk, dttmp);
    advance_moisture(nrk, dttmp);
    if (m_c.use_tke()) { advance_tke(nrk, dttmp); h_tke.start(); }

    if (nrk < nrkmax) {
      h_pp.start();
      h_scal.start();
    } else {
      if (m_c.ptype >= 1) hold_out_diabatic(dt);
      pressure_density();
      if (m_c.apmasscon == 1) {
        conserve_mass();
        pressure_density();
      }
    }
  }
}

//===========================================================================
// solve3

// rr and rf, including one halo point and the corners
void Dyncore::specific_volume() {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const auto rho = m_s.rho, rr = m_s.rr, rf = m_s.rf;
  const auto c1 = m_g.c1, c2 = m_g.c2;
  const Real cgs1 = m_g.cgs1, cgs2 = m_g.cgs2, cgs3 = m_g.cgs3, cgt1 = m_g.cgt1, cgt2 = m_g.cgt2, cgt3 = m_g.cgt3;
  Kokkos::parallel_for("rr_rf", box3(0, ni + 1, 0, nj + 1, 1, nk + 1), KOKKOS_LAMBDA(int i, int j, int k) {
    if (k <= nk) rr(i, j, k) = 1.0_r/rho(i, j, k);
    if (k == 1)           rf(i, j, k) = cgs1*rho(i, j, 1)+cgs2*rho(i, j, 2)+cgs3*rho(i, j, 3);
    else if (k == nk + 1) rf(i, j, k) = cgt1*rho(i, j, nk)+cgt2*rho(i, j, nk - 1)+cgt3*rho(i, j, nk - 2);
    else                  rf(i, j, k) = c1(k)*rho(i, j, k - 1)+c2(k)*rho(i, j, k);
  });
}

void Dyncore::finish(Real dt) {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk, nqv = m_c.nqv, nqc = m_c.nqc, numq = m_c.numq;
  const auto pp3d = m_s.pp3d, th3d = m_s.th3d, ppx = m_s.ppx, u3d = m_s.u3d, v3d = m_s.v3d, w3d = m_s.w3d;
  const auto q3d = m_s.q3d, qa = m_s.qa;
  h_pp.start(); h_scal.start(); h_rho.start();
  Kokkos::parallel_for("ppx", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    ppx(i, j, k) = pp3d(i, j, k)+ppx(i, j, k);
  });
  h_ppx.start();
  if (m_c.ptype >= 1) {
    const Real rdt = 1.0_r/dt;
    const auto qpten = m_s.qpten, qtten = m_s.qtten, qvten = m_s.qvten, qcten = m_s.qcten;
    Kokkos::parallel_for("diabatic_new", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      qpten(i, j, k) = (pp3d(i, j, k)-qpten(i, j, k))*rdt;
      qtten(i, j, k) = (th3d(i, j, k)-qtten(i, j, k))*rdt;
      qvten(i, j, k) = (q3d(i, j, k, nqv)-qvten(i, j, k))*rdt;
      qcten(i, j, k) = (q3d(i, j, k, nqc)-qcten(i, j, k))*rdt;
    });
  }
  if (!h_uvw.active()) h_uvw.start();      // (advance() has started it)
  h_uvw.end(); h_pp.end(); h_scal.end(); h_rho.end(); h_ppx.end();
  const auto ua = m_s.ua, va = m_s.va, wa = m_s.wa, ppi = m_s.ppi, tha = m_s.tha;
  Kokkos::parallel_for("equate_uvw", box3(0, ni + 2, 0, nj + 2, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    ua(i, j, k) = u3d(i, j, k);
    va(i, j, k) = v3d(i, j, k);
    wa(i, j, k) = w3d(i, j, k);
  });
  Kokkos::parallel_for("equate_s", box3(0, ni + 1, 0, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    ppi(i, j, k) = pp3d(i, j, k);
    tha(i, j, k) = th3d(i, j, k);
    for (int n = 1; n <= numq; ++n) qa(i, j, k, n) = q3d(i, j, k, n);
  });
  if (m_c.use_tke()) {
    if (!h_tke.active()) h_tke.start();
    h_tke.end();
    const auto tkea = m_s.tkea, tke3d = m_s.tke3d;
    Kokkos::parallel_for("equate_tke", box3(0, ni + 1, 0, nj + 1, 1, nk + 1), KOKKOS_LAMBDA(int i, int j, int k) {
      tkea(i, j, k) = tke3d(i, j, k);
    });
  }
  specific_volume();
}

void Dyncore::initialize(bool reset_mass) {
  m_s.u3d.deep_copy_from(m_s.ua); m_s.v3d.deep_copy_from(m_s.va); m_s.w3d.deep_copy_from(m_s.wa);
  m_s.pp3d.deep_copy_from(m_s.ppi); m_s.th3d.deep_copy_from(m_s.tha);
  Kokkos::deep_copy(m_s.q3d.view(), m_s.qa.view());
  w_boundaries(m_s.w3d);
  h_uvw.exchange(); h_pp.exchange(); h_scal.exchange(); h_rho.exchange(); h_ppx.exchange();
  m_s.ua.deep_copy_from(m_s.u3d); m_s.va.deep_copy_from(m_s.v3d); m_s.wa.deep_copy_from(m_s.w3d);
  m_s.ppi.deep_copy_from(m_s.pp3d); m_s.tha.deep_copy_from(m_s.th3d);
  Kokkos::deep_copy(m_s.qa.view(), m_s.q3d.view());
  if (m_c.use_tke()) {
    m_s.tke3d.deep_copy_from(m_s.tkea);
    h_tke.exchange();
    m_s.tkea.deep_copy_from(m_s.tke3d);
  }
  specific_volume();
  if (reset_mass) m_mass1 = dry_mass();
}

double Dyncore::courant(Real dt) const {
  // misclibs.F, calccflquick (uh = vh = 1); infinite if any velocity is NaN
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const Real dtdx = 0.5_r*dt*m_g.rdx, dtdy = 0.5_r*dt*m_g.rdy, dtdz = 0.5_r*dt*m_g.rdz;
  const auto u = m_s.ua, v = m_s.va, w = m_s.wa;
  const auto mh = m_g.mh;
  double cmax = 0;
  Kokkos::parallel_reduce("courant", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k, double& m) {
    const Real cx = (u(i, j, k)+u(i + 1, j, k))*dtdx;
    const Real cy = (v(i, j, k)+v(i, j + 1, k))*dtdy;
    const Real cz = (w(i, j, k)+w(i, j, k + 1))*dtdz*mh(k);
    double c = Kokkos::sqrt( (cx*cx+cy*cy)+cz*cz );
    if (c != c) c = Kokkos::Experimental::infinity_v<double>;
    if (c > m) m = c;
  }, Kokkos::Max<double>(cmax));
  return allreduce_max(m_d, cmax);
}

} // namespace cm1k
