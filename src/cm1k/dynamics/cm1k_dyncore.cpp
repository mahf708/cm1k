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
  m_now.assign(c.numq, Levels{1, nk});
  m_advanced = m_now;
  m_w.allocate(b);
  auto a = [&](const char* n, int ei = 0, int ej = 0, int ek = 0) {
    return FArray3(n, {b.ib, b.jb, b.kb}, {b.ie + ei, b.je + ej, b.ke + ek});
  };
  // velocities that advect: those of the stage, and averages over its acoustic steps
  m_stage = MassFlux{s.u3d, s.v3d, s.w3d, g.rho0, g.rf0, g.mh, g.rdx, g.rdy, g.rdz, nk};
  m_mean = m_stage;
  m_mean.u = a("u_mean", 1); m_mean.v = a("v_mean", 0, 1); m_mean.w = a("w_mean", 0, 0, 1);
  uten = a("uten", 1); vten = a("vten", 0, 1); wten = a("wten", 0, 0, 1);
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
// Clouds, rain and ice fill a part of the levels, often none. Transport moves a field by at most three
// levels in an RK stage, so it skips the others, and so do the halo messages. The result has the same bits:
// advanced() gives +0 there, the value that is stored already. (Except with a velocity that is not a number:
// vapour and theta, which are never skipped, then show it.)

std::vector<Levels> Dyncore::occupied_levels(Real dt) const {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk, numq = m_c.numq, nqv = m_c.nqv;
  const auto q3d = m_s.q3d, qten = m_t.qten;
  const Kokkos::View<int**, Kokkos::LayoutLeft, Device> occ("occupied_levels", nk, numq);
  Kokkos::parallel_for("occupied_levels", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    for (int n = 1; n <= numq; ++n) {
      if (n == nqv) continue;
      const Real q = q3d(i, j, k, n);
      bool some = q != 0.0_r || Kokkos::signbit(q);   // advection makes +0 of a -0
      // advanced() turns a result below smeps into zero (and a NaN must not be lost)
      if (dt > 0.0_r) some = some || !(Kokkos::fabs(dt*qten(i, j, k, n)) < 0.5_r*smeps);
      if (some && Kokkos::atomic_load(&occ(k - 1, n - 1)) == 0) Kokkos::atomic_store(&occ(k - 1, n - 1), 1);
    }
  });
  const auto h = Kokkos::create_mirror_view_and_copy(HostSpace(), occ);
  std::vector<int> v(2*size_t(numq), -nk - 1);      // highest level, minus the lowest one
  for (int n = 0; n < numq; ++n)
    for (int k = 1; k <= nk; ++k)
      if (h(k - 1, n)) { v[2*n] = k; v[2*n + 1] = std::max(v[2*n + 1], -k); }
  allreduce_max(m_d, v);
  std::vector<Levels> l(numq);
  for (int n = 0; n < numq; ++n)
    if (n + 1 == nqv) l[n] = Levels{1, nk};
    else if (v[2*n] >= 1) l[n] = Levels{-v[2*n + 1], v[2*n]};
  return l;
}

void Dyncore::set_scalar_levels(const std::vector<Levels>& l) {
  for (size_t n = 0; n < l.size(); ++n) h_scal.set_levels(n + 1, l[n].k1, l[n].k2);   // field 0 is theta
}

//===========================================================================
// solve1

void Dyncore::begin_tendencies() {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const auto uten1 = m_t.uten1, vten1 = m_t.vten1, wten1 = m_t.wten1, thten1 = m_t.thten1;
  const auto ua = m_s.ua, va = m_s.va, wa = m_s.wa, tha = m_s.tha;
  const auto u0 = m_g.u0, v0 = m_g.v0, tauh = m_g.tauh, taus = m_g.taus, tauf = m_g.tauf;
  m_t.qten.fill(0.0_r);
  if (m_c.irdamp == 2 || m_c.lsnudge_tv || m_c.nudging.on) m_means.compute(m_c, m_d, m_g, m_s);
  if (m_c.irdamp == 2) {                           // toward the domain means
    const Real rdalpha = m_c.rdalpha;
    const auto uavg = m_means.u, vavg = m_means.v, thavg = m_means.th, th0 = m_g.th0;
    Kokkos::parallel_for("rdamp_means", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      uten1(i, j, k) = -rdalpha*tauh(k)*(ua(i, j, k)-uavg(k));
      vten1(i, j, k) = -rdalpha*tauh(k)*(va(i, j, k)-vavg(k));
      wten1(i, j, k) = -rdalpha*tauf(k)*wa(i, j, k);
      thten1(i, j, k) = -rdalpha*taus(k)*((th0(k)-thavg(k))+tha(i, j, k));
    });
  } else if (m_c.irdamp == 1) {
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
  if (m_c.lspgrad >= 1) {
    // geostrophic balance: 1 with the wind of the base state, 2 with ug, vg
    const Real fcor = m_c.fcor, umove = m_c.umove, vmove = m_c.vmove;
    const auto ug = m_c.lspgrad == 1 ? m_g.u0 : m_f.ug, vg = m_c.lspgrad == 1 ? m_g.v0 : m_f.vg;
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
  if (m_c.fix_water_mass) m_water_due = water(qa, dt).all;      // before the last microphysics is added, which advance() takes out again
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

void Dyncore::w_boundaries(const FArray3& w) {
  const auto& b = m_g.b;
  const int nk = b.nk;
  Kokkos::parallel_for("bcw", box2(b.ib, b.ie, b.jb, b.je), KOKKOS_LAMBDA(int i, int j) {
    w(i, j, 1) = 0.0_r;
    w(i, j, nk + 1) = 0.0_r;
  });
}

void Dyncore::advance_tke(int nrk, Real dttmp) {
  const int ni = m_g.b.ni, nj = m_g.b.nj;
  const auto tke3d = m_s.tke3d;
  m_adv.tke(nrk, dttmp, m_mean, m_s, m_t);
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

namespace {
// ExactSum holds terms from 0 to 128 only. Anything else, and a NaN, is counted
// in s.back() and left out of the sum, whose value would be undefined.
KOKKOS_INLINE_FUNCTION double summable(double v, std::int64_t& bad) {
  if (v >= 0.0 && v < 128.0) return v;
  ++bad;
  return 0.0;
}
void require_summable(const std::vector<ExactSum>& s, const char* what) {
  const long long bad = (long long)(s.back().top)*(1LL << 32) + (long long)(s.back().hi);   // allreduce() has split it
  if (bad != 0)
    throw std::runtime_error("cm1k: " + std::string(what) + " is NaN, negative or too large at " + std::to_string(bad) + " points; the run has failed");
}
} // namespace

double Dyncore::dry_mass() const {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const auto rho = m_s.rho;
  const auto rmh = m_g.rmh;
  std::vector<ExactSum> s(2);
  sum_blocks(std::int64_t(ni)*nj, nk, s, [&](int k1, int k2, std::vector<ExactSum>& t) {
    Kokkos::parallel_reduce("dry_mass", box3(1, ni, 1, nj, k1, k2),
      KOKKOS_LAMBDA(int i, int j, int k, std::int64_t& hi, std::int64_t& lo, std::int64_t& bad) {
        ExactSum::add(summable(double(rho(i, j, k)*rmh(k)), bad), hi, lo);
      }, t[0].hi, t[0].lo, t[1].hi);
  });
  allreduce(m_d, s);
  require_summable(s, "the density");
  return s[0].value();
}

double Dyncore::mean_surface_pressure() const {
  const int ni = m_g.b.ni, nj = m_g.b.nj;
  const auto prs = m_s.prs;
  const Real cgs1 = m_g.cgs1, cgs2 = m_g.cgs2, cgs3 = m_g.cgs3;
  std::vector<ExactSum> s(2);
  ExactSum::check_terms(std::int64_t(ni)*nj);
  Kokkos::parallel_reduce("mean_psfc", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j, std::int64_t& hi, std::int64_t& lo, std::int64_t& bad) {
    ExactSum::add(summable(double(cgs1*prs(i, j, 1)+cgs2*prs(i, j, 2)+cgs3*prs(i, j, 3))/1024.0, bad), hi, lo);     // below 128
  }, s[0].hi, s[0].lo, s[1].hi);
  allreduce(m_d, s);
  require_summable(s, "the surface pressure");
  return 1024.0*s[0].value()/(double(m_c.nx)*double(m_c.ny));
}

// apmasscon = 1: uniform change of pp3d that restores the initial dry mass
void Dyncore::conserve_mass() {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const auto rho = m_s.rho, pp3d = m_s.pp3d;
  const auto rmh = m_g.rmh, pi0 = m_g.pi0;
  std::vector<ExactSum> s(3);
  sum_blocks(std::int64_t(ni)*nj, nk, s, [&](int k1, int k2, std::vector<ExactSum>& t) {
    Kokkos::parallel_reduce("apmasscon", box3(1, ni, 1, nj, k1, k2),
      KOKKOS_LAMBDA(int i, int j, int k, std::int64_t& mh, std::int64_t& ml, std::int64_t& ph, std::int64_t& pl, std::int64_t& bad) {
        ExactSum::add(summable(double(rho(i, j, k)*rmh(k)), bad), mh, ml);
        ExactSum::add(summable(double(pi0(k)+pp3d(i, j, k)), bad), ph, pl);
      }, t[0].hi, t[0].lo, t[1].hi, t[1].lo, t[2].hi);
  });
  allreduce(m_d, s);
  require_summable(s, "the density or the pressure");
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

// Domain mean of the water (kg/m2) with the present density: of q and, with dt > 0, dt times its tendencies. The sums are
// exact, so they do not depend on the ranks. Vapour below zero counts in `all` only. Each term is raised by 1, because a tendency can make it negative.
Dyncore::Water Dyncore::water(const FArray4& q, Real dt) const {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk, nqv = m_c.nqv;
  const int l1 = m_c.nql1 > 0 ? m_c.nql1 : 1, l2 = m_c.nql1 > 0 ? m_c.nql2 : 0, i1 = m_c.nqs1 > 0 ? m_c.nqs1 : 1, i2 = m_c.nqs1 > 0 ? m_c.nqs2 : 0;
  const auto rho = m_s.rho;
  const auto qten = m_t.qten;
  const auto rmh = m_g.rmh;
  std::vector<ExactSum> s(3);
  sum_blocks(std::int64_t(ni)*nj, nk, s, [&](int k1, int k2, std::vector<ExactSum>& t) {
    Kokkos::parallel_reduce("water", box3(1, ni, 1, nj, k1, k2),
      KOKKOS_LAMBDA(int i, int j, int k, std::int64_t& ah, std::int64_t& al, std::int64_t& vh, std::int64_t& vl, std::int64_t& bad) {
        const auto at = [&](int n) { return double(q(i, j, k, n))+(dt > 0.0_r ? double(dt)*double(qten(i, j, k, n)) : 0.0); };
        const double mass = double(rho(i, j, k))*double(rmh(k)), qv = at(nqv);
        double qt = qv;
        for (int n = l1; n <= l2; ++n) qt += at(n);
        for (int n = i1; n <= i2; ++n) qt += at(n);
        ExactSum::add(summable(1.0+mass*qt, bad), ah, al);
        ExactSum::add(summable(1.0+mass*Kokkos::fmax(qv, 0.0), bad), vh, vl);
      }, t[0].hi, t[0].lo, t[1].hi, t[1].lo, t[2].hi);
  });
  allreduce(m_d, s);
  require_summable(s, "the water");
  const double columns = double(m_c.nx)*double(m_c.ny), dz = m_c.dz;
  return {(s[0].value()/columns-double(nk))*dz, (s[1].value()/columns-double(nk))*dz};
}

// Vapour times f, at constant temperature and dry density. The copies that finish() takes the microphysics from change by
// the same amounts.
void Dyncore::scale_vapour(double f) {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk, nqv = m_c.nqv;
  const auto pp3d = m_s.pp3d, th3d = m_s.th3d, qpten = m_s.qpten, qtten = m_s.qtten, qvten = m_s.qvten;
  const auto q3d = m_s.q3d;
  const auto th0 = m_g.th0, pi0 = m_g.pi0;
  const Constants c = m_k;
  const bool micro = m_c.ptype >= 1;
  Kokkos::parallel_for("scale_vapour", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const double q = q3d(i, j, k, nqv);
    if (q > 0.0) {
      const double qnew = f*q;
      // e: relative change of the pressure; x = (1+e)**(rd/cp)-1, that of the Exner function, which the potential
      // temperature takes back. Three terms: |e| is below 0.01, and the same bits come out on every machine
      const double a = c.rovcp, e = double(c.rv)*(qnew-q)/(double(c.rd)+double(c.rv)*q);
      const double x = a*e*(1.0+(a-1.0)/2.0*e*(1.0+(a-2.0)/3.0*e));
      const double dpp = (double(pi0(k))+double(pp3d(i, j, k)))*x, dth = -(double(th0(k))+double(th3d(i, j, k)))*x/(1.0+x);
      q3d(i, j, k, nqv) = Real(qnew);
      pp3d(i, j, k) = Real(double(pp3d(i, j, k))+dpp);
      th3d(i, j, k) = Real(double(th3d(i, j, k))+dth);
      if (micro) {
        qpten(i, j, k) = Real(double(qpten(i, j, k))+dpp);     // not pp3d: the mass correction has moved that since
        qtten(i, j, k) = th3d(i, j, k);
        qvten(i, j, k) = q3d(i, j, k, nqv);
      }
    }
  });
}

// fix_water_mass: q is advected with the base-state density, so rho*q is not conserved (docs/reports/18_gate_rce.md).
// The water that the step has made is taken out of the vapour, by one factor for the domain, once it has grown to 1e-5 of
// it: a smaller factor would be lost in single precision.
void Dyncore::conserve_water() {
  constexpr double least = 1.0e-5;
  const Water now = water(m_s.q3d, 0.0_r);
  m_water_made += now.all-m_water_due;
  if (!(std::fabs(m_water_made) <= 0.01*now.vapour))     // also a NaN, or a domain without vapour
    throw std::runtime_error("cm1k: fix_water_mass: the water to take out or put back is more than 1% of the vapour; the run has failed");
  if (std::fabs(m_water_made) <= least*now.vapour) return;
  scale_vapour(1.0-m_water_made/now.vapour);
  pressure_density();
  const double removed = now.all-water(m_s.q3d, 0.0_r).all;
  m_water_made -= removed;
  m_water_removed += removed;
}

void Dyncore::advance(Real dt, int nsound) {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  constexpr int nrkmax = phys::nrkmax;
  if (m_c.apmasscon == 1 && !(m_mass1 > 0.0))
    throw std::runtime_error("cm1k dyncore: apmasscon = 1 needs the initial dry mass (initialize)");
  if (m_c.fix_water_mass) {      // the water that it brings in or takes out would be counted as made
    const auto wprof = m_f.wprof;
    int moving = 0;
    Kokkos::parallel_reduce("no_subsidence", Kokkos::RangePolicy<ExeSpace>(1, nk + 2), KOKKOS_LAMBDA(int k, int& n) { n += wprof(k) != 0.0_r; }, moving);
    if (moving > 0) throw std::runtime_error("cm1k: fix_water_mass cannot be used with large-scale subsidence");
  }

  const std::vector<Levels> before = occupied_levels(dt);
  for (int nrk = 1; nrk <= nrkmax; ++nrk) {
    m_advanced = before;
    for (auto& l : m_advanced) l = l.wider(3*nrk, nk);
    const Real dttmp = dt/Real(nrkmax + 1 - nrk);

    thermo_coefficients();
    h_thv.start();
    if (nrk >= 2) h_uvw.end();
    m_adv.velocities(nrk, m_stage, m_s, m_t, buoy, uten, vten, wten);
    if (nrk >= 2) h_pp.end();
    {
      const auto pi0 = m_g.pi0;
      const auto sadv = this->sadv, pp3d = m_s.pp3d;
      Kokkos::parallel_for("sadv_pi", box3(0, ni + 1, 0, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
        sadv(i, j, k) = pi0(k)+pp3d(i, j, k);
      });
    }
    h_thv.end();

    Sound::Args a;
    a.nrk = nrk; a.nsound = nsound; a.psolver = m_c.psolver; a.dt = dt; a.alph = m_c.alph; a.kdiv = m_c.kdiv; a.cp = m_k.cp;
    a.uten = uten; a.vten = vten; a.wten = wten; a.piadv = sadv; a.thv = t11; a.ppterm = t22; a.ppten = m_t.ppten;
    m_sound.run(a, m_s, m_mean);
    w_boundaries(m_s.w3d);
    h_uvw.start();

    if (nrk >= 2) { h_scal.end(); if (m_c.use_tke()) h_tke.end(); }
    m_adv.theta(nrk, dttmp, m_mean, m_s, m_t, thterm);
    m_adv.moisture(nrk, dttmp, m_mean, m_s, m_t, m_advanced);
    if (m_c.use_tke()) { advance_tke(nrk, dttmp); h_tke.start(); }

    if (nrk < nrkmax) {
      h_pp.start();
      set_scalar_levels(m_advanced);
      h_scal.start();
    } else {
      if (m_c.ptype >= 1) hold_out_diabatic(dt);
      pressure_density();
      if (m_c.apmasscon == 1) {
        conserve_mass();
        pressure_density();
      }
      if (m_c.fix_water_mass) conserve_water();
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
  refresh_levels();
  // where q3d has become zero since the last exchange, the halo must too
  for (size_t n = 0; n < m_now.size(); ++n) m_advanced[n] = m_advanced[n].with(m_now[n]);
  set_scalar_levels(m_advanced);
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
  m_advanced.assign(m_now.size(), Levels{1, nk});   // if finish() is called without advance()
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
  refresh_levels();
  m_advanced.assign(m_now.size(), Levels{1, m_g.b.nk});
  set_scalar_levels(m_advanced);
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
  const Real sum = m_c.cfl_sum;
  double cmax = 0;
  Kokkos::parallel_reduce("courant", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k, double& m) {
    const Real cx = (u(i, j, k)+u(i + 1, j, k))*dtdx;
    const Real cy = (v(i, j, k)+v(i, j + 1, k))*dtdy;
    const Real cz = (w(i, j, k)+w(i, j, k + 1))*dtdz*mh(k);
    double c = Kokkos::sqrt( (cx*cx+cy*cy)+cz*cz );
    if (sum > 0.0_r) c = Kokkos::fmax(c, double(((Kokkos::fabs(cx)+Kokkos::fabs(cy))+Kokkos::fabs(cz))/sum));   // of two NaN: NaN
    if (c != c) c = Kokkos::Experimental::infinity_v<double>;
    if (c > m) m = c;
  }, Kokkos::Max<double>(cmax));
  return allreduce_max(m_d, cmax);
}

double Dyncore::courant_sum(Real dt) const {
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const Real dtdx = 0.5_r*dt*m_g.rdx, dtdy = 0.5_r*dt*m_g.rdy, dtdz = 0.5_r*dt*m_g.rdz;
  const auto u = m_s.ua, v = m_s.va, w = m_s.wa;
  const auto mh = m_g.mh;
  double cmax = 0;
  Kokkos::parallel_reduce("courant_sum", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k, double& m) {
    const Real cx = (u(i, j, k)+u(i + 1, j, k))*dtdx;
    const Real cy = (v(i, j, k)+v(i, j + 1, k))*dtdy;
    const Real cz = (w(i, j, k)+w(i, j, k + 1))*dtdz*mh(k);
    const double c = (Kokkos::fabs(cx)+Kokkos::fabs(cy))+Kokkos::fabs(cz);
    if (c > m) m = c;
  }, Kokkos::Max<double>(cmax));
  return allreduce_max(m_d, cmax);
}

} // namespace cm1k
