// Port of adv.F (advs, advu, advv, advw), pdef.F and wsub (adv_routines.F).
// See cm1k_adv.hpp for what is supported.
#include "dynamics/cm1k_adv.hpp"
#include "dynamics/cm1k_flux.hpp"
#include "share/cm1k_constants.hpp"

#include <stdexcept>

namespace cm1k {

using flux::Line;
using flux::max2;
using flux::hface;
using flux::vface_flx5;
using flux::vface_weno5;

void DynScratch::allocate(const Bounds& b) {
  auto a = [&](const char* n) { return FArray3(n, {b.ib, b.jb, b.kb}, {b.ie, b.je, b.ke + 1}); };
  w1 = a("dyn_w1"); w2 = a("dyn_w2"); w3 = a("dyn_w3"); w4 = a("dyn_w4");
  w5 = a("dyn_w5"); w6 = a("dyn_w6"); w7 = a("dyn_w7"); w8 = a("dyn_w8");
}

Advection::Advection(const Config& c, const Decomp& d, const Grid& g, const Forcing& f, const DynScratch& w)
  : m_c(c), m_g(g), m_wprof(f.wprof),
    dumx(w.w1), dumy(w.w2), dumz(w.w3), advx(w.w4), advy(w.w5), advz(w.w6), subs(w.w7), dumzs(w.w8),
    m_pdhalo("pdef", d, {HaloField{w.w1, Stagger::C, 2, kWE, 1, g.b.nk}, HaloField{w.w2, Stagger::C, 2, kSN, 1, g.b.nk}})
{
  if (g.b.nk < 5) throw std::runtime_error("cm1k advection: nk must be at least 5");
}

namespace {

bool use_weno(int advweno, int nrk) { return advweno == 1 || (advweno == 2 && nrk == phys::nrkmax); }

// Mass redistribution of pdefx2/pdefy2/pdefz, written as a gather: the
// Fortran scatters from each negative point s to s-1, s and s+1 in
// increasing s order, so the target t receives (in this order) the
// contribution of source t-1, then t, then t+1. Starting from 0.0 and
// adding in the same order gives the same bits. Returns whether t changes.
KOKKOS_FORCEINLINE_FUNCTION bool pdef_gather(const Line& d, Real& mass) {
  bool flag = false;
  mass = 0.0_r;
  for (int n = -1; n <= 1; ++n) {   // source at offset n from the target
    const Real dn = d(n);
    if (dn < 0.0_r) {
      const Real foo1 = max2(0.0_r, d(n - 1));
      const Real foo2 = max2(0.0_r, d(n + 1));
      if (foo1 + foo2 > smeps) {
        const Real foo3 = max2(dn, -(foo1+foo2))/(foo1+foo2);
        if (n == -1) {        // target is the source's upper neighbour
          mass = mass+foo2*foo3;
          if (d(0) > smeps) flag = true;
        } else if (n == 0) {
          mass = mass-(foo1+foo2)*foo3;
          flag = true;
        } else {              // target is the source's lower neighbour
          mass = mass+foo1*foo3;
          if (d(0) > smeps) flag = true;
        }
      }
    }
  }
  return flag;
}

// Free functions hold the kernels (nvcc does not accept device lambdas in
// private member functions).

template <bool W>
void flux_s_h(const Bounds& b, bool pdef, double weps, const MassFlux& f, const FArray3& s,
              const FArray3& dumx, const FArray3& dumy) {
  const auto rru = f.rru, rrv = f.rrv;
  Kokkos::parallel_for("hadv_s", box3(1, b.ni + 1, 1, b.nj + 1, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    dumx(i, j, k) = hface<W>(rru(i, j, k), Line{s, i - 1, j, k, 1, 0, 0}, weps, pdef);
    dumy(i, j, k) = hface<W>(rrv(i, j, k), Line{s, i, j - 1, k, 0, 1, 0}, weps, pdef);
  });
}

template <bool W>
KOKKOS_FORCEINLINE_FUNCTION Real vface(Real vel, const Line& l, int L, int lo, int hi, Real lin, double weps,
                                       bool skip_zero = false) {
  if constexpr (W) return vface_weno5(vel, l, L, lo, hi, lin, weps, skip_zero);
  else return vface_flx5(vel, l, L, lo, hi, lin);
}

template <bool W>
void flux_s_v(const Grid& g, bool pdefweno, double weps, const MassFlux& f, const FArray3& s, const FArray3& dumz) {
  const auto rrw = f.rrw;
  const auto c1 = g.c1, c2 = g.c2;
  const int nk = g.b.nk;
  Kokkos::parallel_for("vadv_s", box3(1, g.b.ni, 1, g.b.nj, 2, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real vel = rrw(i, j, k);
    const Real lin = vel*(c1(k)*s(i, j, k - 1)+c2(k)*s(i, j, k));
    dumz(i, j, k) = vface<W>(vel, Line{s, i, j, k - 1, 0, 0, 1}, k - 1, 1, nk, lin, weps, pdefweno);
  });
}

template <bool W>
void flux_u(const Grid& g, double weps, const MassFlux& f, const FArray3& a,
            const FArray3& dumx, const FArray3& dumy, const FArray3& dumz) {
  const auto rru = f.rru, rrv = f.rrv, rrw = f.rrw;
  const auto c2 = g.c2;
  const int ni = g.b.ni, nj = g.b.nj, nk = g.b.nk;
  Kokkos::parallel_for("hadv_u", box3(0, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real ubar = 0.5_r*(rru(i, j, k)+rru(i + 1, j, k));
    dumx(i, j, k) = hface<W>(ubar, Line{a, i, j, k, 1, 0, 0}, weps);
    if (i >= 1) {
      const Real vbar = 0.5_r*(rrv(i, j, k)+rrv(i - 1, j, k));
      dumy(i, j, k) = hface<W>(vbar, Line{a, i, j - 1, k, 0, 1, 0}, weps);
    }
  });
  Kokkos::parallel_for("vadv_u", box3(1, ni + 1, 1, nj, 2, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real wbar = 0.5_r*(rrw(i, j, k)+rrw(i - 1, j, k));
    const Real cc2 = c2(k), cc1 = 1.0_r-cc2;
    const Real lin = wbar*(cc1*a(i, j, k - 1)+cc2*a(i, j, k));
    dumz(i, j, k) = vface<W>(wbar, Line{a, i, j, k - 1, 0, 0, 1}, k - 1, 1, nk, lin, weps);
  });
}

template <bool W>
void flux_v(const Grid& g, double weps, const MassFlux& f, const FArray3& a,
            const FArray3& dumx, const FArray3& dumy, const FArray3& dumz) {
  const auto rru = f.rru, rrv = f.rrv, rrw = f.rrw;
  const auto c2 = g.c2;
  const int ni = g.b.ni, nj = g.b.nj, nk = g.b.nk;
  Kokkos::parallel_for("hadv_v", box3(1, ni + 1, 0, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    if (j >= 1) {
      const Real ubar = 0.5_r*(rru(i, j, k)+rru(i, j - 1, k));
      dumx(i, j, k) = hface<W>(ubar, Line{a, i - 1, j, k, 1, 0, 0}, weps);
    }
    const Real vbar = 0.5_r*(rrv(i, j, k)+rrv(i, j + 1, k));
    dumy(i, j, k) = hface<W>(vbar, Line{a, i, j, k, 0, 1, 0}, weps);
  });
  Kokkos::parallel_for("vadv_v", box3(1, ni, 1, nj + 1, 2, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real wbar = 0.5_r*(rrw(i, j, k)+rrw(i, j - 1, k));
    const Real cc2 = c2(k), cc1 = 1.0_r-cc2;
    const Real lin = wbar*(cc1*a(i, j, k - 1)+cc2*a(i, j, k));
    dumz(i, j, k) = vface<W>(wbar, Line{a, i, j, k - 1, 0, 0, 1}, k - 1, 1, nk, lin, weps);
  });
}

template <bool W>
void flux_w(const Grid& g, double weps, const MassFlux& f, const FArray3& a,
            const FArray3& dumx, const FArray3& dumy, const FArray3& dumz) {
  const auto rru = f.rru, rrv = f.rrv, rrw = f.rrw;
  const auto c2 = g.c2;
  const int ni = g.b.ni, nj = g.b.nj, nk = g.b.nk;
  Kokkos::parallel_for("hadv_w", box3(1, ni + 1, 1, nj + 1, 2, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real cc2 = c2(k), cc1 = 1.0_r-cc2;
    const Real ubar = cc2*rru(i, j, k)+cc1*rru(i, j, k - 1);
    const Real vbar = cc2*rrv(i, j, k)+cc1*rrv(i, j, k - 1);
    dumx(i, j, k) = hface<W>(ubar, Line{a, i - 1, j, k, 1, 0, 0}, weps);
    dumy(i, j, k) = hface<W>(vbar, Line{a, i, j - 1, k, 0, 1, 0}, weps);
  });
  // fluxes at s levels, between w levels k and k+1
  Kokkos::parallel_for("vadv_w", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real wbar = 0.5_r*(rrw(i, j, k)+rrw(i, j, k + 1));
    const Real lin = wbar*0.5_r*(a(i, j, k)+a(i, j, k + 1));
    dumz(i, j, k) = vface<W>(wbar, Line{a, i, j, k, 0, 0, 1}, k, 1, nk + 1, lin, weps);
  });
}

void wsub_kernels(const Grid& g, int ix, int jy, const FArray3& a, Real weps, const FArray1& wprof,
                  const FArray3& dumz, const FArray3& subs) {
  const int nk = g.b.nk;
  const Real rdz = g.rdz;
  const auto c1 = g.c1, c2 = g.c2, mh = g.mh, rr0 = g.rr0, rf0 = g.rf0;
  using flux::upstrpd;
  Kokkos::parallel_for("wsub_flux", box3(1, ix, 1, jy, 1, nk + 1), KOKKOS_LAMBDA(int i, int j, int k) {
    Real d = 0.0_r;
    if (k > 1 && k <= nk) {
      if (k < nk && wprof(k) <= 0.0_r) {
        d = rf0(k)*wprof(k)*upstrpd(a(i, j, k + 1), a(i, j, k), a(i, j, k - 1), weps);
      } else if (k == 2 || k == nk) {
        d = rf0(k)*wprof(k)*(c1(k)*a(i, j, k - 1)+c2(k)*a(i, j, k));
      } else {
        d = rf0(k)*wprof(k)*upstrpd(a(i, j, k - 2), a(i, j, k - 1), a(i, j, k), weps);
      }
    }
    dumz(i, j, k) = d;
  });
  Kokkos::parallel_for("wsub_ten", box3(1, ix, 1, jy, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real div = (rf0(k + 1)*wprof(k + 1)-rf0(k)*wprof(k))*rdz*mh(k);
    subs(i, j, k) = ( -(dumz(i, j, k + 1)-dumz(i, j, k))*rdz*mh(k)
                      +a(i, j, k)*div )*rr0(k);
  });
}

} // namespace

void Advection::wsub(int ix, int jy, const FArray3& a, double weps) {
  wsub_kernels(m_g, ix, jy, a, Real(weps), m_wprof, dumzs, subs);
}

//------------------------------------------------------------------------------
// advs
//------------------------------------------------------------------------------

void Advection::advs(int nrk, const ScalarOpts& o, Real dt, const MassFlux& f, const FArray3& s0, const FArray3& s,
                     const FArray3& sten)
{
  const auto& b = m_g.b;
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  const Real rdx = m_g.rdx, rdy = m_g.rdy, rdz = m_g.rdz;
  const auto mh = m_g.mh, rho0 = m_g.rho0, rr0 = m_g.rr0;
  const auto rru = f.rru, rrv = f.rrv, rrw = f.rrw, divx = f.divx;
  const auto dumx = this->dumx, dumy = this->dumy, dumz = this->dumz;
  const auto advx = this->advx, advy = this->advy, advz = this->advz;
  const bool doweno = use_weno(m_c.advwenos, nrk);
  const bool pdef = o.pdef;

  if (doweno) flux_s_h<true>(b, pdef, o.weps, f, s, dumx, dumy);
  else        flux_s_h<false>(b, pdef, o.weps, f, s, dumx, dumy);

  Kokkos::parallel_for("advs_hadv", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    advx(i, j, k) = -(dumx(i + 1, j, k)-dumx(i, j, k))*rdx;
    advy(i, j, k) = -(dumy(i, j + 1, k)-dumy(i, j, k))*rdy;
  });

  if (pdef) {
    // pdefx1, pdefy1: mass after each directional update
    Kokkos::parallel_for("pdefxy1", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      dumx(i, j, k) = rho0(k)*s0(i, j, k)+dt*( advx(i, j, k)
                     +s(i, j, k)*(rru(i + 1, j, k)-rru(i, j, k))*rdx );
      dumy(i, j, k) = rho0(k)*s0(i, j, k)+dt*( advy(i, j, k)
                     +s(i, j, k)*(rrv(i, j + 1, k)-rrv(i, j, k))*rdy );
    });
    m_pdhalo.start();
  }

  if (doweno) flux_s_v<true>(m_g, o.pdefweno, o.weps, f, s, dumz);
  else        flux_s_v<false>(m_g, o.pdefweno, o.weps, f, s, dumz);

  Kokkos::parallel_for("advs_vadv", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    if (k == 1)       advz(i, j, k) = -dumz(i, j, 2)*rdz*mh(1);
    else if (k == nk) advz(i, j, k) = +dumz(i, j, nk)*rdz*mh(nk);
    else              advz(i, j, k) = -(dumz(i, j, k + 1)-dumz(i, j, k))*rdz*mh(k);
  });

  // large-scale subsidence: added to advz so that pdefz includes it
  if (m_c.dolsw) {
    wsub(ni, nj, s, o.weps);
    const auto subs = this->subs;
    Kokkos::parallel_for("advs_subs", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      advz(i, j, k) = advz(i, j, k)+subs(i, j, k)*rho0(k);
    });
  }

  if (pdef) {
    const Real rdt = 1.0_r/dt;
    // pdefz; dum(0) = dum(nk+1) = 0 are never sources
    Kokkos::parallel_for("pdefz1", box3(1, ni, 1, nj, 0, nk + 1), KOKKOS_LAMBDA(int i, int j, int k) {
      if (k == 0 || k == nk + 1) dumz(i, j, k) = 0.0_r;
      else dumz(i, j, k) = rho0(k)*s0(i, j, k)+dt*( advz(i, j, k)
                          +s(i, j, k)*(rrw(i, j, k + 1)-rrw(i, j, k))*rdz*mh(k) );
    });
    Kokkos::parallel_for("pdefz2", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      Real mass;
      if (pdef_gather(Line{dumz, i, j, k, 0, 0, 1}, mass))
        advz(i, j, k) = (dumz(i, j, k)+mass-rho0(k)*s0(i, j, k))*rdt
                       -s(i, j, k)*(rrw(i, j, k + 1)-rrw(i, j, k))*rdz*mh(k);
    });
    m_pdhalo.end();
    // pdefx2, pdefy2
    Kokkos::parallel_for("pdefxy2", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      Real mass;
      if (pdef_gather(Line{dumx, i, j, k, 1, 0, 0}, mass))
        advx(i, j, k) = (dumx(i, j, k)+mass-rho0(k)*s0(i, j, k))*rdt
                       -s(i, j, k)*(rru(i + 1, j, k)-rru(i, j, k))*rdx;
      if (pdef_gather(Line{dumy, i, j, k, 0, 1, 0}, mass))
        advy(i, j, k) = (dumy(i, j, k)+mass-rho0(k)*s0(i, j, k))*rdt
                       -s(i, j, k)*(rrv(i, j + 1, k)-rrv(i, j, k))*rdy;
    });
  }

  Kokkos::parallel_for("advs_sten", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    sten(i, j, k) = sten(i, j, k)+( (advx(i, j, k)+advy(i, j, k))+advz(i, j, k)
                                   +s(i, j, k)*divx(i, j, k) )*rr0(k);
  });
}

//------------------------------------------------------------------------------
// advu, advv, advw
//------------------------------------------------------------------------------

void Advection::advu(int nrk, const MassFlux& f, const FArray3& u3d, const FArray3& uten)
{
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const Real rdx = m_g.rdx, rdy = m_g.rdy, rdz = m_g.rdz;
  const auto mh = m_g.mh, rr0 = m_g.rr0;
  const auto divx = f.divx;
  const auto dumx = this->dumx, dumy = this->dumy, dumz = this->dumz;
  const double weps = double(100.0_r*phys::epsilon);

  if (use_weno(m_c.advwenov, nrk)) flux_u<true>(m_g, weps, f, u3d, dumx, dumy, dumz);
  else                             flux_u<false>(m_g, weps, f, u3d, dumx, dumy, dumz);

  Kokkos::parallel_for("advu_ten", box3(1, ni + 1, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real ax = -(dumx(i, j, k)-dumx(i - 1, j, k))*rdx;
    const Real ay = -(dumy(i, j + 1, k)-dumy(i, j, k))*rdy;
    Real az;
    if (k == 1)       az = -dumz(i, j, k + 1)*rdz*mh(k);
    else if (k == nk) az = +dumz(i, j, k)*rdz*mh(k);
    else              az = -(dumz(i, j, k + 1)-dumz(i, j, k))*rdz*mh(k);
    uten(i, j, k) = uten(i, j, k)+( (ax+ay)+az
                   +u3d(i, j, k)*0.5_r*(divx(i, j, k)+divx(i - 1, j, k)) )*rr0(k);
  });
  if (m_c.dolsw) {
    wsub(ni + 1, nj, u3d, weps);
    const auto subs = this->subs;
    Kokkos::parallel_for("advu_subs", box3(1, ni + 1, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      uten(i, j, k) = uten(i, j, k)+subs(i, j, k);
    });
  }
}

void Advection::advv(int nrk, const MassFlux& f, const FArray3& v3d, const FArray3& vten)
{
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const Real rdx = m_g.rdx, rdy = m_g.rdy, rdz = m_g.rdz;
  const auto mh = m_g.mh, rr0 = m_g.rr0;
  const auto divx = f.divx;
  const auto dumx = this->dumx, dumy = this->dumy, dumz = this->dumz;
  const double weps = double(100.0_r*phys::epsilon);

  if (use_weno(m_c.advwenov, nrk)) flux_v<true>(m_g, weps, f, v3d, dumx, dumy, dumz);
  else                             flux_v<false>(m_g, weps, f, v3d, dumx, dumy, dumz);

  Kokkos::parallel_for("advv_ten", box3(1, ni, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real ax = -(dumx(i + 1, j, k)-dumx(i, j, k))*rdx;
    const Real ay = -(dumy(i, j, k)-dumy(i, j - 1, k))*rdy;
    Real az;
    if (k == 1)       az = -dumz(i, j, k + 1)*rdz*mh(k);
    else if (k == nk) az = +dumz(i, j, k)*rdz*mh(k);
    else              az = -(dumz(i, j, k + 1)-dumz(i, j, k))*rdz*mh(k);
    vten(i, j, k) = vten(i, j, k)+( (ax+ay)+az
                   +v3d(i, j, k)*0.5_r*(divx(i, j, k)+divx(i, j - 1, k)) )*rr0(k);
  });
  if (m_c.dolsw) {
    wsub(ni, nj + 1, v3d, weps);
    const auto subs = this->subs;
    Kokkos::parallel_for("advv_subs", box3(1, ni, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      vten(i, j, k) = vten(i, j, k)+subs(i, j, k);
    });
  }
}

void Advection::advw(int nrk, const MassFlux& f, const FArray3& w3d, const FArray3& wten, int advweno)
{
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const Real rdx = m_g.rdx, rdy = m_g.rdy, rdz = m_g.rdz;
  const auto mf = m_g.mf, c1 = m_g.c1, c2 = m_g.c2, rrf0 = m_g.rrf0;
  const auto divx = f.divx;
  const auto dumx = this->dumx, dumy = this->dumy, dumz = this->dumz;
  const double weps = double(100.0_r*phys::epsilon);

  if (use_weno(advweno, nrk)) flux_w<true>(m_g, weps, f, w3d, dumx, dumy, dumz);
  else                        flux_w<false>(m_g, weps, f, w3d, dumx, dumy, dumz);

  Kokkos::parallel_for("advw_ten", box3(1, ni, 1, nj, 2, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real ax = -(dumx(i + 1, j, k)-dumx(i, j, k))*rdx;
    const Real ay = -(dumy(i, j + 1, k)-dumy(i, j, k))*rdy;
    const Real az = -(dumz(i, j, k)-dumz(i, j, k - 1))*rdz*mf(k);
    wten(i, j, k) = wten(i, j, k)+( (ax+ay)+az
                   +w3d(i, j, k)*(c2(k)*divx(i, j, k)+c1(k)*divx(i, j, k - 1)) )*rrf0(k);
  });
}

} // namespace cm1k
