#include "turbulence/cm1k_sgs.hpp"

#include "driver/cm1k_model.hpp"
#include "share/cm1k_saturation.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cm1k {

// The Fortran's vertical solvers can blend an explicit part with the weight
// vibeta = 1 - vialpha; constants.F fixes vialpha = 1 (backward Euler), so
// those terms are zero and left out here.

namespace {

// Model constants that depend on time (turb.F, "ramp up sgs turbulence near
// beginning of simulation").
struct TkeConstants { Real cme, ce1, ce2; };
TkeConstants tke_constants(const Config& c, Real rtime) {
  using namespace phys;
  Real turbfac = 1.0_r;
  if (c.sgs.ramp_sgs == 1) {
    turbfac = (rtime-0.0_r)/c.sgs.ramp_time;
    turbfac = std::max(0.0_r, turbfac);
    turbfac = std::min(1.0_r, turbfac);
  }
  TkeConstants k{};
  k.cme = std::max(0.001_r, turbfac*c_m);
  k.ce1 = k.cme*c_l*c_l*(1.0_r/ri_c-1.0_r);
  k.ce2 = std::max(0.0_r, k.cme*pi*pi-k.ce1);
  return k;
}

// Moist squared Brunt-Vaisala frequency at w level k (calcnm).
struct BruntVaisala {
  Constants c;
  Real rdz;
  int nqv, nqc, nqi, nql1, nql2, nqs1, nqs2;
  bool ice;
  FArray1 c1, c2, mf, th0, pi0;
  FArray3 tha, ppi, prs;
  FArray4 qa;

  struct Level { Real t, thv, qt, qvci; };

  KOKKOS_INLINE_FUNCTION Level level(int i, int j, int k) const {
    Level l;
    const Real qv = qa(i, j, k, nqv), th = th0(k)+tha(i, j, k);
    l.qvci = qv;
    if (nqc > 0) l.qvci = l.qvci+qa(i, j, k, nqc);
    if (ice) l.qvci = l.qvci+qa(i, j, k, nqi);
    Real qt = qv;
    if (nql1 > 0) for (int n = nql1; n <= nql2; ++n) qt = qt+qa(i, j, k, n);
    if (ice) for (int n = nqs1; n <= nqs2; ++n) qt = qt+qa(i, j, k, n);
    l.qt = qt;
    l.t = th*(pi0(k)+ppi(i, j, k));
    l.thv = th*(1.0_r+c.reps*qv)/(1.0_r+qt);
    return l;
  }

  // saturated N2 for one phase: latent heat lh, d(es)/dT/es-like factor drdt
  KOKKOS_INLINE_FUNCTION Real saturated(const Level& a, const Level& b, int k, Real tavg, Real qtavg, Real qvs,
                                        Real cpml, Real lh, Real drdt) const {
    const Real gamma = c.g*(1.0_r+qtavg)*(1.0_r+lh*qvs/(c.rd*tavg))/(cpml+lh*drdt);
    return c.g*( ( libm::log(a.t/b.t)*rdz*mf(k)
                   +gamma/tavg )*(1.0_r+tavg*drdt/(c.eps+qvs))
                 -libm::log((1.0_r+a.qt)/(1.0_r+b.qt))*rdz*mf(k) );
  }

  // a: level k, b: level k-1
  KOKKOS_INLINE_FUNCTION Real operator()(int i, int j, int k, const Level& a, const Level& b) const {
    constexpr Real nmsat = 1.0e-10_r;
    const Real pavg = c1(k)*prs(i, j, k - 1)+c2(k)*prs(i, j, k);
    const Real tavg = c1(k)*b.t+c2(k)*a.t;
    const Real qtavg = c1(k)*b.qt+c2(k)*a.qt;
    const Real qvci = c1(k)*b.qvci+c2(k)*a.qvci;
    auto liquid = [&](Real qvs, Real cpml) {
      const Real x = tavg-29.65_r;
      return saturated(a, b, k, tavg, qtavg, qvs, cpml, c.lv1-c.lv2*tavg, 17.67_r*(273.15_r-29.65_r)*qvs/(x*x));
    };
    auto frozen = [&](Real qvs, Real cpml) {
      const Real x = tavg-7.66_r;
      return saturated(a, b, k, tavg, qtavg, qvs, cpml, c.ls1-c.ls2*tavg, 21.8745584_r*(273.15_r-7.66_r)*qvs/(x*x));
    };
    if (!ice || tavg >= 273.15_r) {
      const Real qvs = rslf(pavg, tavg, c.eps);
      const Real ql = Kokkos::fmax( qvci-qvs, 0.0_r );
      if (ql > nmsat) {
        const Real qv = Kokkos::fmax( qvci-ql, 0.0_r );
        return liquid(qvs, c.cp+c.cpv*qv+c.cpl*ql);
      }
    } else if (tavg <= 233.15_r) {
      const Real qvs = rsif(pavg, tavg, c.eps);
      const Real qi = Kokkos::fmax( qvci-qvs, 0.0_r );
      if (qi > nmsat) {
        const Real qv = Kokkos::fmax( qvci-qi, 0.0_r );
        return frozen(qvs, c.cp+c.cpv*qv+c.cpi*qi);
      }
    } else {
      const Real ff = (tavg-233.15_r)/(273.15_r-233.15_r);
      const Real qvsl = rslf(pavg, tavg, c.eps), qvsi = rsif(pavg, tavg, c.eps);
      const Real qvs = ff*qvsl+(1.0_r-ff)*qvsi;
      const Real qi = Kokkos::fmax( 0.0_r, (1.0_r-ff)*(qvci-qvs) );
      const Real ql = Kokkos::fmax( 0.0_r, ff*(qvci-qvs) );
      if ((ql+qi) > nmsat) {
        const Real qv = Kokkos::fmax( 0.0_r, qvci-ql-qi );
        const Real cpml = c.cp+c.cpv*qv+c.cpl*ql+c.cpi*qi;
        return ff*liquid(qvsl, cpml)+(1.0_r-ff)*frozen(qvsi, cpml);
      }
    }
    return c.g*libm::log(a.thv/b.thv)*rdz*mf(k);        // subsaturated
  }
};

// Squared deformation 2 S_ij S_ij at w level k (calcdef): the squares of rho S_ij
// where the strain rates are, averaged to the w level. defv has S13 and S23,
// defh the others; s33_to_v moves S33 to defv.
struct Deformation {
  Real rdx, rdy, rdz;
  FArray3 ua, va, wa, rho, rf;
  FArray1 mh, mf, c1, c2;
  bool s33_to_v;

  KOKKOS_INLINE_FUNCTION void operator()(int i, int j, int k, Real& defv, Real& defh) const {
    auto sq = [](Real x) { return x*x; };
    // order of operations as in calcdef
    auto s11 = [&](int kk) { return sq(rho(i, j, kk)*(ua(i + 1, j, kk)-ua(i, j, kk))*rdx); };
    auto s22 = [&](int kk) { return sq(rho(i, j, kk)*(va(i, j + 1, kk)-va(i, j, kk))*rdy); };
    auto s33 = [&](int kk) { return sq(rho(i, j, kk)*(wa(i, j, kk + 1)-wa(i, j, kk))*(rdz*mh(kk))); };
    auto s12 = [&](int ii, int jj, int kk) {
      return sq(0.5_r*( (ua(ii, jj, kk)-ua(ii, jj - 1, kk))*rdy+(va(ii, jj, kk)-va(ii - 1, jj, kk))*rdx )
                *0.25_r*( (rho(ii - 1, jj - 1, kk)+rho(ii, jj, kk))+(rho(ii - 1, jj, kk)+rho(ii, jj - 1, kk)) ));
    };
    auto corners = [&](int kk) {
      return (s12(i, j, kk)+s12(i + 1, j + 1, kk))+(s12(i, j + 1, kk)+s12(i + 1, j, kk));
    };
    auto s13 = [&](int ii) {
      return sq(0.5_r*( (wa(ii, j, k)-wa(ii - 1, j, k))*rdx+(ua(ii, j, k)-ua(ii, j, k - 1))*rdz*mf(k) )
                *0.5_r*( rf(ii - 1, j, k)+rf(ii, j, k) ));
    };
    auto s23 = [&](int jj) {
      return sq(0.5_r*( (wa(i, jj, k)-wa(i, jj - 1, k))*rdy+(va(i, jj, k)-va(i, jj, k - 1))*rdz*mf(k) )
                *0.5_r*( rf(i, jj - 1, k)+rf(i, jj, k) ));
    };
    const Real tmp11 = c1(k)*s11(k - 1)+c2(k)*s11(k);
    const Real tmp22 = c1(k)*s22(k - 1)+c2(k)*s22(k);
    const Real tmp33 = c1(k)*s33(k - 1)+c2(k)*s33(k);
    const Real tmp12 = 0.25_r*( c1(k)*corners(k - 1)+c2(k)*corners(k) );
    const Real tmp13 = 0.5_r*( s13(i)+s13(i + 1) );
    const Real tmp23 = 0.5_r*( s23(j)+s23(j + 1) );
    const Real rrf = 1.0_r/sq(rf(i, j, k));
    defv = 4.0_r*( tmp13+tmp23 )*rrf;
    if (s33_to_v) defv = defv+2.0_r*tmp33*rrf;
    defh = ( 2.0_r*( s33_to_v ? tmp11+tmp22 : (tmp11+tmp22)+tmp33 )+4.0_r*tmp12 )*rrf;
  }
};
Deformation deformation(Model& m, bool s33_to_v) {
  const auto& g = m.grid();
  const auto& s = m.state();
  return {g.rdx, g.rdy, g.rdz, s.ua, s.va, s.wa, s.rho, s.rf, g.mh, g.mf, g.c1, g.c2, s33_to_v};
}

BruntVaisala brunt_vaisala(Model& m) {
  const auto& cfg = m.config();
  const auto& g = m.grid();
  const auto& s = m.state();
  BruntVaisala bv;
  bv.c = m.constants(); bv.rdz = g.rdz;
  bv.nqv = cfg.nqv; bv.nqc = cfg.nqc; bv.nqi = cfg.nqs1; bv.nql1 = cfg.nql1; bv.nql2 = cfg.nql2;
  bv.nqs1 = cfg.nqs1; bv.nqs2 = cfg.nqs2; bv.ice = cfg.nqs1 > 0;
  bv.c1 = g.c1; bv.c2 = g.c2; bv.mf = g.mf; bv.th0 = g.th0; bv.pi0 = g.pi0;
  bv.tha = s.tha; bv.ppi = s.ppi; bv.prs = s.prs; bv.qa = s.qa;
  return bv;
}

constexpr Real kSmagPrinv = 1.0_r/(1.0_r/3.00_r);   // turbsmag: inverse of the sub-grid Prandtl number 1/3

} // namespace

void Sgs::initialize(Model& m) {
  const auto& c = m.config();
  const auto& g = m.grid();
  const auto& b = g.b;
  m_smag = c.use_smagorinsky();
  if (!m_f.kmh.is_allocated()) {
    auto a = [&](const char* n, int ek) { return FArray3(n, {b.ib, b.jb, b.kb}, {b.ie, b.je, b.ke + ek}); };
    auto& f = m_f;
    f.kmh = a("kmh", 1); f.khh = a("khh", 1);
    if (c.sgs.tconfig == 1) { f.kmv = f.kmh; f.khv = f.khh; }
    else { f.kmv = a("kmv", 1); f.khv = a("khv", 1); }
    f.t11 = a("t11", 0); f.t12 = a("t12", 0); f.t13 = a("t13", 0);
    f.t22 = a("t22", 0); f.t23 = a("t23", 0); f.t33 = a("t33", 0);
    if (!m_smag) f.tkesrc = a("tkesrc", 1);
    auto& r = m.fields();
    r.add("kmh", f.kmh, Stagger::W); r.add("kmv", f.kmv, Stagger::W);
    r.add("khh", f.khh, Stagger::W); r.add("khv", f.khv, Stagger::W);
    r.add("t11", f.t11); r.add("t12", f.t12); r.add("t13", f.t13);
    r.add("t22", f.t22); r.add("t23", f.t23); r.add("t33", f.t33);
    if (!m_smag) r.add("tkesrc", f.tkesrc, Stagger::W);
    m_heat = c.idiss == 1;
    if (m_heat || m_keep) { f.dissten = a("dissten", 1); r.add("dissten", f.dissten, Stagger::W); }
    if (m_keep) {
      f.nm = a("nm", 1); f.lenscl = a("lenscl", 1); f.epst = a("epst", 1);
      for (const auto& x : {f.nm, f.lenscl, f.epst}) r.add(x.label(), x, Stagger::W);
    }
    // level 1 is computed in the halo too, level nk+1 is always zero
    std::vector<HaloField> h{HaloField{f.kmh, Stagger::W, 1, kAll, 2, b.nk}, HaloField{f.khh, Stagger::W, 1, kFaces, 2, b.nk}};
    if (c.sgs.tconfig == 2) {
      h.push_back(HaloField{f.kmv, Stagger::W, 1, kAll, 2, b.nk});
      h.push_back(HaloField{f.khv, Stagger::W, 1, kFaces, 2, b.nk});
    }
    m_halo = HaloExchange("eddy_viscosity", m.decomp(), std::move(h));
    m_grdscl = FArray1("grdscl", {b.kb}, {b.ke + 1});
    m_rgrdscl = FArray1("rgrdscl", {b.kb}, {b.ke + 1});
    m_thoff = FArray1("thoff", {b.kb}, {b.ke});
  }
  // the grid may have changed since the last start
  const auto rmf = g.rmf.to_host(), th0 = g.th0.to_host();
  auto gs = m_grdscl.to_host(), rgs = m_rgrdscl.to_host(), off = m_thoff.to_host();
  for (int k = 2; k <= b.nk; ++k) {
    gs(k) = c.sgs.tconfig == 1 ? pow_pos(((g.dx*g.dy)*(g.dz*rmf(k))), 0.33333333_r) : g.dz*rmf(k);
    rgs(k) = 1.0_r/gs(k);
  }
  for (int k = 1; k <= b.nk; ++k) off(k) = th0(k)-phys::th0r;
  m_grdscl.deep_copy_from(gs);
  m_rgrdscl.deep_copy_from(rgs);
  m_thoff.deep_copy_from(off);
  m_lenh = std::sqrt(g.dx*g.dy);

  if (c.bbc == 3)
    for (const char* n : {"ust", "znt", "u1", "v1", "s1", "thflux", "qvflux"})
      if (!m.fields().f2.count(n)) throw std::runtime_error("cm1k: add the surface process before the sub-grid scheme");
  diagnose(m);          // also after a restart: everything here follows from the state
}

// All of it follows from the state and the surface fields: initialize() ends
// with diagnose(), so nothing is stored (11 three-dimensional fields).
void Sgs::restart_fields(RestartFields& r) {
  for (const char* n : {"kmh", "kmv", "khh", "khv", "t11", "t12", "t13", "t22", "t23", "t33"}) r.derived(n);
  if (!m_smag) r.derived("tkesrc");
  if (m_heat || m_keep) r.derived("dissten");
  if (m_keep) for (const char* n : {"nm", "lenscl", "epst"}) r.derived(n);
}

void Sgs::diagnose(Model& m) {
  if (m_smag) viscosity_smagorinsky(m); else viscosity(m);
  m_halo.exchange();
  if (m_smag) lower_boundary_smagorinsky(m); else lower_boundary(m);
  stresses(m);
  surface_stress(m);
  shear_production(m);
  if (m.config().tke_shear == 1) shear_production_strain(m);
}

//===========================================================================
// calcnm and tkekm: length scale, eddy viscosities, buoyancy and dissipation

void Sgs::viscosity(Model& m) {
  const auto& cfg = m.config();
  const auto& s = m.state();
  const auto& b = m.grid().b;
  const BruntVaisala bv = brunt_vaisala(m);
  const TkeConstants tc = tke_constants(cfg, Real(m.mtime()));
  const auto f = m_f;
  const auto tkea = s.tkea;
  const auto grdscl = m_grdscl, rgrdscl = m_rgrdscl;
  const bool keep = m_keep, keep_diss = m_keep || m_heat, aniso = cfg.sgs.tconfig == 2;
  const Real lenh = m_lenh;
  Kokkos::parallel_for("sgs_viscosity", box3(1, b.ni, 1, b.nj, 2, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    constexpr Real tke_min = 1.0e-10_r, nm_min = 1.0e-6_r, small_len_frac = 0.001_r;
    const Real nm = bv(i, j, k, bv.level(i, j, k), bv.level(i, j, k - 1));
    Real tk, len;
    if (tkea(i, j, k) <= tke_min) {
      tk = tke_min;
      len = small_len_frac*grdscl(k);
    } else {
      tk = tkea(i, j, k);
      len = grdscl(k);
      if (nm > nm_min) {
        len = phys::c_l*Kokkos::sqrt(tk/nm);
        len = Kokkos::fmin(len, grdscl(k));
        len = Kokkos::fmax(len, small_len_frac*grdscl(k));
      }
    }
    const Real sqtk = Kokkos::sqrt(tk);
    const Real diss = (tc.ce1+tc.ce2*len*rgrdscl(k))*tk*sqtk/len;
    Real prinv = 3.00_r;
    if (nm > nm_min) prinv = Kokkos::fmin(1.0_r+2.00_r*len*rgrdscl(k), 3.00_r);
    const Real kmv = tc.cme*sqtk*len;
    const Real khv = kmv*prinv;
    if (aniso) {
      const Real kmh = tc.cme*sqtk*lenh;
      f.kmh(i, j, k) = kmh;
      f.khh(i, j, k) = kmh*prinv;
    }
    f.kmv(i, j, k) = kmv;
    f.khv(i, j, k) = khv;
    f.tkesrc(i, j, k) = -(khv*nm)-diss;
    if (keep) {
      f.nm(i, j, k) = nm;
      f.lenscl(i, j, k) = len;
    }
    if (keep_diss) f.dissten(i, j, k) = diss;
  });
}

// turbsmag: K = (Cs l)^2 sqrt(S^2 - N^2/Pr) at the w levels, Cs from the constants
// of the TKE scheme (0.178). K is zero at the top and, except as set below, at
// the surface (bcw).
void Sgs::viscosity_smagorinsky(Model& m) {
  const auto& cfg = m.config();
  const auto& b = m.grid().b;
  const BruntVaisala bv = brunt_vaisala(m);
  // fix_wdiff gives S33 the vertical viscosity, as in stresses()
  const Deformation def = deformation(m, cfg.sgs.tconfig == 2 && cfg.fix_wdiff);
  const TkeConstants tc = tke_constants(cfg, Real(m.mtime()));
  Real cs = std::pow(tc.cme*tc.cme*tc.cme/(tc.ce1+tc.ce2), 0.25_r);
  if (cfg.smag_cs > 0.0_r) cs = cfg.smag_cs*(cs/m.constants().c_s);      // the ratio is 1 unless ramp_sgs = 1
  const auto f = m_f;
  const auto grdscl = m_grdscl;
  const auto zf = m.grid().zf;
  const bool keep = m_keep, keep_diss = m_keep || m_heat, aniso = cfg.sgs.tconfig == 2, wall = cfg.smag_wall == 1;
  const Real lh = cs*m_lenh;
  Kokkos::parallel_for("sgs_smagorinsky", box3(1, b.ni, 1, b.nj, 2, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    constexpr Real dmin = 1.0e-10_r;
    auto sq = [](Real x) { return x*x; };
    // dissipation K^3/(Cs l)^4
    auto diss = [&](Real km, Real l) { return (km*km*km)/sq(sq(l)); };
    const Real nm = bv(i, j, k, bv.level(i, j, k), bv.level(i, j, k - 1));
    Real defv, defh;
    def(i, j, k, defv, defh);
    Real lv = cs*grdscl(k);
    if (wall) lv = lv/Kokkos::sqrt( 1.0_r+sq(lv/(phys::karman*zf(k))) );
    const Real s2 = aniso ? defv : defv+defh;
    const Real kmv = sq(lv)*Kokkos::sqrt( Kokkos::fmax(s2-nm*kSmagPrinv, dmin) );
    f.kmv(i, j, k) = kmv;
    f.khv(i, j, k) = kmv*kSmagPrinv;
    Real eps = diss(kmv, lv);
    if (aniso) {
      const Real kmh = sq(lh)*Kokkos::sqrt( Kokkos::fmax(defh, dmin) );
      f.kmh(i, j, k) = kmh;
      f.khh(i, j, k) = kmh*kSmagPrinv;
      eps = eps+diss(kmh, lh);
    }
    if (keep) {
      f.nm(i, j, k) = nm;
      f.lenscl(i, j, k) = wall ? lv/cs : grdscl(k);
    }
    if (keep_diss) f.dissten(i, j, k) = eps;
  });
}

// The surface value of turbsmag, also in the halo. With tconfig = 2 the
// Fortran leaves the horizontal viscosity there at zero.
void Sgs::lower_boundary_smagorinsky(Model& m) {
  if (m.config().bbc != 3) return;
  const auto& b = m.grid().b;
  const auto f = m_f;
  const FArray2 ust = m.fields().f2.at("ust"), znt = m.fields().f2.at("znt");
  Kokkos::parallel_for("sgs_smag_bc", box2(0, b.ni + 1, 0, b.nj + 1), KOKKOS_LAMBDA(int i, int j) {
    const Real km = phys::karman*znt(i, j)*ust(i, j);
    f.kmv(i, j, 1) = km;
    f.khv(i, j, 1) = km*kSmagPrinv;
  });
}

// tkebc: level 1 (the surface), also in the halo
void Sgs::lower_boundary(Model& m) {
  const auto& b = m.grid().b;
  const auto f = m_f;
  const auto tkea = m.state().tkea, tke3d = m.state().tke3d;
  const bool semi_slip = m.config().bbc == 3, aniso = m.config().sgs.tconfig == 2;
  const FArray2 ust = semi_slip ? m.fields().f2.at("ust") : FArray2();
  const FArray2 znt = semi_slip ? m.fields().f2.at("znt") : FArray2();
  Kokkos::parallel_for("sgs_tkebc", box2(0, b.ni + 1, 0, b.nj + 1), KOKKOS_LAMBDA(int i, int j) {
    // semi-slip: no sub-grid TKE flux through the surface
    tkea(i, j, 1) = semi_slip ? tkea(i, j, 2) : 0.0_r;
    tke3d(i, j, 1) = tkea(i, j, 1);
    const Real km = semi_slip ? phys::karman*znt(i, j)*ust(i, j) : 0.0_r;
    f.kmh(i, j, 1) = km;
    f.khh(i, j, 1) = km*(f.khh(i, j, 2)/(1.0e-10_r+f.kmh(i, j, 2)));
    if (aniso) {
      f.kmv(i, j, 1) = km;
      f.khv(i, j, 1) = km*(f.khv(i, j, 2)/(1.0e-10_r+f.kmv(i, j, 2)));
    }
  });
}

//===========================================================================
// calcdef and gettau: strain rates and stresses. The products of stress and
// velocity gradient that getepst needs are kept in scratch:
//   w1 xx + yy, w2 zz, w3 xy, w4 xz, w5 yz
void Sgs::stresses(Model& m) {
  const auto& g = m.grid();
  const auto& b = g.b;
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  const Real rdx = g.rdx, rdy = g.rdy, rdz = g.rdz;
  const auto ua = m.state().ua, va = m.state().va, wa = m.state().wa, rho = m.state().rho, rf = m.state().rf;
  const auto mh = g.mh, mf = g.mf;
  const auto f = m_f;
  const auto& w = m.dyn().scratch();
  const auto exy = w.w3, exz = w.w4, eyz = w.w5, ediv = w.w1, ezz = w.w2;

  const bool wdiff = m.config().fix_wdiff;
  Kokkos::parallel_for("sgs_tau_diag", box3(0, ni + 1, 0, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real tem = f.kmh(i, j, k)+f.kmh(i, j, k + 1);       // 2 * 0.5
    const Real temv = wdiff ? f.kmv(i, j, k)+f.kmv(i, j, k + 1) : tem;
    const Real r = rho(i, j, k);
    Real e11 = 0.0_r, e22 = 0.0_r;
    const bool in_i = i >= 1 && i <= ni, in_j = j >= 1 && j <= nj;
    if (in_j) {
      const Real du = ua(i + 1, j, k)-ua(i, j, k);
      f.t11(i, j, k) = r*du*rdx*tem;
      e11 = du*rdx*f.t11(i, j, k);
    }
    if (in_i) {
      const Real dv = va(i, j + 1, k)-va(i, j, k);
      f.t22(i, j, k) = r*dv*rdy*tem;
      e22 = dv*rdy*f.t22(i, j, k);
    }
    if (in_i && in_j) {
      const Real dw = wa(i, j, k + 1)-wa(i, j, k);
      f.t33(i, j, k) = r*dw*(rdz*mh(k))*temv;
      ediv(i, j, k) = e11+e22;
      ezz(i, j, k) = dw*rdz*mh(k)*f.t33(i, j, k);
    }
  });

  Kokkos::parallel_for("sgs_tau_shear", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const auto& km = f.kmh;
    const Real dxy = (ua(i, j, k)-ua(i, j - 1, k))*rdy+(va(i, j, k)-va(i - 1, j, k))*rdx;
    const Real s12 = 0.5_r*dxy*0.25_r*( (rho(i - 1, j - 1, k)+rho(i, j, k))+(rho(i - 1, j, k)+rho(i, j - 1, k)) );
    const Real t12 = s12*0.25_r
        *( ( (km(i - 1, j - 1, k    )+km(i, j, k    ))+(km(i - 1, j, k    )+km(i, j - 1, k    )) )
          +( (km(i - 1, j - 1, k + 1)+km(i, j, k + 1))+(km(i - 1, j, k + 1)+km(i, j - 1, k + 1)) ) );
    f.t12(i, j, k) = t12;
    exy(i, j, k) = t12*dxy;
    if (k == 1) return;
    if (j <= nj) {
      const Real dxz = (wa(i, j, k)-wa(i - 1, j, k))*rdx+(ua(i, j, k)-ua(i, j, k - 1))*rdz*mf(k);
      const Real s13 = 0.5_r*dxz*0.5_r*( rf(i - 1, j, k)+rf(i, j, k) );
      f.t13(i, j, k) = s13*( f.kmv(i - 1, j, k)+f.kmv(i, j, k) );
      exz(i, j, k) = dxz*f.t13(i, j, k);
    }
    if (i <= ni) {
      const Real dyz = (wa(i, j, k)-wa(i, j - 1, k))*rdy+(va(i, j, k)-va(i, j, k - 1))*rdz*mf(k);
      const Real s23 = 0.5_r*dyz*0.5_r*( rf(i, j - 1, k)+rf(i, j, k) );
      f.t23(i, j, k) = s23*( f.kmv(i, j - 1, k)+f.kmv(i, j, k) );
      eyz(i, j, k) = dyz*f.t23(i, j, k);
    }
  });
}

// sfcstress, and the free-slip upper boundary (tbc = 1)
void Sgs::surface_stress(Model& m) {
  const auto& b = m.grid().b;
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  const auto f = m_f;
  const bool semi_slip = m.config().bbc == 3, rico = m.config().testcase == 7;
  const bool zero = m.config().fix_free_slip;      // free slip: no stress at the boundary (cm1-ucla 1915afa), or that of the next level
  const Real umove = m.config().umove, vmove = m.config().vmove;
  const auto ua = m.state().ua, va = m.state().va, rf = m.state().rf;
  FArray2 ust, u1, v1, s1;
  if (semi_slip) {
    const auto& r = m.fields().f2;
    ust = r.at("ust"); u1 = r.at("u1"); v1 = r.at("v1"); s1 = r.at("s1");
  }
  Kokkos::parallel_for("sgs_sfcstress", box2(1, ni + 1, 1, nj + 1), KOKKOS_LAMBDA(int i, int j) {
    auto drag = [&](int ii, int jj, const FArray2& vel) {
      return (ust(ii, jj)*ust(ii, jj))*(vel(ii, jj)/Kokkos::fmax(s1(ii, jj), 0.01_r));
    };
    if (j <= nj) {
      if (!semi_slip) f.t13(i, j, 1) = zero ? 0.0_r : f.t13(i, j, 2);
      else if (rico)  // van Zanten et al. 2011
        f.t13(i, j, 1) = ( 0.001229_r*0.5_r*(s1(i - 1, j)+s1(i, j))*(ua(i, j, 1)+umove) )
                         *0.5_r*( rf(i - 1, j, 1)+rf(i, j, 1) );
      else
        f.t13(i, j, 1) = 0.25_r*( drag(i - 1, j, u1)+drag(i, j, u1) )*( rf(i - 1, j, 1)+rf(i, j, 1) );
      f.t13(i, j, nk + 1) = zero ? 0.0_r : f.t13(i, j, nk);
    }
    if (i <= ni) {
      if (!semi_slip) f.t23(i, j, 1) = zero ? 0.0_r : f.t23(i, j, 2);
      else if (rico)
        f.t23(i, j, 1) = ( 0.001229_r*0.5_r*(s1(i, j - 1)+s1(i, j))*(va(i, j, 1)+vmove) )
                         *0.5_r*( rf(i, j - 1, 1)+rf(i, j, 1) );
      else
        f.t23(i, j, 1) = 0.25_r*( drag(i, j - 1, v1)+drag(i, j, v1) )*( rf(i, j - 1, 1)+rf(i, j, 1) );
      f.t23(i, j, nk + 1) = zero ? 0.0_r : f.t23(i, j, nk);
    }
  });
}

// getepst: tau_ij du_i/dx_j at w levels; completes the TKE source. Only a
// diagnostic with tke_shear = 1 and with the Smagorinsky scheme
void Sgs::shear_production(Model& m) {
  const auto& b = m.grid().b;
  const auto c1 = m.grid().c1, c2 = m.grid().c2;
  const auto rf = m.state().rf;
  const auto& w = m.dyn().scratch();
  const auto exy = w.w3, exz = w.w4, eyz = w.w5, ediv = w.w1, ezz = w.w2;
  const auto f = m_f;
  const bool keep = m_keep, source = !m_smag && m.config().tke_shear == 0;
  if (!source && !keep) return;
  Kokkos::parallel_for("sgs_epst", box3(1, b.ni, 1, b.nj, 2, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    auto corners = [&](int kk) {
      return (exy(i, j, kk)+exy(i + 1, j + 1, kk))+(exy(i, j + 1, kk)+exy(i + 1, j, kk));
    };
    Real e = c1(k)*ediv(i, j, k - 1)+c2(k)*ediv(i, j, k);
    e = e+0.25_r*( c2(k)*corners(k)+c1(k)*corners(k - 1) );
    e = e+0.5_r*( (exz(i, j, k)+exz(i + 1, j, k))+(eyz(i, j, k)+eyz(i, j + 1, k)) );
    e = e+(c1(k)*ezz(i, j, k - 1)+c2(k)*ezz(i, j, k));
    const Real rrf = 1.0_r/rf(i, j, k);
    e = e*rrf;
    if (source) f.tkesrc(i, j, k) = f.tkesrc(i, j, k)+e;
    if (keep) f.epst(i, j, k) = e;
  });
}

// The shear term of r21.1's solve1.F (tke_shear = 1): viscosity at the w level
// times the averaged squared strain rates. fix_wdiff takes S33 to the vertical
// viscosity, as in stresses().
void Sgs::shear_production_strain(Model& m) {
  const auto& b = m.grid().b;
  const auto kmh = m_f.kmh, kmv = m_f.kmv, src = m_f.tkesrc;
  const bool aniso = m.config().sgs.tconfig == 2;
  const Deformation def = deformation(m, aniso && m.config().fix_wdiff);
  Kokkos::parallel_for("sgs_shear_strain", box3(1, b.ni, 1, b.nj, 2, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    Real defv, defh;
    def(i, j, k, defv, defh);
    // the squares are never negative: the Fortran's max(0, def) does nothing
    if (aniso) src(i, j, k) = src(i, j, k)+kmv(i, j, k)*defv+kmh(i, j, k)*defh;
    else       src(i, j, k) = src(i, j, k)+kmv(i, j, k)*( defv+defh );
  });
}

//===========================================================================
// Tendencies (solve1.F, turbtend.F)

void Sgs::add_tendencies(Model& m) {
  if (!m_smag) diffuse_tke(m);
  diffuse_u(m);
  diffuse_v(m);
  diffuse_w(m);
  diffuse_scalars(m);
}

// turbt, after adding the source
void Sgs::diffuse_tke(Model& m) {
  const auto& g = m.grid();
  const auto& b = g.b;
  const int nk = b.nk;
  const Real rdx = g.rdx, rdy = g.rdy, rdz = g.rdz, dt = m.dt();
  const Real rdt = 1.0_r/dt, tema = -1.0_r*dt*rdz*rdz, temc = dt*rdz;
  const auto t = m.state().tkea, rho = m.state().rho, rf = m.state().rf, tten = m.ten().tketen;
  const auto kmh = m_f.kmh, kmv = m_f.kmv, src = m_f.tkesrc;
  const auto mh = g.mh, mf = g.mf;
  const auto gam = m.dyn().scratch().w1, del = m.dyn().scratch().w2;
  const bool semi_slip = m.config().bbc == 3;
  Kokkos::parallel_for("sgs_turbt", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) {
    // twice the diffusivity times density between w levels k and k+1
    auto kk = [&](int k) { return kmv(i, j, k)+kmv(i, j, k + 1); };
    for (int k = 2; k <= nk; ++k) {
      const Real rrf = mf(k)/rf(i, j, k);
      const Real cfa = (k == 2)  ? 0.0_r : tema*(kk(k - 1)*mh(k - 1)*rho(i, j, k - 1)*rrf);
      const Real cfc = (k == nk) ? 0.0_r : tema*(kk(k)*mh(k)*rho(i, j, k)*rrf);
      const Real cfb = 1.0_r-cfa-cfc;
      Real cfd = t(i, j, k);
      if (k == 2 && !semi_slip) {
        const Real flux = -kk(1)*(t(i, j, 2)-t(i, j, 1))*rdz*mh(1)*rho(i, j, 1);
        cfd = cfd+temc*flux*rrf;
      }
      if (k == nk) {
        const Real flux = -kk(nk)*(t(i, j, nk + 1)-t(i, j, nk))*rdz*mh(nk)*rho(i, j, nk);
        cfd = cfd-temc*flux*rrf;
      }
      if (k == 2) {
        const Real tem = 1.0_r/cfb;
        gam(i, j, k) = -cfc*tem;
        del(i, j, k) = cfd*tem;
      } else {
        const Real tem = 1.0_r/(cfa*gam(i, j, k - 1)+cfb);
        gam(i, j, k) = -cfc*tem;
        del(i, j, k) = (cfd-cfa*del(i, j, k - 1))*tem;
      }
    }
    Real tnew = 0.0_r;
    for (int k = nk; k >= 2; --k) {
      tnew = (k == nk) ? del(i, j, k) : gam(i, j, k)*tnew+del(i, j, k);
      const Real turbz = rf(i, j, k)*(tnew-t(i, j, k))*rdt;
      // down-gradient fluxes between (i1,j1) and the next point (i2,j2)
      auto flux = [&](int i1, int j1, int i2, int j2, Real rd) {
        return -0.25_r*( rf(i2, j2, k)+rf(i1, j1, k) )*2.0_r*( kmh(i2, j2, k)+kmh(i1, j1, k) )
               *( t(i2, j2, k)-t(i1, j1, k) )*rd;
      };
      const Real turbx = -(flux(i, j, i + 1, j, rdx)-flux(i - 1, j, i, j, rdx))*rdx;
      const Real turby = -(flux(i, j, i, j + 1, rdy)-flux(i, j - 1, i, j, rdy))*rdy;
      tten(i, j, k) = (tten(i, j, k)+src(i, j, k))+((turbx+turby)+turbz)/rf(i, j, k);
    }
  });
}

namespace {
// Vertical part of turbu and turbv for the column of velocity points between
// the cells (i-di,j-dj) and (i,j): turbz(k) for k = nk..1 is passed to `add`.
struct VelocityColumn {
  int nk;
  Real rdt, tema, temc, rdh, rdz;
  FArray1 mh, mf;
  FArray3 rho, rf, kmv, wa, vel, tau, gam, del;

  template <typename Add>
  KOKKOS_INLINE_FUNCTION void operator()(int i, int j, int di, int dj, const Add& add) const {
    const int im = i-di, jm = j-dj;
    auto r = [&](int k) {       // 16 rho K mf * ...
      return (kmv(im, jm, k)+kmv(i, j, k))*(mf(k)+mf(k))*(rf(im, jm, k)+rf(i, j, k));
    };
    for (int k = 1; k <= nk; ++k) {
      const Real rr0 = 1.0_r/(0.5_r*(rho(im, jm, k)+rho(i, j, k)));
      const Real tem = (mh(k)+mh(k))*rr0;
      const Real cfa = (k == 1)  ? 0.0_r : tema*(r(k)*tem);
      const Real cfc = (k == nk) ? 0.0_r : tema*(r(k + 1)*tem);
      const Real cfb = 1.0_r-cfa-cfc;
      Real cfd = vel(i, j, k);
      if (k == 1)  cfd = cfd-temc*tau(i, j, 1)*(mh(1)+mh(1))*rr0;
      if (k == nk) cfd = cfd+temc*tau(i, j, nk + 1)*(mh(nk)+mh(nk))*rr0;
      if (k == 1) {
        const Real t = 1.0_r/cfb;
        gam(i, j, k) = -cfc*t;
        del(i, j, k) = cfd*t;
      } else {
        const Real t = 1.0_r/(cfa*gam(i, j, k - 1)+cfb);
        gam(i, j, k) = -cfc*t;
        del(i, j, k) = (cfd-cfa*del(i, j, k - 1))*t;
      }
    }
    // explicit piece: the dw/dx (dw/dy) part of the stress
    auto cross = [&](int k) {
      if (k == 1 || k == nk + 1) return 0.0_r;
      return (wa(i, j, k)-wa(im, jm, k))*rdh*0.25_r*( kmv(im, jm, k)+kmv(i, j, k) )*( rf(im, jm, k)+rf(i, j, k) );
    };
    Real x = 0.0_r, above = 0.0_r;
    for (int k = nk; k >= 1; --k) {
      x = (k == nk) ? del(i, j, k) : gam(i, j, k)*x+del(i, j, k);
      const Real here = cross(k);
      const Real rho2 = rho(im, jm, k)+rho(i, j, k);
      Real turbz = rho2*(x-vel(i, j, k))*rdt;
      turbz = turbz+(above-here)*rdz*0.5_r*(mh(k)+mh(k));
      add(k, turbz, 1.0_r/(0.5_r*rho2));
      above = here;
    }
  }
};

VelocityColumn velocity_column(Model& m, const SgsFields& f) {
  const auto& g = m.grid();
  const Real dt = m.dt(), rdz = g.rdz;
  VelocityColumn v;
  v.nk = g.b.nk;
  v.rdt = 0.5_r/dt; v.tema = -0.0625_r*dt*rdz*rdz; v.temc = 0.5_r*dt*rdz; v.rdz = rdz;
  v.mh = g.mh; v.mf = g.mf;
  v.rho = m.state().rho; v.rf = m.state().rf; v.kmv = f.kmv; v.wa = m.state().wa;
  v.gam = m.dyn().scratch().w1; v.del = m.dyn().scratch().w2;
  return v;
}
} // namespace

// turbu, turbuz
void Sgs::diffuse_u(Model& m) {
  const auto& g = m.grid();
  const Real rdx = g.rdx, rdy = g.rdy;
  VelocityColumn v = velocity_column(m, m_f);
  v.rdh = rdx; v.vel = m.state().ua; v.tau = m_f.t13;
  const auto t11 = m_f.t11, t12 = m_f.t12, uten = m.ten().uten1;
  Kokkos::parallel_for("sgs_turbu", box2(1, g.b.ni + 1, 1, g.b.nj), KOKKOS_LAMBDA(int i, int j) {
    v(i, j, 1, 0, [&](int k, Real turbz, Real rru0) {
      const Real turbx = (t11(i, j, k)-t11(i - 1, j, k))*rdx;
      const Real turby = (t12(i, j + 1, k)-t12(i, j, k))*rdy;
      uten(i, j, k) = uten(i, j, k)+((turbx+turby)+turbz)*rru0;
    });
  });
}

// turbv, turbvz
void Sgs::diffuse_v(Model& m) {
  const auto& g = m.grid();
  const Real rdx = g.rdx, rdy = g.rdy;
  VelocityColumn v = velocity_column(m, m_f);
  v.rdh = rdy; v.vel = m.state().va; v.tau = m_f.t23;
  const auto t12 = m_f.t12, t22 = m_f.t22, vten = m.ten().vten1;
  Kokkos::parallel_for("sgs_turbv", box2(1, g.b.ni, 1, g.b.nj + 1), KOKKOS_LAMBDA(int i, int j) {
    v(i, j, 0, 1, [&](int k, Real turbz, Real rrv0) {
      const Real turbx = (t12(i + 1, j, k)-t12(i, j, k))*rdx;
      const Real turby = (t22(i, j, k)-t22(i, j - 1, k))*rdy;
      vten(i, j, k) = vten(i, j, k)+((turbx+turby)+turbz)*rrv0;
    });
  });
}

// turbw
void Sgs::diffuse_w(Model& m) {
  const auto& g = m.grid();
  const auto& b = g.b;
  const int nk = b.nk;
  const Real rdx = g.rdx, rdy = g.rdy, rdz = g.rdz, dt = m.dt();
  const Real rdt = 1.0_r/dt, tema = -1.0_r*dt*rdz*rdz, temc = dt*rdz;
  const auto w = m.state().wa, rho = m.state().rho, rf = m.state().rf, wten = m.ten().wten1;
  const auto km = m.config().fix_wdiff ? m_f.kmv : m_f.kmh, t13 = m_f.t13, t23 = m_f.t23, t33 = m_f.t33;
  const auto mh = g.mh, mf = g.mf;
  const auto gam = m.dyn().scratch().w1, del = m.dyn().scratch().w2;
  Kokkos::parallel_for("sgs_turbw", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) {
    for (int k = 2; k <= nk; ++k) {
      const Real rrf = mf(k)/rf(i, j, k);
      const Real cfa = (k == 2)  ? 0.0_r : tema*((km(i, j, k - 1)+km(i, j, k))*mh(k - 1)*rho(i, j, k - 1)*rrf);
      const Real cfc = (k == nk) ? 0.0_r : tema*((km(i, j, k)+km(i, j, k + 1))*mh(k)*rho(i, j, k)*rrf);
      const Real cfb = 1.0_r-cfa-cfc;
      Real cfd = w(i, j, k);
      if (k == 2)  cfd = cfd-temc*t33(i, j, 1)*rrf;
      if (k == nk) cfd = cfd+temc*t33(i, j, nk)*rrf;
      if (k == 2) {
        const Real tem = 1.0_r/cfb;
        gam(i, j, k) = -cfc*tem;
        del(i, j, k) = cfd*tem;
      } else {
        const Real tem = 1.0_r/(cfa*gam(i, j, k - 1)+cfb);
        gam(i, j, k) = -cfc*tem;
        del(i, j, k) = (cfd-cfa*del(i, j, k - 1))*tem;
      }
    }
    Real wnew = 0.0_r;
    for (int k = nk; k >= 2; --k) {
      wnew = (k == nk) ? del(i, j, k) : gam(i, j, k)*wnew+del(i, j, k);
      const Real turbz = rf(i, j, k)*(wnew-w(i, j, k))*rdt;
      const Real turbx = (t13(i + 1, j, k)-t13(i, j, k))*rdx;
      const Real turby = (t23(i, j + 1, k)-t23(i, j, k))*rdy;
      wten(i, j, k) = wten(i, j, k)+((turbx+turby)+turbz)/rf(i, j, k);
    }
  });
}

// turbs, turbsz for theta and every water species. All share the coefficients:
//   w1 gam, w2 1/pivot, w3 sub-diagonal, w4 and w5 -rho*khh at the x and y faces
void Sgs::diffuse_scalars(Model& m) {
  const auto& g = m.grid();
  const auto& b = g.b;
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  const Real rdx = g.rdx, rdy = g.rdy, rdz = g.rdz, dt = m.dt();
  const Real rdt = 1.0_r/dt, tema = -1.0_r*dt*rdz*rdz, temc = dt*rdz;
  const auto rho = m.state().rho, rr = m.state().rr, rf = m.state().rf;
  const auto khh = m_f.khh, khv = m_f.khv;
  const auto mh = g.mh, mf = g.mf;
  const auto& w = m.dyn().scratch();
  const auto gam = w.w1, piv = w.w2, low = w.w3, kx = w.w4, ky = w.w5, del = w.w6;

  Kokkos::parallel_for("sgs_scalar_kface", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    if (j <= nj)
      kx(i, j, k) = -0.125_r*( rho(i, j, k)+rho(i - 1, j, k) )
                    *( (khh(i, j, k)+khh(i - 1, j, k))+(khh(i, j, k + 1)+khh(i - 1, j, k + 1)) );
    if (i <= ni)
      ky(i, j, k) = -0.125_r*( rho(i, j, k)+rho(i, j - 1, k) )
                    *( (khh(i, j, k)+khh(i, j - 1, k))+(khh(i, j, k + 1)+khh(i, j - 1, k + 1)) );
  });
  Kokkos::parallel_for("sgs_scalar_matrix", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) {
    for (int k = 1; k <= nk; ++k) {
      const Real cfa = (k == 1)  ? 0.0_r : tema*(khv(i, j, k)*mf(k)*rf(i, j, k)*mh(k)*rr(i, j, k));
      const Real cfc = (k == nk) ? 0.0_r : tema*(khv(i, j, k + 1)*mf(k + 1)*rf(i, j, k + 1)*mh(k)*rr(i, j, k));
      const Real cfb = 1.0_r-cfa-cfc;
      const Real tem = (k == 1) ? 1.0_r/cfb : 1.0_r/(cfa*gam(i, j, k - 1)+cfb);
      gam(i, j, k) = -cfc*tem;
      piv(i, j, k) = tem;
      low(i, j, k) = cfa;
    }
  });

  const auto off = m_thoff;
  const bool fluxes = m.config().bbc == 3 && m.config().surface.isfcflx == 1;
  for (int n = 0; n <= m.config().numq; ++n) {          // 0 is theta
    const bool theta = (n == 0);
    if (!theta && m.dyn().species_levels(n).empty()) continue;   // zero everywhere: nothing to mix
    const bool flux_in = fluxes && (theta || n == m.config().nqv);
    const FArray3 a = theta ? m.state().tha : species(m.state().qa, n);
    const FArray3 sten = theta ? m.ten().thten1 : species(m.ten().qten, n);
    const FArray2 sflux = flux_in ? m.fields().f2.at(theta ? "thflux" : "qvflux") : FArray2();
    Kokkos::parallel_for("sgs_turbs", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) {
      // theta - th0r reduces round-off, as in the advection
      auto s = [&](int ii, int jj, int k) { return theta ? off(k)+a(ii, jj, k) : a(ii, jj, k); };
      Real d = s(i, j, 1);
      if (flux_in) d = d+temc*(sflux(i, j)*rf(i, j, 1))*mh(1)*rr(i, j, 1);
      d = d*piv(i, j, 1);
      del(i, j, 1) = d;
      for (int k = 2; k <= nk; ++k) {
        d = (s(i, j, k)-low(i, j, k)*d)*piv(i, j, k);
        del(i, j, k) = d;
      }
      Real x = 0.0_r;
      for (int k = nk; k >= 1; --k) {
        x = (k == nk) ? del(i, j, k) : gam(i, j, k)*x+del(i, j, k);
        const Real s0 = s(i, j, k);
        const Real turbz = rho(i, j, k)*(x-s0)*rdt;
        const Real turbx = -(kx(i + 1, j, k)*(s(i + 1, j, k)-s0)*rdx-kx(i, j, k)*(s0-s(i - 1, j, k))*rdx)*rdx;
        const Real turby = -(ky(i, j + 1, k)*(s(i, j + 1, k)-s0)*rdy-ky(i, j, k)*(s0-s(i, j - 1, k))*rdy)*rdy;
        sten(i, j, k) = sten(i, j, k)+((turbx+turby)+turbz)*rr(i, j, k);
      }
    });
  }
}

//===========================================================================

void DissipativeHeating::add_tendencies(Model& m) {
  const auto& c = m.config();
  const auto& b = m.grid().b;
  const auto diss = m.fields().f3.at("dissten").a;
  const auto thten1 = m.ten().thten1, ppi = m.state().ppi;
  const auto qa = m.state().qa;
  const auto pi0 = m.grid().pi0;
  const bool semi_slip = c.bbc == 3;
  const FArray2 ust = semi_slip ? m.fields().f2.at("ust") : FArray2();
  const FArray2 znt = semi_slip ? m.fields().f2.at("znt") : FArray2();
  const Real dz1 = m.grid().zf.to_host()(2)-m.grid().zf.to_host()(1);
  const int nqv = c.nqv, nql1 = c.nql1, nql2 = c.nql2, nqs1 = c.nqs1, nqs2 = c.nqs2;
  const Constants k0 = m.constants();
  Kokkos::parallel_for("dissipative_heating", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    auto sum = [&](int n1, int n2) {
      if (n1 < 1 || n2 < n1) return Real(0);
      Real q = qa(i, j, k, n1);
      for (int n = n1 + 1; n <= n2; ++n) q = q+qa(i, j, k, n);
      return q;
    };
    const Real cvm = k0.cv+k0.cvv*qa(i, j, k, nqv)+k0.cpl*sum(nql1, nql2)+k0.cpi*sum(nqs1, nqs2);
    Real eps;
    if (semi_slip && k == 1) {
      const Real us = ust(i, j), z0 = znt(i, j);
      eps = (us*us*us)*libm::log((dz1+z0)/z0)/(phys::karman*dz1);
    } else {
      eps = 0.5_r*(diss(i, j, k)+diss(i, j, k + 1));
    }
    thten1(i, j, k) = thten1(i, j, k)+eps/( k0.cpdcv*cvm*(pi0(k)+ppi(i, j, k)) );
  });
}

} // namespace cm1k
