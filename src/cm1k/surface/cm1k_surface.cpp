#include "surface/cm1k_surface.hpp"

#include "driver/cm1k_model.hpp"
#include "dynamics/cm1k_flux.hpp"
#include "share/cm1k_saturation.hpp"

#include <cmath>
#include <stdexcept>

namespace cm1k {

namespace {
// Gustiness for grids coarser than 5 km (sfcdiags, SFCLAYREV): 0 here in practice
Real coarse_grid_gustiness(Real dx, Real dy) {
  const Real x = std::sqrt(dx*dx+dy*dy)/5000.0_r-1.0_r;
  return x > 0.0_r ? 0.32_r*pow_pos(x, 0.33_r) : 0.0_r;
}
} // namespace

void sfclayrev::Tables::build() {
  auto make = [](const char* name, Real sign, auto f) {
    FArray1 a(name, {0}, {1000});
    auto h = a.to_host();
    for (int n = 0; n <= 1000; ++n) h(n) = f(sign*(Real(n)*0.01_r));
    a.deep_copy_from(h);
    return a;
  };
  psim_stab   = make("psim_stab",   1.0_r,  [](Real x) { return psim_stable_full(x); });
  psih_stab   = make("psih_stab",   1.0_r,  [](Real x) { return psih_stable_full(x); });
  psim_unstab = make("psim_unstab", -1.0_r, [](Real x) { return psim_unstable_full(x); });
  psih_unstab = make("psih_unstab", -1.0_r, [](Real x) { return psih_unstable_full(x); });
}

void SurfaceFields::allocate(const Bounds& b) {
  auto a = [&](const char* n) { return FArray2(n, {b.ib, b.jb}, {b.ie, b.je}); };
  tsk = a("tsk"); znt = a("znt"); ust = a("ust"); mol = a("mol"); u1 = a("u1"); v1 = a("v1"); s1 = a("s1");
  thflux = a("thflux"); qvflux = a("qvflux"); psfc = a("psfc"); hpbl = a("hpbl"); cd = a("cd"); ch = a("ch");
  cq = a("cq"); cda = a("cda"); u10 = a("u10"); v10 = a("v10"); s10 = a("s10"); th2 = a("th2"); t2 = a("t2");
  q2 = a("q2"); qsfc = a("qsfc"); hfx = a("hfx"); qfx = a("qfx"); wspd = a("wspd"); br = a("br"); zol = a("zol");
  gz1oz0 = a("gz1oz0"); psim = a("psim"); psih = a("psih");
}

void Surface::initialize(Model& m) {
  const auto& o = m.config().surface;
  if (!m_f.tsk.is_allocated()) {
    m_f.allocate(m.grid().b);
    m_f.for_each([&](const char* n, const FArray2& a) { m.fields().add(n, a); });
    std::vector<HaloField> h;
    for (const auto& a : {m_f.ust, m_f.u1, m_f.v1, m_f.s1, m_f.znt}) h.push_back(HaloField{as_level(a), Stagger::C, 1, kAll, 1, 1});
    m_halo = HaloExchange("surface", m.decomp(), std::move(h));
    if (o.sfcmodel == 3) m_tables.build();
    if (o.sfcmodel == 3 && m.config().imove == 1) {
      const auto& b = m.grid().b;
      auto a = [&](const char* n) { return FArray3(n, {b.ib, b.jb, 1}, {b.ie, b.je, 3}); };
      m_start = a("sfc_start"); m_stage = a("sfc_stage"); m_next = a("sfc_next");
      m_stage_halo = HaloExchange("surface_move", m.decomp(), {HaloField{m_stage, Stagger::C, 3, kFaces, 1, 3}});
    }
  }
  if (m.restoring()) return;   // the model fills the fields (restart_fields)
  if (m.nstep() == 0) {
    // cm1.F and init_surface.F; LANDUSE.TBL gives 0.01 cm for water
    m_f.for_each([](const char*, const FArray2& a) { a.fill(0.0_r); });
    m_f.tsk.fill(o.tsk0);
    m_f.znt.fill(o.set_znt == 1 ? std::fmax(1.0e-12_r, o.cnst_znt) : 0.01_r/100.0_r);
    m_f.ust.fill(1.0e-6_r);
    m_f.hpbl.fill(100.0_r);
    diagnose(m);
  } else {
    // The scheme depends on its own previous values. The Fortran's state dumps
    // are taken before the step's call of sfc_and_turb, so diagnose() must still
    // run.
    const DumpReader* r = m.restart_dump();
    if (!r) throw std::runtime_error("cm1k: the surface layer cannot start at step > 0 without a dump");
    std::string missing;
    m_f.for_each([&](const char* n, const FArray2& a) {
      if (r->has(n)) { m.read_field(*r, n, as_level(a), Stagger::C); return; }
      a.fill(std::string(n) == "hpbl" ? 100.0_r : 0.0_r);
      for (const char* need : {"tsk", "znt", "ust"})
        if (std::string(n) == need) missing += " " + std::string(n);
      if (o.sfcmodel == 3 && std::string(n) == "mol") missing += " mol";
    });
    if (!missing.empty()) throw std::runtime_error("cm1k: the dump lacks surface fields needed to restart:" + missing);
    diagnose(m);
  }
}

void Surface::restart_fields(RestartFields& r) {
  m_f.for_each([&](const std::string& n, const FArray2&) {
    const bool halo = n == "ust" || n == "znt" || n == "u1" || n == "v1" || n == "s1";
    r.carry(n, halo ? unsigned(kAll) : 0u);
  });
}

void Surface::adjust(Model& m) {
  if (m_stage.is_allocated()) translate(m);
}

// The ground moves at (-umove, -vmove) over the grid: upwind WENO5 and three RK
// stages, in sub-steps with a Courant number of at most 1. The Fortran also
// moves hfx, qfx and qsfc, which the scheme overwrites before it reads them, and
// tmn and tslb, which only land uses. It does not move mol.
void Surface::translate(Model& m) {
  const auto& b = m.grid().b;
  const int ni = b.ni, nj = b.nj;
  const Real umove = m.config().umove, vmove = m.config().vmove, dt = m.dt();
  const Real rdx = m.grid().rdx, rdy = m.grid().rdy;
  // the Fortran uses the smallest spacing of xf and yf; the grid is uniform here
  const Real cmove = dt*( std::fabs(umove)/m.grid().dx + std::fabs(vmove)/m.grid().dy );
  constexpr Real cfl_move = 1.0_r;      // constants.F
  if (!(cmove <= 50.0_r*cfl_move))
    throw std::runtime_error("cm1k: the surface moves by " + std::to_string(cmove) + " grid spacings in one step; check umove, vmove and dt");
  const int nsub = cmove > cfl_move ? int(std::ceil(cmove/cfl_move)) : 1;
  const Real dtsub = dt/Real(nsub);

  const auto start = m_start, stage = m_stage, next = m_next;
  const auto znt = m_f.znt, ust = m_f.ust, tsk = m_f.tsk;
  const Kokkos::Array<double, 3> weps{double(0.0001_r*phys::epsilon), double(1.0_r*phys::epsilon), double(200.0_r*phys::epsilon)};
  const bool in_x = std::fabs(umove) > 0.01_r, in_y = std::fabs(vmove) > 0.01_r;
  Kokkos::parallel_for("sfc_move_in", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) {
    start(i, j, 1) = znt(i, j); start(i, j, 2) = ust(i, j); start(i, j, 3) = tsk(i, j);
    for (int n = 1; n <= 3; ++n) stage(i, j, n) = start(i, j, n);
  });
  for (int isub = 1; isub <= nsub; ++isub) {
    for (int nrk = 1; nrk <= 3; ++nrk) {
      const Real tem = dtsub/Real(4 - nrk);
      m_stage_halo.exchange();
      Kokkos::parallel_for("sfc_move", box3(1, ni, 1, nj, 1, 3), KOKKOS_LAMBDA(int i, int j, int n) {
        const auto& s = stage;
        const double eps = weps[n - 1];
        auto west = [&](int f) {        // value at the face between f-1 and f
          return umove >= 0.0_r ? flux::weno5(s(f + 2, j, n), s(f + 1, j, n), s(f, j, n), s(f - 1, j, n), s(f - 2, j, n), eps)
                                : flux::weno5(s(f - 3, j, n), s(f - 2, j, n), s(f - 1, j, n), s(f, j, n), s(f + 1, j, n), eps);
        };
        auto south = [&](int f) {
          return vmove >= 0.0_r ? flux::weno5(s(i, f + 2, n), s(i, f + 1, n), s(i, f, n), s(i, f - 1, n), s(i, f - 2, n), eps)
                                : flux::weno5(s(i, f - 3, n), s(i, f - 2, n), s(i, f - 1, n), s(i, f, n), s(i, f + 1, n), eps);
        };
        const Real ddx = in_x ? west(i + 1)-west(i) : 0.0_r;
        const Real ddy = in_y ? south(j + 1)-south(j) : 0.0_r;
        next(i, j, n) = Kokkos::fmax( 0.0_r, start(i, j, n)+tem*( umove*ddx*rdx+vmove*ddy*rdy ) );
      });
      Kokkos::parallel_for("sfc_move_stage", box3(1, ni, 1, nj, 1, 3), KOKKOS_LAMBDA(int i, int j, int n) {
        stage(i, j, n) = next(i, j, n);
        if (nrk == 3) start(i, j, n) = next(i, j, n);
      });
    }
  }
  Kokkos::parallel_for("sfc_move_out", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) {
    znt(i, j) = start(i, j, 1); ust(i, j) = start(i, j, 2); tsk(i, j) = start(i, j, 3);
  });
}

void Surface::diagnose(Model& m) {
  lowest_level(m);
  boundary_layer_height(m);
  if (m.config().surface.sfcmodel == 1) bulk(m);
  else mm5_revised(m);
  m_halo.exchange();
}

void Surface::lowest_level(Model& m) {
  const auto& b = m.grid().b;
  const auto ua = m.state().ua, va = m.state().va, prs = m.state().prs;
  const auto u1 = m_f.u1, v1 = m_f.v1, s1 = m_f.s1, psfc = m_f.psfc;
  const Real umove = m.config().umove, vmove = m.config().vmove;      // 0 unless imove = 1
  const Real cgs1 = m.grid().cgs1, cgs2 = m.grid().cgs2, cgs3 = m.grid().cgs3;
  Kokkos::parallel_for("sfc_lowest", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) {
    psfc(i, j) = cgs1*prs(i, j, 1)+cgs2*prs(i, j, 2)+cgs3*prs(i, j, 3);
    const Real u = 0.5_r*( (ua(i, j, 1)+umove)+(ua(i + 1, j, 1)+umove) );
    const Real v = 0.5_r*( (va(i, j, 1)+vmove)+(va(i, j + 1, 1)+vmove) );
    u1(i, j) = u;
    v1(i, j) = v;
    s1(i, j) = Kokkos::sqrt(u*u+v*v);
  });
}

// Height of the largest vertical gradient of density potential temperature
// (the LES cases only, as in turb.F; hpbl keeps its initial value otherwise).
void Surface::boundary_layer_height(Model& m) {
  const auto& c = m.config();
  if (!((c.testcase >= 1 && c.testcase <= 7) || c.testcase >= 16)) return;
  const auto& b = m.grid().b;
  const int nk = b.nk, nqv = c.nqv, nql1 = c.nql1, nql2 = c.nql2, nqs1 = c.nqs1, nqs2 = c.nqs2;
  const auto tha = m.state().tha;
  const auto qa = m.state().qa;
  const auto th0 = m.grid().th0, zf = m.grid().zf, mf = m.grid().mf;
  const auto hpbl = m_f.hpbl;
  const Real rdz = m.grid().rdz, repsm1 = m.constants().repsm1;
  Kokkos::parallel_for("hpbl", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) {
    auto thr = [&](int k) {
      Real q = 0.0_r;
      if (nql1 > 0) for (int n = nql1; n <= nql2; ++n) q = q+qa(i, j, k, n);
      if (nqs1 > 0) for (int n = nqs1; n <= nqs2; ++n) q = q+qa(i, j, k, n);
      return (th0(k)+tha(i, j, k))*(1.0_r+repsm1*qa(i, j, k, nqv)-q);
    };
    Real most = -1.0e30_r, above = thr(nk);
    for (int k = nk; k >= 2; --k) {
      const Real below = thr(k - 1);
      const Real dtdz = ( above-below )*rdz*mf(k);
      if (dtdz >= most) { most = dtdz; hpbl(i, j) = zf(k); }
      above = below;
    }
  });
}

void Surface::bulk(Model& m) {
  const auto& b = m.grid().b;
  const auto o = m.config().surface;
  const Constants c = m.constants();
  const int nqv = m.config().nqv, testcase = m.config().testcase;
  const Real karman = phys::karman, rp00 = phys::rp00;
  const Real rtime = Real(m.mtime());
  const Real vsgd = coarse_grid_gustiness(m.grid().dx, m.grid().dy);
  const Real ep1 = c.rv/c.rd-1.0_r;
  const auto th0 = m.grid().th0, zh = m.grid().zh;
  const auto tha = m.state().tha, rf = m.state().rf;
  const auto qa = m.state().qa;
  const SurfaceFields f = m_f;

  int failed = 0;
  Kokkos::parallel_reduce("sfc_bulk", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j, int& bad) {
    const Real u1 = f.u1(i, j), v1 = f.v1(i, j), s1 = f.s1(i, j), za = zh(1);
    Real znt = f.znt(i, j), ust, cd, s10, var;

    // getcecd: drag coefficient, roughness length, friction velocity
    if (o.set_znt == 1) {
      const Real rznt = 1.0_r/znt;
      const Real x = karman/libm::log(10.0_r*rznt);
      cd = x*x;
      var = libm::log(10.0_r*rznt)/libm::log(za*rznt);
      s10 = s1*var;
      ust = Kokkos::fmax( s1*karman/libm::log(za*rznt), 1.0e-6_r );
    } else if (o.set_ust == 1) {
      ust = o.cnst_ust;
      znt = za/(libm::exp(Kokkos::fmax(1.0e-10_r, s1)*karman/Kokkos::fmax(1.0e-10_r, ust))-1.0_r);
      const Real rznt = 1.0_r/znt;
      const Real x = karman/libm::log((10.0_r+znt)*rznt);
      cd = x*x;
      var = libm::log((10.0_r+znt)*rznt)/libm::log((za+znt)*rznt);
      s10 = s1*var;
    } else if (o.cecd == 1) {
      cd = Kokkos::fmax(1.0e-10_r, o.cnstcd);
      znt = 10.0_r/(libm::exp(karman/Kokkos::sqrt(cd))-1.0_r);
      const Real rznt = 1.0_r/znt;
      var = libm::log((10.0_r+znt)*rznt)/libm::log((za+znt)*rznt);
      s10 = s1*var;
      ust = Kokkos::fmax( s1*karman/libm::log((za+znt)*rznt), 1.0e-6_r );
    } else {
      // Cd depends on the 10-m wind: iterate from the last roughness length
      constexpr Real dcd1 = 1.0e-3_r, dcd2 = 2.4e-3_r, dwsp1 = 5.0_r, dwsp2 = 25.0_r;
      constexpr Real dfac = (dcd2-dcd1)/(dwsp2-dwsp1);
      Real rznt = 1.0_r/znt;
      var = libm::log((10.0_r+znt)*rznt)/libm::log((za+znt)*rznt);
      s10 = s1*var;
      cd = f.cd(i, j);
      Real wlast = -1000.0_r;
      int n = 0;
      while (Kokkos::fabs(s10-wlast) > 0.001_r) {
        n = n+1;
        wlast = s10;
        if (o.cecd == 2) {                      // Deacon (Rotunno and Emanuel 1987)
          cd = 1.1e-3_r+(4.0e-5_r*s10);
        } else {                                // Fairall et al. 2003, Donelan et al. 2004
          cd = dcd1+(s10-dwsp1)*dfac;
          cd = Kokkos::fmin(cd, dcd2);
          cd = Kokkos::fmax(cd, dcd1);
        }
        znt = Kokkos::fmax( 1.0e-20_r, 10.0_r/(libm::exp(karman/Kokkos::sqrt(cd))-1.0_r) );
        rznt = 1.0_r/znt;
        var = libm::log((10.0_r+znt)*rznt)/libm::log((za+znt)*rznt);
        s10 = s1*var;
        if (n > 20) { ++bad; break; }
      }
      ust = Kokkos::fmax( s1*karman/libm::log((za+znt)*rznt), 1.0e-6_r );
    }
    f.znt(i, j) = znt;
    f.ust(i, j) = ust;
    f.cd(i, j) = cd;
    f.u10(i, j) = u1*var;
    f.v10(i, j) = v1*var;
    f.s10(i, j) = s10;

    const Real psfc = f.psfc(i, j), tsk = f.tsk(i, j);
    const Real pisfc = pow_pos(psfc*rp00, c.rovcp);
    const Real thgb = tsk/pisfc;
    const Real qvsat = rslf(psfc, tsk, c.eps);
    const Real qv = qa(i, j, 1, nqv);

    // exchange coefficients and sfcflux
    Real thflux = f.thflux(i, j), qvflux = f.qvflux(i, j);
    if (o.isfcflx == 1) {
      const Real ce = o.cecd == 1 ? o.cnstce : o.cecd == 2 ? 1.1e-3_r+(4.0e-5_r*s10) : 1.20e-3_r;
      f.ch(i, j) = ce;
      f.cq(i, j) = ce;
      if (o.set_flx == 1) {
        thflux = o.cnst_shflx;
        qvflux = o.cnst_lhflx;
      } else {
        thflux = ce*s10*(thgb-th0(1)-tha(i, j, 1));
        qvflux = ce*s10*(qvsat-qv);
      }
      if (testcase == 6 && rtime > 3000.0_r) thflux = 0.0_r;
      if (testcase == 7) {                      // RICO, van Zanten et al. 2011
        thflux = 0.001094_r*s1*(thgb-th0(1)-tha(i, j, 1));
        qvflux = 0.001133_r*s1*(qvsat-qv);
      }
      f.thflux(i, j) = thflux;
      f.qvflux(i, j) = qvflux;
    }

    // sfcdiags
    const Real thx = th0(1)+tha(i, j, 1);
    const Real thvx = thx*(1.0_r+ep1*qv);
    const Real tskv = thgb*(1.0_r+ep1*qvsat);
    const Real govrth = c.g/thx;
    const Real rznt = 1.0_r/znt;
    const Real lnza = libm::log((za+znt)*rznt);
    const Real dthvdz = thvx-tskv;
    const Real fluxc = Kokkos::fmax(thflux+ep1*tskv*qvflux, 0.0_r);
    const Real vconv = libm::pow(c.g/tsk*f.hpbl(i, j)*fluxc, 0.33_r);
    Real wspd = Kokkos::sqrt( s1*s1+vconv*vconv+vsgd*vsgd );
    wspd = Kokkos::fmax(0.1_r, wspd);
    f.qsfc(i, j) = qvsat;
    f.gz1oz0(i, j) = lnza;
    f.wspd(i, j) = wspd;
    f.br(i, j) = govrth*za*dthvdz/(wspd*wspd);
    f.hfx(i, j) = thflux*c.cp*rf(i, j, 1);
    f.qfx(i, j) = qvflux*rf(i, j, 1);
    f.cda(i, j) = cd;
    const Real val = libm::log((2.0_r+znt)*rznt)/lnza;
    f.th2(i, j) = thgb+(thx-thgb)*val;
    f.q2(i, j) = qvsat+(qv-qvsat)*val;
    f.t2(i, j) = f.th2(i, j)*pisfc;
  }, failed);
  if (failed > 0) throw std::runtime_error("cm1k: the drag coefficient did not converge (getcecd)");
}

void Surface::mm5_revised(Model& m) {
  const auto& b = m.grid().b;
  const Constants c = m.constants();
  const int nqv = m.config().nqv;
  sfclayrev::Params p{};
  p.cp = c.cp; p.g = c.g; p.rovcp = c.rovcp; p.ep1 = c.rv/c.rd-1.0_r; p.ep2 = c.rd/c.rv;
  p.karman = phys::karman; p.p1000mb = 100000.0_r;
  p.vsgd = coarse_grid_gustiness(m.grid().dx, m.grid().dy);
  p.set_znt = m.config().surface.set_znt == 1;
  const Real dz = m.grid().dz;
  const auto th0 = m.grid().th0, pi0 = m.grid().pi0, rmh = m.grid().rmh;
  const auto tha = m.state().tha, ppi = m.state().ppi, prs = m.state().prs, rf = m.state().rf;
  const auto qa = m.state().qa;
  const SurfaceFields f = m_f;
  const sfclayrev::Tables tables = m_tables;
  Kokkos::parallel_for("sfclayrev", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) {
    sfclayrev::Input a;
    a.u = f.u1(i, j); a.v = f.v1(i, j);
    a.t = (th0(1)+tha(i, j, 1))*(pi0(1)+ppi(i, j, 1));
    a.qv = qa(i, j, 1, nqv);
    a.p = prs(i, j, 1);
    a.dz8w = dz*rmh(1);
    a.psfc = f.psfc(i, j); a.tsk = f.tsk(i, j); a.rho = rf(i, j, 1);
    const auto o = sfclayrev::column(tables, p, a, f.znt(i, j), f.ust(i, j), f.mol(i, j));
    f.cd(i, j) = o.cd; f.cda(i, j) = o.cda;
    f.ch(i, j) = o.ck; f.cq(i, j) = o.ck;
    f.u10(i, j) = o.u10; f.v10(i, j) = o.v10;
    f.s10(i, j) = Kokkos::sqrt(o.u10*o.u10+o.v10*o.v10);
    f.th2(i, j) = o.th2; f.t2(i, j) = o.t2; f.q2(i, j) = o.q2; f.qsfc(i, j) = o.qsfc;
    f.hfx(i, j) = o.hfx; f.qfx(i, j) = o.qfx;
    f.thflux(i, j) = o.hfx/(o.cpm*rf(i, j, 1));
    f.qvflux(i, j) = o.qfx/rf(i, j, 1);
    f.wspd(i, j) = o.wspd; f.br(i, j) = o.br; f.zol(i, j) = o.zol; f.gz1oz0(i, j) = o.gz1oz0;
    f.psim(i, j) = o.psim; f.psih(i, j) = o.psih;
  });
}

} // namespace cm1k
