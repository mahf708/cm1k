#include "dynamics/cm1k_sound.hpp"
#include "share/cm1k_constants.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace cm1k {

int acoustic_steps(Real dx, Real dy, double dbldt, double* shortened) {
  constexpr int max_nsound = 192;
  const Real dtsm = 0.60_r * std::min(dx, dy) / 360.0_r;
  int nsound = std::max(int(std::lround(dbldt / dtsm)), 4);
  if (nsound % 2 != 0) nsound = nsound + 1;
  if (dbldt / Real(nsound) > dtsm) nsound = nsound + 2;
  if (nsound > max_nsound && shortened) {
    *shortened = double(Real(max_nsound)*dtsm);
    return max_nsound;
  }
  if (nsound > max_nsound)
    throw std::runtime_error("cm1k: too many acoustic steps (nsound = " + std::to_string(nsound) +
                             "); the time step (dtl) needs to be smaller");
  return nsound;
}

Sound::Sound(const Decomp& d, const Grid& g, const DynScratch& w)
  : m_g(g), m_w(w), m_ppd("ppd", d, {HaloField{w.w4, Stagger::C, 1, kFaces, 1, g.b.nk}})
{
  if (g.b.nk < 3) throw std::runtime_error("cm1k sound: nk must be >= 3");
}

void Sound::run(const Args& a, const State& s, const MassFlux& avg) {
  const auto& b = m_g.b;
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  const Real rdx = m_g.rdx, rdy = m_g.rdy, rdz = m_g.rdz;
  const Real dt = a.dt, alph = a.alph, kdiv = a.kdiv, cp = a.cp;

  // beta = backward weight, alph = forward weight
  const Real beta = 1.0_r - alph;
  const Real asq = alph * alph;

  int nloop = 0;
  Real dts = 0;
  if (a.nrk == 1) {
    nloop = int(std::lround(Real(a.nsound) / 3.0_r));
    dts = dt / (nloop * 3.0_r);
    if (dts > (dt / a.nsound)) {
      nloop = nloop + 1;
      dts = dt / (nloop * 3.0_r);
    }
  } else {
    nloop = a.nrk == 2 ? a.nsound / 2 : a.nsound;
    dts = dt / a.nsound;
  }

  const auto mh = m_g.mh, mf = m_g.mf, c1 = m_g.c1, c2 = m_g.c2, rr0 = m_g.rr0, rf0 = m_g.rf0;
  const auto dum1 = m_w.w1, dum2 = m_w.w2, mm = m_w.w3, ppd = m_w.w4, fpk = m_w.w5, qk = m_w.w6, pk1 = m_w.w7, pk2 = m_w.w8;
  const auto rru = avg.rru, rrv = avg.rrv, rrw = avg.rrw;
  const auto ua = s.ua, u3d = s.u3d, va = s.va, v3d = s.v3d, wa = s.wa, w3d = s.w3d;
  const auto ppi = s.ppi, pp3d = s.pp3d, ppx = s.ppx;
  const auto uten = a.uten, vten = a.vten, wten = a.wten;
  const auto piadv = a.piadv, ppten = a.ppten, thv = a.thv, ppterm = a.ppterm;

  //  arrays for the vertically implicit solver
  Kokkos::parallel_for("sound_coef", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const Real tem = dts * rdz * mh(k);
    const Real r2 = dts * rdz * mh(k) * rr0(k) * rf0(k + 1);
    const Real r1 = dts * rdz * mh(k) * rr0(k) * rf0(k);
    const Real tem1 = dts * rdz * cp * mf(k);
    qk(i, j, k) = tem * ppterm(i, j, k);
    pk1(i, j, k) = (k == 1) ? 0.0_r
                 : r1 * (+c1(k) * piadv(i, j, k - 1) + (c2(k) - 1.0_r) * piadv(i, j, k));
    pk2(i, j, k) = (k == nk) ? 0.0_r
                 : r2 * (-c2(k + 1) * piadv(i, j, k + 1) + (1.0_r - c1(k + 1)) * piadv(i, j, k));
    mm(i, j, k) = (k == 1) ? 0.0_r : tem1 * (c2(k) * thv(i, j, k) + c1(k) * thv(i, j, k - 1));
  });

  //  prepare for the acoustic steps
  const bool restart_from_a = (a.nrk != 1);   // u3d = ua already on the first stage
  Kokkos::parallel_for("sound_prep", box3(0, ni + 1, 0, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    if (restart_from_a) {
      u3d(i, j, k) = ua(i, j, k);
      v3d(i, j, k) = va(i, j, k);
      w3d(i, j, k) = wa(i, j, k);
      pp3d(i, j, k) = ppi(i, j, k);
    }
    ppd(i, j, k) = ppx(i, j, k);
    rru(i, j, k) = 0.0_r;
    rrv(i, j, k) = 0.0_r;
    rrw(i, j, k) = wa(i, j, k) * beta;
  });

  const Real tem1 = rdx * cp * 0.5_r;
  const Real tem2 = rdy * cp * 0.5_r;
  const Real temx = dts * 0.5_r * rdx;
  const Real temy = dts * 0.5_r * rdy;

  for (int n = 1; n <= nloop; ++n) {
    if (n > 1) m_ppd.end();

    //  integrate u,v forward in time
    Kokkos::parallel_for("sound_uv", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      u3d(i, j, k) = u3d(i, j, k) + dts * (uten(i, j, k)
                     - tem1 * (ppd(i, j, k) - ppd(i - 1, j, k))
                           * (thv(i, j, k) + thv(i - 1, j, k)));
      v3d(i, j, k) = v3d(i, j, k) + dts * (vten(i, j, k)
                     - tem2 * (ppd(i, j, k) - ppd(i, j - 1, k))
                           * (thv(i, j, k) + thv(i, j - 1, k)));
    });

    //  explicit part of the pressure equation
    Kokkos::parallel_for("sound_fpk", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      Real div = (u3d(i + 1, j, k) - u3d(i, j, k)) * rdx
               + (v3d(i, j + 1, k) - v3d(i, j, k)) * rdy;
      if (Kokkos::fabs(div) < smeps) div = 0.0_r;
      fpk(i, j, k) = dts * (ppten(i, j, k) - ppterm(i, j, k) * div)
                   + (-(u3d(i, j, k) * (piadv(i, j, k) - piadv(i - 1, j, k))
                        + u3d(i + 1, j, k) * (piadv(i + 1, j, k) - piadv(i, j, k))) * temx
                      - (v3d(i, j, k) * (piadv(i, j, k) - piadv(i, j - 1, k))
                        + v3d(i, j + 1, k) * (piadv(i, j + 1, k) - piadv(i, j, k))) * temy)
                   + beta * (w3d(i, j, k) * (pk1(i, j, k) + qk(i, j, k))
                           + w3d(i, j, k + 1) * (pk2(i, j, k) - qk(i, j, k)));
    });

    //  the vertically implicit solver: new w
    Kokkos::parallel_for("sound_tridiag", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) {
      Real gam = 0.0_r, del = 0.0_r;       // elimination coefficients of level k-1
      // values of level k-1, kept instead of read again
      Real pk1m = pk1(i, j, 1), pk2m = pk2(i, j, 1), qkm = qk(i, j, 1), ppm = pp3d(i, j, 1), fpm = fpk(i, j, 1);
      for (int k = 2; k <= nk; ++k) {
        const Real pk1k = pk1(i, j, k), pk2k = pk2(i, j, k), qkk = qk(i, j, k), ppk = pp3d(i, j, k), fpkk = fpk(i, j, k);
        const Real mmk = mm(i, j, k);
        const Real aa = -asq * (+mmk * (pk1m + qkm));
        const Real cc = -asq * (-mmk * (pk2k - qkk));
        const Real bb = 1.0_r - asq * (+mmk * (-(pk1k + qkk)
                                             + (pk2m - qkm)));
        const Real fwk = dts * wten(i, j, k) + beta * (-mmk * (ppk - ppm));
        const Real dd = w3d(i, j, k) + fwk + alph * (
                        -mmk * ((ppk + fpkk)
                              - (ppm + fpm)));
        const Real r1 = (k == 2) ? 1.0_r / bb : 1.0_r / (aa * gam + bb);
        gam = -cc * r1;
        del = (k == 2) ? dd * r1 : (dd - aa * del) * r1;
        dum1(i, j, k) = gam;
        dum2(i, j, k) = del;
        pk1m = pk1k; pk2m = pk2k; qkm = qkk; ppm = ppk; fpm = fpkk;
      }
      Real wk = del;                       // w of level k+1
      w3d(i, j, nk) = wk;
      for (int k = nk - 1; k >= 2; --k) {
        wk = dum1(i, j, k) * wk + dum2(i, j, k);
        w3d(i, j, k) = wk;
      }
    });

    //  new pressure, and the pressure with divergence damping for the next step
    Kokkos::parallel_for("sound_pp", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      const Real old = pp3d(i, j, k);
      Real pp = old + fpk(i, j, k)
              + alph * (w3d(i, j, k) * (pk1(i, j, k) + qk(i, j, k))
                      + w3d(i, j, k + 1) * (pk2(i, j, k) - qk(i, j, k)));
      if (Kokkos::fabs(pp) < smeps) pp = 0.0_r;
      pp3d(i, j, k) = pp;
      dum1(i, j, k) = kdiv * (pp - old);
      ppd(i, j, k) = pp + dum1(i, j, k);
    });
    if (n < nloop) m_ppd.start();

    //  time-averaged velocities
    const bool last = (n == nloop);
    const Real tavg = 1.0_r / Real(nloop);
    Kokkos::parallel_for("sound_avg", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      if (!last) {
        rru(i, j, k) = rru(i, j, k) + u3d(i, j, k);
        rrv(i, j, k) = rrv(i, j, k) + v3d(i, j, k);
        rrw(i, j, k) = rrw(i, j, k) + w3d(i, j, k);
      } else {
        rru(i, j, k) = (rru(i, j, k) + u3d(i, j, k)) * tavg;
        rrv(i, j, k) = (rrv(i, j, k) + v3d(i, j, k)) * tavg;
        rrw(i, j, k) = (rrw(i, j, k) + w3d(i, j, k) * alph) * tavg;
      }
    });
  }

  if (a.nrk == 3) {
    // pressure tendency term: saved for the next time step
    Kokkos::parallel_for("sound_ppx", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      ppx(i, j, k) = dum1(i, j, k);
    });
  }
}

} // namespace cm1k
