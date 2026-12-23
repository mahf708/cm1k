#include "dynamics/cm1k_sound.hpp"
#include "share/cm1k_constants.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace cm1k {

int acoustic_steps(Real dx, Real dy, double dbldt, double* shortened, Real dz) {
  constexpr int max_nsound = 192;
  const Real dtsm = dz > 0.0_r ? 0.50_r * std::min(std::min(dx, dy), dz) / 360.0_r : 0.60_r * std::min(dx, dy) / 360.0_r;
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

namespace {
// Vertical advection of pi by w in the pressure equation: the change of pp3d
// at level k over one acoustic step is lower * w(k) + upper * w(k+1). In the
// Fortran these are pk1 + qk and pk2 - qk.
struct PressureWeights {
  FArray2 col;      // level, coefficient
  int nk = 0;
  struct Pair { Real lower, upper; };

  void init(const FArray2& c, const Grid& g, Real dts) {
    col = c; nk = g.b.nk;
    const auto out = c;
    const auto mh = g.mh, rr0 = g.rr0, rf0 = g.rf0, c1 = g.c1, c2 = g.c2;
    const Real rdz = g.rdz;
    const int top = nk;
    Kokkos::parallel_for("sound_columns", Kokkos::RangePolicy<ExeSpace>(1, nk + 1), KOKKOS_LAMBDA(int k) {
      out(1, k) = dts * rdz * mh(k);
      out(2, k) = dts * rdz * mh(k) * rr0(k) * rf0(k);
      out(3, k) = dts * rdz * mh(k) * rr0(k) * rf0(k + 1);
      out(4, k) = c1(k);
      out(5, k) = c2(k) - 1.0_r;
      out(6, k) = k < top ? -c2(k + 1) : 0.0_r;
      out(7, k) = k < top ? 1.0_r - c1(k + 1) : 0.0_r;
    });
  }
  // the coefficients of level k
  struct Level { Real c[7]; };
  KOKKOS_FORCEINLINE_FUNCTION Level level(int k) const {
    Level l;
    const Real* const p = &col(1, k);
    for (int n = 0; n < 7; ++n) l.c[n] = p[n];
    return l;
  }
  // pi below, at and above level k, and ppterm at k
  KOKKOS_FORCEINLINE_FUNCTION Pair operator()(const Level& l, int k, Real pim, Real pic, Real pip, Real pt) const {
    const Real qk = l.c[0] * pt;
    const Real pk1 = (k == 1) ? 0.0_r : l.c[1] * (l.c[3] * pim + l.c[4] * pic);
    const Real pk2 = (k == nk) ? 0.0_r : l.c[2] * (l.c[5] * pip + l.c[6] * pic);
    return {pk1 + qk, pk2 - qk};
  }
  KOKKOS_FORCEINLINE_FUNCTION Pair operator()(int k, Real pim, Real pic, Real pip, Real pt) const {
    return (*this)(level(k), k, pim, pic, pip, pt);
  }
};

// The two sweeps of the vertical solver. Each reads all it needs of a level before it works on it, and the way down
// reads two levels at a time: a column is one thread, and the fewer times it waits for memory the better. Measured on
// an MI250X with 228 x 114 x 1170 points. More levels at once do not pay: the registers run out.
struct Sweep {
  int ni, nj, nk;
  bool first, last, save_ppx;
  Real dts, alph, beta, asq, kdiv, tavg, rdx, rdy, temx, temy;
  PressureWeights weights;
  FArray3 w, wa, pp, u3d, v3d, w3d, pp3d, ppx, piadv, thv, ppterm, ppten, wten, mm, gam, piv, fpk, ppd, rrw;

  //  upwards: the explicit part of the pressure equation and the forward
  //  elimination, which leaves its result in w3d
  KOKKOS_FUNCTION void up(int i, int j) const {
    const ColumnOf piadv_(piadv, i, j), w_(w, i, j), w3d_(w3d, i, j), ppterm_(ppterm, i, j), u3d_(u3d, i, j),
                   v3d_(v3d, i, j), ppten_(ppten, i, j), fpk_(fpk, i, j), pp_(pp, i, j), mm_(mm, i, j), wten_(wten, i, j),
                   piv_(piv, i, j), ue_(u3d, i + 1, j), vn_(v3d, i, j + 1), pw_(piadv, i - 1, j), pe_(piadv, i + 1, j),
                   ps_(piadv, i, j - 1), pn_(piadv, i, j + 1);
    struct In { Real pip, wp, pt, uw, ue, vs, vn, pw, pe, ps, pn, pten, ppc, m, wten, piv; PressureWeights::Level c; };
    Real del = 0.0_r, pim = 0.0_r, pic = piadv_(1), wc = w_(1), lower = 0.0_r, ppb = 0.0_r, sumb = 0.0_r;
    const Real wtop = w3d_(nk + 1);
    auto read = [&](int k) {
      const int above = Kokkos::min(k + 1, nk);
      return In{piadv_(above), w_(above), ppterm_(k), u3d_(k), ue_(k), v3d_(k), vn_(k), pw_(k), pe_(k),
                ps_(k), pn_(k), ppten_(k), pp_(k), mm_(k), wten_(k), piv_(k), weights.level(k)};
    };
    auto level = [&](int k, const In& x) {
      const Real pip = k < nk ? x.pip : 0.0_r, wp = k < nk ? x.wp : wtop;
      const Real pt = x.pt;
      const auto q = weights(x.c, k, pim, pic, pip, pt);
      const Real uw = x.uw, ue = x.ue, vs = x.vs, vn = x.vn;
      Real div = (ue - uw) * rdx
               + (vn - vs) * rdy;
      if (Kokkos::fabs(div) < smeps) div = 0.0_r;
      const Real f = dts * (x.pten - pt * div)
                   + (-(uw * (pic - x.pw)
                        + ue * (x.pe - pic)) * temx
                      - (vs * (pic - x.ps)
                        + vn * (x.pn - pic)) * temy)
                   + beta * (wc * q.lower
                           + wp * q.upper);
      fpk_(k) = f;
      const Real ppc = x.ppc, sum = ppc + f;
      if (k >= 2) {
        const Real m = x.m;
        const Real fwk = dts * x.wten + beta * (-m * (ppc - ppb));
        const Real dd = wc + fwk + alph * (
                        -m * (sum - sumb));
        const Real aa = -asq * (+m * lower);
        del = (k == 2) ? dd * x.piv : (dd - aa * del) * x.piv;
        w3d_(k) = del;
      }
      pim = pic; pic = pip; wc = wp; lower = q.lower; ppb = ppc; sumb = sum;
    };
    for (int k = 1; k <= nk; ++k) level(k, read(k));
  }

  //  downwards: new w and its average, new pressure, and the pressure with
  //  divergence damping for the next step (or, saved in ppx, time step)
  KOKKOS_FUNCTION void down(int i, int j) const {
    const ColumnOf w3d_(w3d, i, j), piadv_(piadv, i, j), gam_(gam, i, j), wa_(wa, i, j), rrw_(rrw, i, j),
                   ppterm_(ppterm, i, j), pp_(pp, i, j), fpk_(fpk, i, j), pp3d_(pp3d, i, j), ppd_(ppd, i, j),
                   ppx_(ppx, i, j);
    struct In { Real wc, pim, sum, gam, pt, pp, f; PressureWeights::Level c; };
    const ColumnOf mean = first ? wa_ : rrw_;
    Real wp = w3d_(nk + 1), pip = 0.0_r, pic = piadv_(nk);
    auto read = [&](int k) {
      return In{w3d_(k), piadv_(Kokkos::max(k - 1, 1)), mean(k), gam_(k), ppterm_(k), pp_(k), fpk_(k), weights.level(k)};
    };
    auto level = [&](int k, const In& y) {
      Real wc = y.wc;
      if (k >= 2) {
        if (k < nk) { wc = y.gam * wp + wc; w3d_(k) = wc; }
        const Real sum = first ? y.sum * beta : y.sum;
        rrw_(k) = last ? (sum + wc * alph) * tavg : sum + wc;
      }
      const Real pim = k > 1 ? y.pim : 0.0_r;
      const auto q = weights(y.c, k, pim, pic, pip, y.pt);
      const Real old = y.pp;
      Real x = old + y.f
             + alph * (wc * q.lower
                     + wp * q.upper);
      if (Kokkos::fabs(x) < smeps) x = 0.0_r;
      pp3d_(k) = x;
      const Real damp = kdiv * (x - old);
      if (!last) ppd_(k) = x + damp;
      if (save_ppx) ppx_(k) = damp;
      wp = wc; pip = pic; pic = pim;
    };
    int k = nk;
    for (; k >= 2; k -= 2) {
      const In here = read(k), below = read(k - 1);
      level(k, here);
      level(k - 1, below);
    }
    if (k == 1) level(1, read(1));
  }
};

} // namespace

Sound::Sound(const Decomp& d, const Grid& g, const DynScratch& w)
  : m_g(g), m_w(w), m_ppd("ppd", d, {HaloField{w.w4, Stagger::C, 1, kFaces, 1, g.b.nk}})
{
  m_col = FArray2("sound_columns", {1, 1}, {7, g.b.nk});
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
  if (a.psolver == 2) { run_explicit(a, s, avg, nloop, dts); return; }

  const auto mf = m_g.mf, c1 = m_g.c1, c2 = m_g.c2;
  const auto mm = m_w.w1, gam = m_w.w2, piv = m_w.w3, ppd = m_w.w4, fpk = m_w.w5;
  const auto rru = avg.u, rrv = avg.v, rrw = avg.w;
  const auto u3d = s.u3d, v3d = s.v3d, w3d = s.w3d, pp3d = s.pp3d, wa = s.wa, ppx = s.ppx;
  const auto uten = a.uten, vten = a.vten, wten = a.wten;
  const auto piadv = a.piadv, ppten = a.ppten, thv = a.thv, ppterm = a.ppterm;

  PressureWeights weights;
  weights.init(m_col, m_g, dts);

  //  Vertically implicit solver: the matrix does not change during the stage,
  //  so it is factored once. Sub-diagonal aa, super-diagonal cc, diagonal bb.
  Kokkos::parallel_for("sound_matrix", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) {
    const ColumnOf thv_(thv, i, j), piadv_(piadv, i, j), ppterm_(ppterm, i, j), mm_(mm, i, j), gam_(gam, i, j),
                   piv_(piv, i, j);
    Real g = 0.0_r;
    auto below = weights(1, 0.0_r, piadv_(1), piadv_(2), ppterm_(1));
    for (int k = 2; k <= nk; ++k) {
      const auto here = weights(k, piadv_(k - 1), piadv_(k), k < nk ? piadv_(k + 1) : 0.0_r, ppterm_(k));
      const Real tem1 = dts * rdz * cp * mf(k);
      const Real m = tem1 * (c2(k) * thv_(k) + c1(k) * thv_(k - 1));
      const Real aa = -asq * (+m * below.lower);
      const Real cc = -asq * (-m * here.upper);
      const Real bb = 1.0_r - asq * (+m * (-here.lower + below.upper));
      const Real r1 = (k == 2) ? 1.0_r / bb : 1.0_r / (aa * g + bb);
      g = -cc * r1;
      mm_(k) = m;
      gam_(k) = g;
      piv_(k) = r1;
      below = here;
    }
  });

  const Real tem1 = rdx * cp * 0.5_r;
  const Real tem2 = rdy * cp * 0.5_r;
  const Real temx = dts * 0.5_r * rdx;
  const Real temy = dts * 0.5_r * rdy;
  const Real tavg = 1.0_r / Real(nloop);

  for (int n = 1; n <= nloop; ++n) {
    //  The first step reads the state at the start of the time step, later
    //  ones their predecessor's result. The last one completes the averages.
    const bool first = (n == 1), last = (n == nloop);
    const auto u = first ? s.ua : u3d, v = first ? s.va : v3d, w = first ? wa : w3d, pp = first ? s.ppi : pp3d;
    const auto pd = first ? ppx : ppd;
    if (!first) m_ppd.end();

    //  integrate u,v forward in time, and their averages. (Doing the inner points while the messages of m_ppd
    //  travel and the edges after them is slower: an edge one point wide in i costs more than the wait.)
    Kokkos::parallel_for("sound_uv", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      const Real pc = pd(i, j, k), tc = thv(i, j, k);
      if (j <= nj) {
        const Real x = u(i, j, k) + dts * (uten(i, j, k)
                       - tem1 * (pc - pd(i - 1, j, k))
                             * (tc + thv(i - 1, j, k)));
        u3d(i, j, k) = x;
        const Real sum = (first ? 0.0_r : rru(i, j, k)) + x;
        rru(i, j, k) = last ? sum * tavg : sum;
      }
      if (i <= ni) {
        const Real x = v(i, j, k) + dts * (vten(i, j, k)
                       - tem2 * (pc - pd(i, j - 1, k))
                             * (tc + thv(i, j - 1, k)));
        v3d(i, j, k) = x;
        const Real sum = (first ? 0.0_r : rrv(i, j, k)) + x;
        rrv(i, j, k) = last ? sum * tavg : sum;
      }
    });

    //  the vertical solver
    const Sweep sweep{ni, nj, nk, first, last, last && a.nrk == 3, dts, alph, beta, asq, kdiv, tavg, rdx, rdy, temx, temy, weights,
                      w, wa, pp, u3d, v3d, w3d, pp3d, ppx, piadv, thv, ppterm, ppten, wten, mm, gam, piv, fpk, ppd, rrw};
    Kokkos::parallel_for("sound_up", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) { sweep.up(i, j); });
    Kokkos::parallel_for("sound_down", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) { sweep.down(i, j); });
    if (!last) m_ppd.start();
  }
}

// sounde.F: forward-backward steps, all explicit. u, v and w from the pressure of
// the last step, then the pressure from the new velocities.
void Sound::run_explicit(const Args& a, const State& s, const MassFlux& avg, int nloop, Real dts) {
  const auto& b = m_g.b;
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  const Real rdx = m_g.rdx, rdy = m_g.rdy, rdz = m_g.rdz, kdiv = a.kdiv, cp = a.cp;
  const auto mh = m_g.mh, mf = m_g.mf, c1 = m_g.c1, c2 = m_g.c2, rr0 = m_g.rr0, rf0 = m_g.rf0;
  const auto ppd = m_w.w4;
  const auto rru = avg.u, rrv = avg.v, rrw = avg.w;
  const auto u3d = s.u3d, v3d = s.v3d, w3d = s.w3d, pp3d = s.pp3d, wa = s.wa, ppx = s.ppx;
  const auto uten = a.uten, vten = a.vten, wten = a.wten;
  const auto piadv = a.piadv, ppten = a.ppten, thv = a.thv, ppterm = a.ppterm;

  //  vertical advection of pi in the pressure equation: pk1 * w(k) + pk2 * w(k+1)
  const auto col = m_col;
  Kokkos::parallel_for("sounde_columns", Kokkos::RangePolicy<ExeSpace>(1, nk + 1), KOKKOS_LAMBDA(int k) {
    col(1, k) =  dts*rdz*mh(k)*rr0(k)*rf0(k + 1)*(1.0_r-c1(k + 1));
    col(2, k) = -dts*rdz*mh(k)*rr0(k)*rf0(k + 1)*c2(k + 1);
    col(3, k) =  dts*rdz*mh(k)*rr0(k)*rf0(k)*c1(k);
    col(4, k) =  dts*rdz*mh(k)*rr0(k)*rf0(k)*(c2(k)-1.0_r);
  });

  const Real tem1 = rdx * cp * 0.5_r;
  const Real tem2 = rdy * cp * 0.5_r;
  const Real temx = dts * 0.5_r * rdx;
  const Real temy = dts * 0.5_r * rdy;
  const Real tavg = 1.0_r / Real(nloop);

  for (int n = 1; n <= nloop; ++n) {
    const bool first = (n == 1), last = (n == nloop), save_ppx = last && a.nrk == 3;
    const auto u = first ? s.ua : u3d, v = first ? s.va : v3d, w = first ? wa : w3d, pp = first ? s.ppi : pp3d;
    const auto pd = first ? ppx : ppd;
    if (!first) m_ppd.end();
    Kokkos::parallel_for("sound_uv", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      const Real pc = pd(i, j, k), tc = thv(i, j, k);
      if (j <= nj) {
        const Real x = u(i, j, k) + dts * (uten(i, j, k)
                       - tem1 * (pc - pd(i - 1, j, k))
                             * (tc + thv(i - 1, j, k)));
        u3d(i, j, k) = x;
        const Real sum = (first ? 0.0_r : rru(i, j, k)) + x;
        rru(i, j, k) = last ? sum * tavg : sum;
      }
      if (i <= ni) {
        const Real x = v(i, j, k) + dts * (vten(i, j, k)
                       - tem2 * (pc - pd(i, j - 1, k))
                             * (tc + thv(i, j - 1, k)));
        v3d(i, j, k) = x;
        const Real sum = (first ? 0.0_r : rrv(i, j, k)) + x;
        rrv(i, j, k) = last ? sum * tavg : sum;
      }
    });

    Kokkos::parallel_for("sounde_w", box3(1, ni, 1, nj, 2, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      const Real x = w(i, j, k)+dts*( wten(i, j, k)
                       -(rdz*cp*mf(k))*(pd(i, j, k)-pd(i, j, k - 1))
                             *(c2(k)*thv(i, j, k)+c1(k)*thv(i, j, k - 1)) );
      w3d(i, j, k) = x;
      const Real sum = (first ? 0.0_r : rrw(i, j, k)) + x;
      rrw(i, j, k) = last ? sum * tavg : sum;
    });
    Kokkos::parallel_for("sounde_p", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      const Real pc = piadv(i, j, k);
      const Real pk1 = k == 1  ? 0.0_r : col(3, k)*piadv(i, j, k - 1)+col(4, k)*pc;
      const Real pk2 = k == nk ? 0.0_r : col(2, k)*piadv(i, j, k + 1)+col(1, k)*pc;
      const Real uw = u3d(i, j, k), ue = u3d(i + 1, j, k), vs = v3d(i, j, k), vn = v3d(i, j + 1, k);
      const Real wb = w3d(i, j, k), wt = w3d(i, j, k + 1);     // zero at the ground and the top (w_boundaries)
      Real div = ( (ue-uw)*rdx+(vn-vs)*rdy )+(wt-wb)*rdz*mh(k);
      if (Kokkos::fabs(div) < smeps) div = 0.0_r;
      const Real delp = dts*( ppten(i, j, k)-ppterm(i, j, k)*div )
         +( -( uw*(pc-piadv(i - 1, j, k))
              +ue*(piadv(i + 1, j, k)-pc) )*temx
            -( vs*(pc-piadv(i, j - 1, k))
              +vn*(piadv(i, j + 1, k)-pc) )*temy )
         +( wb*pk1+wt*pk2 );
      Real x = pp(i, j, k)+delp;
      if (Kokkos::fabs(x) < smeps) x = 0.0_r;
      pp3d(i, j, k) = x;
      const Real damp = kdiv*delp;
      if (!last) ppd(i, j, k) = x+damp;
      if (save_ppx) ppx(i, j, k) = damp;
    });
    if (!last) m_ppd.start();
  }
}

} // namespace cm1k
