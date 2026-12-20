#ifndef CM1K_REFLECTIVITY_HPP
#define CM1K_REFLECTIVITY_HPP

#include "microphysics/cm1k_morrison.hpp"

namespace cm1k::morrison {

namespace radar {
using Complex = Kokkos::complex<double>;
constexpr double pi = 3.14159265358979323846;

// Maxwell Garnett mixture: spheroids of m2 and m3 with volume fractions v2, v3 in m1
KOKKOS_INLINE_FUNCTION Complex mixture(Complex m1, Complex m2, Complex m3, double v2, double v3) {
  const Complex a = m1*m1, b = m2*m2, c = m3*m3;
  const auto beta = [&](Complex t) { return 2.0*a/(t-a)*(t/(t-a)*Kokkos::log(t/a)-1.0); };
  const Complex b2 = v2*beta(b), b3 = v3*beta(c);
  return Kokkos::sqrt(((1.0-v2-v3)*a+b2*b+b3*c)/(1.0-v2-v3+b2+b3));
}
} // namespace radar

// Radar reflectivity at 10 cm wavelength in the Rayleigh approximation
// (morrison.F, calc_refl10cm and the routines of U. Blahak that it calls).
// Snow and graupel below the melting level are ice with a coat of water.
// The Fortran computes it in every step; here it is computed for the output
// only, from the state: the same formulas, not the same last bits.
class Reflectivity {
public:
  explicit Reflectivity(const Params& p);

  // the state of one point
  struct Point { Real t, rho, qr, qs, qg, nr, ns, ng; };
  struct Reference { double rs = 0, rg = 0; int k0 = 0; };   // k0 = 0: nothing melts in this column

  // The level above which nothing has melted, from point(k), k = 1..nk
  template <typename F>
  KOKKOS_INLINE_FUNCTION Reference melting_level(int nk, const F& point) const {
    Reference r;
    for (int k = nk - 1; k >= 1; --k) {
      const Point a = point(k), b = point(k + 1);
      const double above = content(b.qs, b.rho)+content(b.qg, b.rho);
      if (a.t > 273.15_r && content(a.qr, a.rho) > 0.001e-3 && above > 0.01e-3) {
        r.k0 = k + 1; r.rs = content(b.qs, b.rho); r.rg = content(b.qg, b.rho);
        break;
      }
    }
    return r;
  }
  // dBZ at level k
  KOKKOS_INLINE_FUNCTION Real dbz(const Point& x, int k, const Reference& r) const;

private:
  static constexpr int nbins = 100;
  KOKKOS_INLINE_FUNCTION static double content(Real q, Real rho) { return q > 1.0e-12_r ? double(q)*double(rho) : 1.0e-12; }
  struct Species { double c, lammin, lammax, rhox; };         // mass coefficient times 6 (m = c/6 D**3), limits, density
  KOKKOS_INLINE_FUNCTION void distribution(const Species& s, double r, double n, double rho, double& lam, double& n0) const;
  KOKKOS_INLINE_FUNCTION double melting(const Species& s, int which, double lam, double n0, double fmelt) const;
  Species m_rain, m_snow, m_graupel;
  Kokkos::complex<double> m_water, m_ice;                     // refractive indices
  double m_kw;
  Kokkos::View<double*[2][2], Device> m_bins;                 // diameter; width times Simpson weight; for snow, graupel
};

// slope and intercept of an exponential distribution, limited as in the scheme
KOKKOS_INLINE_FUNCTION void Reflectivity::distribution(const Species& s, double r, double n, double rho, double& lam, double& n0) const {
  lam = Kokkos::cbrt(s.c*n/r);
  n0 = n*lam/rho;
  if (lam < s.lammin || lam > s.lammax) {
    lam = lam < s.lammin ? s.lammin : s.lammax;
    n0 = lam*lam*lam*lam*r/s.c;
  }
}

// rayleigh_soak_wetgraupel, summed over the sizes
KOKKOS_INLINE_FUNCTION double Reflectivity::melting(const Species& s, int which, double lam, double n0, double fmelt) const {
  constexpr double rho_i = 900.0, rho_w = 1000.0, outside = 0.7;
  const double fm = Kokkos::fmin(Kokkos::fmax(fmelt, 0.0), 1.0), mra = outside+(1.0-outside)*fm;
  const double rhog = Kokkos::fmax(Kokkos::fmin(s.rhox, rho_i), 10.0);
  // volume of a particle per mass before and after melting
  const double vg = 1.0/rhog;
  double vol = vg*(1.0-mra*fm);
  if (mra > 1.0-rhog/rho_w && fm > (rho_i-rhog)/(mra*rho_i-rhog+rho_i*rhog/rho_w)) vol = (1.0-fm)/rho_i+fm/rho_w;
  const double ice = (1.0-fm)/(vol*rho_i), water = fm/(rho_w*vol), air = 1.0-ice-water;
  // The mixture is the same for all sizes: ice in water, and air in that
  const radar::Complex m_air(1.0, 0.0);
  const double v_ice = ice/Kokkos::fmax(ice+water, 1.0e-10);
  const radar::Complex inner = radar::mixture(m_water, m_air, m_ice, 0.0, v_ice);
  const radar::Complex core = radar::mixture(inner, m_air, 2.0*m_air, air, 0.0), c2 = core*core;
  const double k = Kokkos::abs((c2-1.0)/(c2+2.0));
  double eta = 0;
  for (int n = 0; n < nbins; ++n) {
    const double d = m_bins(n, 0, which), x = radar::pi*s.rhox/6.0*d*d*d, large = 6.0/radar::pi*vol*x;      // diameter**3 of the melting particle
    eta += n0*Kokkos::exp(-d*lam)*large*large*m_bins(n, 1, which);
  }
  return k*k*eta/m_kw;
}

KOKKOS_INLINE_FUNCTION Real Reflectivity::dbz(const Point& x, int k, const Reference& ref) const {
  const double rho = x.rho;
  double ze = 0, lam, n0;
  auto seventh = [](double l) { const double l3 = l*l*l; return 1.0/(l3*l3*l); };
  if (x.qr > 1.0e-12_r) {
    distribution(m_rain, content(x.qr, x.rho), content(x.nr, x.rho), rho, lam, n0);
    ze += n0*720.0*seventh(lam);
  } else ze += 1.0e-22;
  const bool below = ref.k0 >= 2 && k < ref.k0;
  for (int s = 0; s < 2; ++s) {
    const Real q = s ? x.qg : x.qs;
    if (!(q > 1.0e-12_r)) { ze += 1.0e-22; continue; }
    const Species& sp = s ? m_graupel : m_snow;
    const double r = content(q, x.rho), above = s ? ref.rg : ref.rs;
    distribution(sp, r, content(s ? x.ng : x.ns, x.rho), rho, lam, n0);
    const double fmelt = below ? Kokkos::fmin(1.0-r/above, 1.0) : 0.0;
    if (fmelt > 0.01 && fmelt < 0.99 && r > 1.0e-12) { ze += melting(sp, s, lam, n0, fmelt); continue; }
    const double dens = sp.rhox/900.0;
    ze += (0.176/0.93)*dens*dens*n0*720.0*seventh(lam);
  }
  return Real(10.0*Kokkos::log10(ze*1.0e18));
}

} // namespace cm1k::morrison

#endif
