#include "microphysics/cm1k_reflectivity.hpp"

#include <cmath>
#include <complex>

namespace cm1k::morrison {

namespace {
using Complex = Kokkos::complex<double>;
constexpr double pi = 3.14159265358979323846, wavelength = 0.10;

// Ray (1972), Maetzler (1998), at 0 C
std::complex<double> water_index() {
  constexpr double T = 0.0;
  const double epsinf = 5.27137, epss = 78.54*(1.0-4.579e-3*(T-25.0)+1.190e-5*(T-25.0)*(T-25.0)-2.800e-8*(T-25.0)*(T-25.0)*(T-25.0));
  const double alpha = -16.8129/(T+273.16)+0.0609265, lambdas = 0.00033836*std::exp(2513.98/(T+273.16))*1e-2;
  const double x = std::pow(lambdas/wavelength, 1.0-alpha), s = std::sin(alpha*pi*0.5), c = std::cos(alpha*pi*0.5);
  const double below = 1.0+2.0*x*s+std::pow(lambdas/wavelength, 2.0-2.0*alpha);
  const double re = epsinf+(epss-epsinf)*(x*s+1.0)/below, im = (epss-epsinf)*x*c/below+wavelength*1.25664/1.88496;
  return std::sqrt(std::complex<double>(re, -im));
}
std::complex<double> ice_index() {
  constexpr double TK = 273.16;
  const double f = 2.99e8/wavelength*1e-9, b = 335.0, e = std::exp(b/TK);
  const double beta = (0.0207/TK)*(e/((e-1.0)*(e-1.0)))+1.16e-11*f*f+std::exp(-10.02), theta = 300.0/TK-1.0;
  const double alfa = (0.00504+0.0062*theta)*std::exp(-22.1*theta);
  return std::sqrt(std::conj(std::complex<double>(3.1884, alfa/f+beta*f)));
}

// Maxwell Garnett mixture: spheroids of m2 and m3 with volume fractions v2, v3 in m1
KOKKOS_INLINE_FUNCTION Complex mixture(Complex m1, Complex m2, Complex m3, double v2, double v3) {
  const Complex a = m1*m1, b = m2*m2, c = m3*m3;
  const auto beta = [&](Complex t) { return 2.0*a/(t-a)*(t/(t-a)*Kokkos::log(t/a)-1.0); };
  const Complex b2 = v2*beta(b), b3 = v3*beta(c);
  return Kokkos::sqrt(((1.0-v2-v3)*a+b2*b+b3*c)/(1.0-v2-v3+b2+b3));
}
} // namespace

Reflectivity::Reflectivity(const Params& p) {
  m_rain = {pi*double(p.rhow), p.lamminr, p.lammaxr, p.rhow};
  m_snow = {p.cons[1], p.lammins, p.lammaxs, p.rhosn};
  m_graupel = {p.cons[2], p.lamming, p.lammaxg, p.rhog};
  const auto w = water_index(), i = ice_index();
  m_water = Complex(w.real(), w.imag());
  m_ice = Complex(i.real(), i.imag());
  m_kw = std::norm((w*w-1.0)/(w*w+2.0));
  // bins from 0.1 mm to 2 cm (snow) and 5 cm (graupel), equal in log(D)
  m_bins = Kokkos::View<double*[2][2], Device>("reflectivity_bins", nbins);
  const auto h = Kokkos::create_mirror_view(m_bins);
  for (int s = 0; s < 2; ++s) {
    const double first = 100.0e-6, last = s ? 0.05 : 0.02;
    auto edge = [&](int n) { return first*std::exp(double(n)/nbins*std::log(last/first)); };
    for (int n = 0; n < nbins; ++n) {
      // composite Simpson over bins 1 to 101, of which the Fortran uses 100
      const double simpson = n == 0 ? 1.0/3.0 : n%2 ? 4.0/3.0 : 2.0/3.0;
      h(n, 0, s) = std::sqrt(edge(n)*edge(n + 1));
      h(n, 1, s) = (edge(n + 1)-edge(n))*simpson;
    }
  }
  Kokkos::deep_copy(m_bins, h);
}

// slope and intercept of an exponential distribution, limited as in the scheme
KOKKOS_FUNCTION void Reflectivity::distribution(const Species& s, double r, double n, double rho, double& lam, double& n0) const {
  lam = Kokkos::cbrt(s.c*n/r);
  n0 = n*lam/rho;
  if (lam < s.lammin || lam > s.lammax) {
    lam = lam < s.lammin ? s.lammin : s.lammax;
    n0 = lam*lam*lam*lam*r/s.c;
  }
}

// rayleigh_soak_wetgraupel, summed over the sizes
KOKKOS_FUNCTION double Reflectivity::melting(const Species& s, int which, double lam, double n0, double fmelt) const {
  constexpr double rho_i = 900.0, rho_w = 1000.0, outside = 0.7;
  const double fm = Kokkos::fmin(Kokkos::fmax(fmelt, 0.0), 1.0), mra = outside+(1.0-outside)*fm;
  const double rhog = Kokkos::fmax(Kokkos::fmin(s.rhox, rho_i), 10.0);
  // volume of a particle per mass before and after melting
  const double vg = 1.0/rhog;
  double vol = vg*(1.0-mra*fm);
  if (mra > 1.0-rhog/rho_w && fm > (rho_i-rhog)/(mra*rho_i-rhog+rho_i*rhog/rho_w)) vol = (1.0-fm)/rho_i+fm/rho_w;
  const double ice = (1.0-fm)/(vol*rho_i), water = fm/(rho_w*vol), air = 1.0-ice-water;
  // The mixture is the same for all sizes: ice in water, and air in that
  const Complex m_air(1.0, 0.0);
  const double v_ice = ice/Kokkos::fmax(ice+water, 1.0e-10);
  const Complex inner = mixture(m_water, m_air, m_ice, 0.0, v_ice);
  const Complex core = mixture(inner, m_air, 2.0*m_air, air, 0.0), c2 = core*core;
  const double k = Kokkos::abs((c2-1.0)/(c2+2.0));
  double eta = 0;
  for (int n = 0; n < nbins; ++n) {
    const double d = m_bins(n, 0, which), x = pi*s.rhox/6.0*d*d*d, large = 6.0/pi*vol*x;      // diameter**3 of the melting particle
    eta += n0*Kokkos::exp(-d*lam)*large*large*m_bins(n, 1, which);
  }
  return k*k*eta/m_kw;
}

KOKKOS_FUNCTION Real Reflectivity::dbz(const Point& x, int k, const Reference& ref) const {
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
