#include "microphysics/cm1k_reflectivity.hpp"

#include <cmath>
#include <complex>

namespace cm1k::morrison {

namespace {
using Complex = Kokkos::complex<double>;
constexpr double pi = radar::pi, wavelength = 0.10;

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

} // namespace cm1k::morrison
