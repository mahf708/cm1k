#ifndef CM1K_REFLECTIVITY_HPP
#define CM1K_REFLECTIVITY_HPP

#include "microphysics/cm1k_morrison.hpp"

namespace cm1k::morrison {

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
  KOKKOS_FUNCTION Real dbz(const Point& x, int k, const Reference& r) const;

private:
  static constexpr int nbins = 100;
  KOKKOS_INLINE_FUNCTION static double content(Real q, Real rho) { return q > 1.0e-12_r ? double(q)*double(rho) : 1.0e-12; }
  struct Species { double c, lammin, lammax, rhox; };         // mass coefficient times 6 (m = c/6 D**3), limits, density
  KOKKOS_FUNCTION void distribution(const Species& s, double r, double n, double rho, double& lam, double& n0) const;
  KOKKOS_FUNCTION double melting(const Species& s, int which, double lam, double n0, double fmelt) const;
  Species m_rain, m_snow, m_graupel;
  Kokkos::complex<double> m_water, m_ice;                     // refractive indices
  double m_kw;
  Kokkos::View<double*[2][2], Device> m_bins;                 // diameter; width times Simpson weight; for snow, graupel
};

} // namespace cm1k::morrison

#endif
