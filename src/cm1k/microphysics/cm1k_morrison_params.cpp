// morrison.F GRAUPEL_INIT. Operation order follows the Fortran: a*b*c and a*b/c
// from the left, a real exponent is pow().
#include "microphysics/cm1k_morrison_impl.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace cm1k::morrison {

void Options::check() const {
  auto need = [](bool ok, const std::string& what) {
    if (!ok) throw std::runtime_error("cm1k morrison: " + what);
  };
  need(ihail == 0 || ihail == 1, "ihail must be 0 or 1");
  need(irain == 0 || irain == 1, "irain must be 0 or 1");
  need(rain_fall >= 0 && rain_fall <= 2, "rain_fall must be 0, 1 or 2");
  need(rain_vent == 0 || rain_vent == 1, "rain_vent must be 0 or 1");
  need(drop_fall >= 0 && auto_fac >= 0 && auto_nd >= 0, "drop_fall, auto_fac and auto_nd must not be negative");
  need(irain == 0 || (auto_fac == 1 && auto_nd == 0), "auto_fac and auto_nd need irain = 0");
  need(eqtset == 1 || eqtset == 2, "eqtset must be 1 or 2");
  need(!fix_rounding || eqtset == 2, "fix_mp_rounding needs eqtset = 2");
  need(radopt >= 0 && radopt <= 2, "radopt must be 0, 1 or 2");
  need(ndcnst > 1.0e-6_r, "ndcnst must be positive");        // param.F
}

// A constant to the third power, which gfortran folds at compile time with
// one rounding.
static Real cubed(Real x) {
  const long double y = x;
  return Real(y * y * y);
}

Params Params::init(const Options& o) {
  using impl::gamma;
  using impl::PI;
  Params P;
  P.ihail = o.ihail;
  P.irain = o.irain;
  P.rain_fall = o.rain_fall;
  P.drop_fall = o.drop_fall;
  P.auto_fac = o.auto_fac;
  P.auto_nd = o.auto_nd;
  P.ndcnst = o.ndcnst;

  // FALLSPEED PARAMETERS (V=AD^B)
  P.ai = 700.0_r;
  P.ac = 3.0e7_r;
  P.as = 11.72_r;
  P.ar = 841.99667_r;
  P.bi = 1.0_r;
  P.bc = 2.0_r;
  P.bs = 0.41_r;
  P.br = 0.8_r;
  if (P.ihail == 0) {
    P.ag = 19.3_r;
    P.bg = 0.37_r;
  } else {
    P.ag = 114.5_r;
    P.bg = 0.5_r;
  }

  // CONSTANTS AND PARAMETERS
  P.r = 287.04_r;
  P.rv = 461.5_r;
  P.cp = 1005.7_r;
  P.ep_2 = P.r / P.rv;
  P.cv = P.cp - P.r;
  P.cvv = 1408.5_r;
  P.cpv = 1870.0_r;
  P.cpl = 4190.0_r;
  P.cpi = 2106.0_r;
  P.xlv0 = 2501000.0_r;
  P.xls0 = 2834000.0_r;
  P.lv1 = P.xlv0 + (P.cpl - P.cpv) * 273.15_r;
  P.lv2 = P.cpl - P.cpv;
  P.ls1 = P.xls0 + (P.cpi - P.cpv) * 273.15_r;
  P.ls2 = P.cpi - P.cpv;
  P.tmelt = 273.15_r;
  P.rhosu = 85000.0_r / (P.r * P.tmelt);
  P.rhow = 997.0_r;
  P.rhoi = 500.0_r;
  P.rhosn = 100.0_r;
  P.rhog = (P.ihail == 0) ? 400.0_r : 900.0_r;
  P.aimm = 0.66_r;
  P.bimm = 100.0_r;
  P.ecr = 1.0_r;
  P.dcs = 125.0e-6_r;
  // (10.E-6_r)**3 and (5.E-6_r)**3 are folded by gfortran (correctly rounded);
  // for these two the multiplication chain gives the same double.
  P.mi0 = 4.0_r / 3.0_r * PI * P.rhoi * cubed(10.0e-6_r);
  P.mg0 = 1.6e-10_r;
  P.f1s = 0.86_r;
  P.f2s = 0.28_r;
  P.f1r = o.rain_vent == 1 ? 0.78_r : 1.0_r;     // 0.78+0.308*Sc**(1/3)*Re**(1/2); without ventilation a drop at rest, 1
  P.f2r = o.rain_vent == 1 ? 0.308_r : 0.0_r;
  P.g = 9.81_r;
  P.qsmall = 1.0e-14_r;
  P.qthr = 1.0e-10_r;
  P.eii = 0.1_r;
  P.eci = 0.7_r;
  P.cpw = P.cpl;

  // SIZE DISTRIBUTION PARAMETERS
  P.ci = P.rhoi * PI / 6.0_r;
  P.di = 3.0_r;
  P.cs = P.rhosn * PI / 6.0_r;
  P.ds = 3.0_r;
  P.cg = P.rhog * PI / 6.0_r;
  P.dg = 3.0_r;

  P.rin = 0.1e-6_r;
  P.mmult = 4.0_r / 3.0_r * PI * P.rhoi * cubed(5.0e-6_r);

  // SIZE LIMITS FOR LAMBDA
  P.lammaxi = 1.0_r / 1.0e-6_r;
  P.lammini = 1.0_r / (2.0_r * P.dcs + 100.0e-6_r);
  P.lammaxr = 1.0_r / 20.0e-6_r;
  P.lamminr = 1.0_r / 2800.0e-6_r;
  P.d_b = 300.0e-6_r;
  P.lammaxs = 1.0_r / 10.0e-6_r;
  P.lammins = 1.0_r / 2000.0e-6_r;
  P.lammaxg = 1.0_r / 20.0e-6_r;
  P.lamming = 1.0_r / 2000.0e-6_r;

  // CONSTANTS FOR EFFICIENCY
  Real* C = P.cons;
  C[0] = 0.0_r;
  C[1] = gamma(1.0_r + P.ds) * P.cs;
  C[2] = gamma(1.0_r + P.dg) * P.cg;
  C[3] = gamma(4.0_r + P.bs) / 6.0_r;
  C[4] = gamma(4.0_r + P.br) / 6.0_r;
  C[5] = gamma(1.0_r + P.bs);
  C[6] = gamma(1.0_r + P.br);
  C[7] = gamma(4.0_r + P.bg) / 6.0_r;
  C[8] = gamma(1.0_r + P.bg);
  C[9] = gamma(5.0_r / 2.0_r + P.br / 2.0_r);
  C[10] = gamma(5.0_r / 2.0_r + P.bs / 2.0_r);
  C[11] = gamma(5.0_r / 2.0_r + P.bg / 2.0_r);
  C[12] = gamma(1.0_r + P.di) * P.ci;
  C[13] = gamma(P.bs + 3.0_r) * PI / 4.0_r * P.eci;
  C[14] = gamma(P.bg + 3.0_r) * PI / 4.0_r * P.eci;
  C[15] = -1108.0_r * P.eii * std::pow(PI, (1.0_r - P.bs) / 3.0_r) * std::pow(P.rhosn, (-2.0_r - P.bs) / 3.0_r) /
          (4.0_r * 720.0_r);
  C[16] = gamma(P.bi + 3.0_r) * PI / 4.0_r * P.eci;
  C[17] = 4.0_r * 2.0_r * 3.0_r * P.rhosu * PI * P.eci * P.eci * gamma(2.0_r * P.bs + 2.0_r) / (8.0_r * (P.rhog - P.rhosn));
  C[18] = P.rhosn * P.rhosn;
  C[19] = P.rhow * P.rhow;
  C[20] = 20.0_r * PI * PI * P.rhow * P.bimm;
  C[21] = 4.0_r / (P.dcs * P.rhoi);
  C[22] = PI * P.rhoi * ((P.dcs * P.dcs) * P.dcs) / 6.0_r;
  C[23] = PI / 4.0_r * P.eii * gamma(P.bs + 3.0_r);
  C[24] = PI / 4.0_r * P.ecr * gamma(P.br + 3.0_r);
  C[25] = PI * PI / 24.0_r * P.rhow * P.ecr * gamma(P.br + 6.0_r);
  C[26] = PI / 6.0_r * P.rhow;
  C[27] = gamma(1.0_r + P.bi);
  C[28] = gamma(4.0_r + P.bi) / 6.0_r;
  // (25.E-6_r)**3 is folded by gfortran to the correctly rounded cube, which
  // is one ulp away from (x*x)*x: cubed(25.0e-6_r)._r
  C[29] = 4.0_r / 3.0_r * PI * P.rhow * cubed(25.0e-6_r);
  C[30] = 4.0_r / 3.0_r * PI * P.rhow;
  C[31] = PI * PI * P.ecr * P.rhosn;
  C[32] = PI / 2.0_r * P.ecr;
  C[33] = PI * PI * P.ecr * P.rhog;
  C[34] = 5.0_r / 2.0_r + P.br / 2.0_r;
  C[35] = 5.0_r / 2.0_r + P.bs / 2.0_r;
  C[36] = 5.0_r / 2.0_r + P.bg / 2.0_r;
  C[37] = 4.0_r * PI * 1.38e-23_r / (6.0_r * PI * P.rin);
  C[38] = PI * PI / 3.0_r * P.rhow;
  C[39] = PI * PI / 36.0_r * P.rhow * P.bimm;
  C[40] = PI / 6.0_r * P.bimm;
  C[41] = PI * PI * P.ecr * P.rhow;

  // testcase = 5 (Ackerman et al. 2009, eq. 7): Stokes fall speed, mean over the droplet mass, sigma_g = 1.5
  const Real log_sigma = std::log(1.5_r);
  P.fall_c1 = 1.19e8_r * std::pow(3.0_r / (4.0_r * PI * P.rhow * P.ndcnst * 1.0e6_r), 2.0_r / 3.0_r);
  P.fall_c2 = std::exp(5.0_r * (log_sigma * log_sigma));

  // Seifert-Beheng: droplet shape parameter nu as a function of pgam
  const Real dnu[16] = {-0.557_r, -0.557_r, -0.430_r, -0.307_r, -0.186_r, -0.067_r, 0.050_r, 0.167_r,
                        0.282_r,  0.397_r,  0.512_r,  0.626_r,  0.739_r,  0.853_r,  0.966_r, 0.966_r};
  P.dnu[0] = 0.0_r;
  for (int n = 0; n < 16; ++n) P.dnu[n + 1] = dnu[n];
  return P;
}

} // namespace cm1k::morrison
