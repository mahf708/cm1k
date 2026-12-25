// morrison.F MP_GRAUPEL / M2005MICRO_GRAUPEL and the ptype = 5 branch of
// mp_driver.F, one thread per column. Operation order and parentheses follow
// the Fortran exactly (a*b*c and a*b/c from the left; x**n for a constant
// integer n is gfortran's multiplication chain: (x*x)*x, (x*x)*(x*x); a real
// exponent is pow), so that results match it bit for bit.
//
// Literals are Real(x) here, not x_r: nvcc 13.2 fails to find the literal
// operator after some Kokkos view accesses in this file. Every one was checked
// to round to the same float either way.
#include "microphysics/cm1k_morrison_impl.hpp"

#include "share/cm1k_comm.hpp"
#include "share/cm1k_constants.hpp"
#include "share/cm1k_saturation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace cm1k::morrison {

namespace {

using impl::fmax2;
using impl::fmin2;
using impl::PI;

// Work variables: M2005MICRO's column arrays that live across its k loops.
enum WorkVar {
  W_QCT = 0, W_QIT, W_QNIT, W_QRT, W_NCT, W_NIT, W_NST, W_NRT, W_TT, W_QVT, W_QGT, W_NGT,   // *3DTEN
  W_QRS, W_QIS, W_QNIS, W_QCS, W_QGS,                                                     // *STEN
  W_FR, W_FI, W_FNI, W_FS, W_FNS, W_FNR, W_FC, W_FNC, W_FG, W_FNG,
  W_NC, W_NZERO,                                                                            // zero at the start
  W_ECND = W_NZERO, W_EDEP, W_EFRZ,
  W_AIN, W_ARN, W_ASN, W_ACN, W_AGN,
  W_LAMI, W_P, W_T, W_TOLD, W_QVOLD, W_TREST,
  W_DUMI, W_DUMQS, W_DUMR, W_DUMFNI, W_DUMFNS, W_DUMFNR, W_DUMC, W_DUMFNC, W_DUMG, W_DUMFNG,
  NWORK
};

// do_subcloud_homog: rain evaporation (kg/kg/s) and its cooling (K/s), new temperature, old temperature and vapour
enum HomVar { H_PRE = 1, H_TPRE, H_T, H_TOLD, H_QVOLD, NHOM = H_QVOLD };

KOKKOS_INLINE_FUNCTION Real sq(Real x) { return x * x; }
KOKKOS_INLINE_FUNCTION Real cube(Real x) { return (x * x) * x; }
KOKKOS_INLINE_FUNCTION Real pow4(Real x) { const Real x2 = x * x; return x2 * x2; }
KOKKOS_INLINE_FUNCTION Real pw(Real x, Real y) { return libm::pow(x, y); }

struct Column {
  Params p;
  int nk, eqtset, radopt;
  bool getvt, dorad, dorad6, fix_clip, lognormal, fix_round;
  Real rd, cp;   // of constants.F
  Real dt, rdt, tsmall, qsmall;
  FArray1 pi0, th0, dzq;
  FArray3 t, prs, rho, pp3d, th3d;
  FArray4 q;
  Kokkos::View<Real***, Device> wk;
  Output out;
  int khom = 0;          // do_subcloud_homog: the subcloud layer is levels 1..khom; 0 without the option
  FArray4 hom;           // (i,j,k,H_*) there: what homogenize() needs of each column

  // mp_driver / MP_GRAUPEL on column (i,j), using work slot ic
  KOKKOS_INLINE_FUNCTION void driver(int i, int j, int ic, int& err) const;
  KOKKOS_INLINE_FUNCTION void mp_graupel(int i, int j, int ic, int& err) const;
  KOKKOS_INLINE_FUNCTION bool clear(int i, int j) const;
  KOKKOS_INLINE_FUNCTION void finish(int i, int j, int k, Real tnew, Real told, Real qvold) const;
  KOKKOS_INLINE_FUNCTION void finish_double(int i, int j, int k, double tnew) const;

private:
  KOKKOS_INLINE_FUNCTION void column(int i, int j, int ic, int& err) const;
  KOKKOS_INLINE_FUNCTION int micro(int i, int j, int ic, Real& precrt) const;
  KOKKOS_INLINE_FUNCTION void pdefq(int i, int j, int n, Real rmax) const;
  KOKKOS_INLINE_FUNCTION void refill(int i, int j, int ic) const;

  // Seifert-Beheng shape parameter, interpolated in dnu
  KOKKOS_INLINE_FUNCTION Real nu_of_pgam(Real pgam) const {
    const int n = int(pgam);
    return p.dnu[n] + (p.dnu[n + 1] - p.dnu[n]) * (pgam - Real(n));
  }
  // cloud water to rain: mass rate, loss of droplets, gain of drops
  KOKKOS_INLINE_FUNCTION void autoconversion(Real qc, Real qr, Real nc, Real rho_k, Real nu, Real& prc, Real& nprc,
                                             Real& nprc1) const {
    if (p.irain == 0) {
      // auto_nd also in the limits below: with 20 per cm3 and 1 g/kg droplets are as heavy as the new drizzle drops, and nc then limits their number
      if (p.auto_nd > Real(0.0)) nc = p.auto_nd * Real(1.0e6) / rho_k;
      prc = Real(1350.0) * pw(qc, Real(2.47)) * pw(nc / Real(1.0e6) * rho_k, -Real(1.79));
      if (p.auto_fac != Real(1.0)) prc = prc * p.auto_fac;
      nprc1 = prc / p.cons[29];
      nprc = prc / (qc / nc);
      nprc = fmin2(nprc, nc / dt);
      nprc1 = fmin2(nprc1, nprc);
    } else {
      const Real dum = Real(1.0) - qc / (qc + qr);
      const Real dum1 = Real(600.0) * pw(dum, Real(0.68)) * cube(Real(1.0) - pw(dum, Real(0.68)));
      prc = Real(9.44e9) / (Real(20.0) * Real(2.6e-7)) * (nu + Real(2.0)) * (nu + Real(4.0)) / sq(nu + Real(1.0)) *
            pow4(rho_k * qc / Real(1000.0)) / sq(rho_k * nc / Real(1.0e6)) * (Real(1.0) + dum1 / sq(Real(1.0) - dum)) * Real(1000.0) /
            rho_k;
      nprc = prc * Real(2.0) / Real(2.6e-7) * Real(1000.0);
      nprc1 = Real(0.5) * nprc;
    }
  }
  // accretion of cloud water by rain: mass rate, loss of droplets
  KOKKOS_INLINE_FUNCTION void accretion(Real qc, Real qr, Real nc, Real rho_k, Real& pra, Real& npra) const {
    if (p.irain == 0) {
      pra = Real(67.0) * pw(qc * qr, Real(1.15));
      npra = pra / (qc / nc);
    } else {
      const Real dum = Real(1.0) - qc / (qc + qr);
      const Real dum1 = pow4(dum / (dum + Real(5.0e-4)));
      pra = Real(5.78e3) * rho_k / Real(1000.0) * qc * qr * dum1;
      npra = pra * rho_k / Real(1000.0) * (nc * rho_k / Real(1.0e6)) / (qc * rho_k / Real(1000.0)) * Real(1.0e6) / rho_k;
    }
  }
  // cm1k option rain_fall: fall speeds of rain mass and number for an exponential spectrum of slope lamr.
  // Against rain_fall = 2, Morrison's 842*D**0.8 is 1.8 to 1.2 times too fast in mass and 4.3 to 2.4 times in number
  // at mean volume diameters of 50 to 100 micron.
  // 1 mm/s at least: fallout takes a speed below 1.0e-10 for an empty level.
  KOKKOS_INLINE_FUNCTION void rain_speeds(Real lamr, Real rho_k, Real& um, Real& un) const {
    if (p.rain_fall == 2) {
      // Beard (1976) at 283 K and 960 hPa, averaged over the spectrum: fit in the mean volume diameter, 35 micron to 5 mm
      // (within 0.5% for mass, 1.2% for number); below, as the square of the diameter
      const Real dv = Real(1.8171206e6) / lamr, d = fmin2(fmax2(dv, Real(35.0)), Real(5000.0)), x = libm::log(d / Real(200.0));
      um = libm::exp(Real(0.56875) + x * (Real(1.05473) + x * (-Real(0.12904) + x * (-Real(0.00874) + x * (-Real(0.00763) + x * Real(0.00202))))));
      un = libm::exp(-Real(1.06194) + x * (Real(1.33955) + x * (-Real(0.14500) + x * Real(0.00086))));
      const Real small = sq(fmin2(dv / Real(35.0), Real(1.0)));
      um = um * small;
      un = un * small;
    } else if (p.irain == 0) {
      // Khairoutdinov-Kogan (2000), of the mean volume radius in micron; D**3 averages 6/lamr**3
      const Real r = Real(0.5e6) * Real(1.8171206) / lamr;
      um = Real(0.012) * r - Real(0.2);
      un = Real(0.007) * r - Real(0.1);
    } else {
      // Seifert-Beheng: 9.65 - 10.3*exp(-600*D) times (rho0/rho)**(1/2), rho0 = 1.225
      const Real s = Real(1.0) / (Real(1.0) + Real(600.0) / lamr), c = pw(Real(1.225) / rho_k, Real(0.5));
      um = c * (Real(9.65) - Real(10.3) * pow4(s));
      un = c * (Real(9.65) - Real(10.3) * s);
    }
    um = fmax2(um, Real(1.0e-3));
    un = fmax2(un, Real(1.0e-3));
  }
};

// Column arrays of M2005MICRO_GRAUPEL as macros on column (i, j), so that the
// code below reads like the Fortran.
#define QC3D(k) q(i, j, k, nqc)
#define QI3D(k) q(i, j, k, nqi)
#define QNI3D(k) q(i, j, k, nqs)
#define QR3D(k) q(i, j, k, nqr)
#define QG3D(k) q(i, j, k, nqg)
#define QV3D(k) q(i, j, k, nqv)
#define NI3D(k) q(i, j, k, nnci)
#define NS3D(k) q(i, j, k, nncs)
#define NR3D(k) q(i, j, k, nncr)
#define NG3D(k) q(i, j, k, nncg)
#define NC3D(k) wk(ic, W_NC, k)
#define T3D(k) wk(ic, W_T, k)
#define PRES(k) wk(ic, W_P, k)
#define RHO(k) rho(i, j, k)
#define DZQ(k) dzq(k)
#define QC3DTEN(k) wk(ic, W_QCT, k)
#define QI3DTEN(k) wk(ic, W_QIT, k)
#define QNI3DTEN(k) wk(ic, W_QNIT, k)
#define QR3DTEN(k) wk(ic, W_QRT, k)
#define NC3DTEN(k) wk(ic, W_NCT, k)
#define NI3DTEN(k) wk(ic, W_NIT, k)
#define NS3DTEN(k) wk(ic, W_NST, k)
#define NR3DTEN(k) wk(ic, W_NRT, k)
#define T3DTEN(k) wk(ic, W_TT, k)
#define QV3DTEN(k) wk(ic, W_QVT, k)
#define QG3DTEN(k) wk(ic, W_QGT, k)
#define NG3DTEN(k) wk(ic, W_NGT, k)
#define QRSTEN(k) wk(ic, W_QRS, k)
#define QISTEN(k) wk(ic, W_QIS, k)
#define QNISTEN(k) wk(ic, W_QNIS, k)
#define QCSTEN(k) wk(ic, W_QCS, k)
#define QGSTEN(k) wk(ic, W_QGS, k)
#define ECND(k) wk(ic, W_ECND, k)
#define EDEP(k) wk(ic, W_EDEP, k)
#define EFRZ(k) wk(ic, W_EFRZ, k)
#define AIN(k) wk(ic, W_AIN, k)
#define ARN(k) wk(ic, W_ARN, k)
#define ASN(k) wk(ic, W_ASN, k)
#define ACN(k) wk(ic, W_ACN, k)
#define AGN(k) wk(ic, W_AGN, k)
#define LAMI(k) wk(ic, W_LAMI, k)
#define FR(k) wk(ic, W_FR, k)
#define FI(k) wk(ic, W_FI, k)
#define FNI(k) wk(ic, W_FNI, k)
#define FS(k) wk(ic, W_FS, k)
#define FNS(k) wk(ic, W_FNS, k)
#define FNR(k) wk(ic, W_FNR, k)
#define FC(k) wk(ic, W_FC, k)
#define FNC(k) wk(ic, W_FNC, k)
#define FG(k) wk(ic, W_FG, k)
#define FNG(k) wk(ic, W_FNG, k)
#define DUMI(k) wk(ic, W_DUMI, k)
#define DUMQS(k) wk(ic, W_DUMQS, k)
#define DUMR(k) wk(ic, W_DUMR, k)
#define DUMFNI(k) wk(ic, W_DUMFNI, k)
#define DUMFNS(k) wk(ic, W_DUMFNS, k)
#define DUMFNR(k) wk(ic, W_DUMFNR, k)
#define DUMC(k) wk(ic, W_DUMC, k)
#define DUMFNC(k) wk(ic, W_DUMFNC, k)
#define DUMG(k) wk(ic, W_DUMG, k)
#define DUMFNG(k) wk(ic, W_DUMFNG, k)

KOKKOS_INLINE_FUNCTION int Column::micro(int i, int j, int ic, Real& precrt) const {
  const Params& P = p;
  const Real* CONS = P.cons;
  const Real DT = dt, RDT = rdt;
  const int KTS = 1, KTE = nk;
  int iflag = 0;
  int LTRUE = 0;

  if (dorad) {
    for (int k = KTS; k <= KTE; ++k) {
      out.effc(i, j, k) = Real(25.0);
      out.effi(i, j, k) = Real(25.0);
      out.effs(i, j, k) = Real(25.0);
      if (dorad6) out.effr(i, j, k) = out.effg(i, j, k) = out.effis(i, j, k) = Real(25.0);
    }
  }

  // scalars that persist across k in the Fortran
  Real EPSR = Real(0.0), EPSI = Real(0.0), EPSS = Real(0.0), EPSG = Real(0.0);
  Real FMULT = Real(0.0);

  //-------------------------------------------------------------- kloop1
  for (int k = KTS; k <= KTE; ++k) {
    const Real XXLV = P.lv1 - P.lv2 * T3D(k);
    const Real XXLS = P.ls1 - P.ls2 * T3D(k);
    const Real CPM = P.cp * (Real(1.0) + Real(0.887) * QV3D(k));
    if (eqtset == 2) {
      const Real cvm = Real(1.0) / (P.cv + P.cvv * QV3D(k) + P.cpl * (QC3D(k) + QR3D(k)) +
                              P.cpi * (QI3D(k) + QNI3D(k) + QG3D(k)));
      ECND(k) = (XXLV - P.rv * T3D(k)) * cvm;
      EDEP(k) = (XXLS - P.rv * T3D(k)) * cvm;
      EFRZ(k) = (XXLS - XXLV) * cvm;
    } else {
      ECND(k) = XXLV / CPM;
      EDEP(k) = XXLS / CPM;
      EFRZ(k) = (XXLS - XXLV) / CPM;
    }

    Real EVS = fmin2(PRES(k) * Real(0.5), Real(611.2) * libm::exp(Real(17.67) * (T3D(k) - Real(273.15)) / (T3D(k) - Real(29.65))));
    Real EIS = fmin2(PRES(k) * Real(0.5), Real(611.2) * libm::exp(Real(21.8745584) * (T3D(k) - Real(273.15)) / (T3D(k) - Real(7.66))));
    if (EIS > EVS) EIS = EVS;
    const Real QVS = P.ep_2 * EVS / (PRES(k) - EVS);
    const Real QVI = P.ep_2 * EIS / (PRES(k) - EIS);
    const Real QVQVS = QV3D(k) / QVS;
    const Real QVQVSI = QV3D(k) / QVI;
    const Real rho_k = RHO(k);

    if (QVQVS < Real(0.9)) {
      if (QR3D(k) < P.qthr) {
        QV3D(k) = QV3D(k) + QR3D(k);
        T3D(k) = T3D(k) - QR3D(k) * ECND(k);
        QR3D(k) = Real(0.0);
      }
      if (QC3D(k) < P.qthr) {
        QV3D(k) = QV3D(k) + QC3D(k);
        T3D(k) = T3D(k) - QC3D(k) * ECND(k);
        QC3D(k) = Real(0.0);
      }
    }
    if (QVQVSI < Real(0.9)) {
      if (QI3D(k) < P.qthr) {
        QV3D(k) = QV3D(k) + QI3D(k);
        T3D(k) = T3D(k) - QI3D(k) * EDEP(k);
        QI3D(k) = Real(0.0);
      }
      if (QNI3D(k) < P.qthr) {
        QV3D(k) = QV3D(k) + QNI3D(k);
        T3D(k) = T3D(k) - QNI3D(k) * EDEP(k);
        QNI3D(k) = Real(0.0);
      }
      if (QG3D(k) < P.qthr) {
        QV3D(k) = QV3D(k) + QG3D(k);
        T3D(k) = T3D(k) - QG3D(k) * EDEP(k);
        QG3D(k) = Real(0.0);
      }
    }

    const Real XLF = XXLS - XXLV;

    if (QC3D(k) < P.qsmall) { QC3D(k) = Real(0.0); NC3D(k) = Real(0.0); }
    if (QR3D(k) < P.qsmall) { QR3D(k) = Real(0.0); NR3D(k) = Real(0.0); }
    if (QI3D(k) < P.qsmall) { QI3D(k) = Real(0.0); NI3D(k) = Real(0.0); }
    if (QNI3D(k) < P.qsmall) { QNI3D(k) = Real(0.0); NS3D(k) = Real(0.0); }
    if (QG3D(k) < P.qsmall) { QG3D(k) = Real(0.0); NG3D(k) = Real(0.0); }

    QRSTEN(k) = Real(0.0);
    QISTEN(k) = Real(0.0);
    QNISTEN(k) = Real(0.0);
    QCSTEN(k) = Real(0.0);
    QGSTEN(k) = Real(0.0);

    const Real MU = Real(1.496e-6) * pw(T3D(k), Real(1.5)) / (T3D(k) + Real(120.0));
    Real DUM = pw(P.rhosu / rho_k, Real(0.54));
    AIN(k) = pw(P.rhosu / rho_k, Real(0.35)) * P.ai;
    ARN(k) = DUM * P.ar;
    ASN(k) = DUM * P.as;
    ACN(k) = P.g * P.rhow / (Real(18.0) * MU);
    AGN(k) = DUM * P.ag;
    LAMI(k) = Real(0.0);

    if (QC3D(k) < P.qsmall && QI3D(k) < P.qsmall && QNI3D(k) < P.qsmall && QR3D(k) < P.qsmall &&
        QG3D(k) < P.qsmall) {
      if (T3D(k) < P.tmelt && QVQVSI < Real(0.999)) continue;   // GOTO 200
      if (T3D(k) >= P.tmelt && QVQVS < Real(0.999)) continue;   // GOTO 200
    }

    const Real KAP = Real(1.414e3) * MU;
    const Real DV = Real(8.794e-5) * pw(T3D(k), Real(1.81)) / PRES(k);
    const Real SC = MU / (rho_k * DV);
    DUM = (P.rv * sq(T3D(k)));
    const Real DQSDT = XXLV * QVS / DUM;
    const Real DQSIDT = XXLS * QVI / DUM;
    const Real ABI = Real(1.0) + DQSIDT * XXLS / CPM;
    const Real AB = Real(1.0) + DQSDT * XXLV / CPM;

    // per-level values (arrays in the Fortran, only used at this k)
    Real LAMC = Real(0.0), LAMR = Real(0.0), LAMS = Real(0.0), LAMG = Real(0.0), N0RR = Real(0.0), N0S = Real(0.0), N0G = Real(0.0), N0I = Real(0.0);
    Real PGAM = Real(0.0), NU = Real(0.0), CDIST1 = Real(0.0);
    Real DUM1, RATIO;
    Real UMS, UMR, UNS, UNR, UMG, UNG;

    if (T3D(k) >= P.tmelt) {
      //=========================================================== T >= Real(273.15)
      NC3D(k) = P.ndcnst * Real(1.0e6) / rho_k;

      if (QNI3D(k) < Real(1.0e-6)) {
        QR3D(k) = QR3D(k) + QNI3D(k);
        NR3D(k) = NR3D(k) + NS3D(k);
        T3D(k) = T3D(k) - QNI3D(k) * EFRZ(k);
        QNI3D(k) = Real(0.0);
        NS3D(k) = Real(0.0);
      }
      if (QG3D(k) < Real(1.0e-6)) {
        QR3D(k) = QR3D(k) + QG3D(k);
        NR3D(k) = NR3D(k) + NG3D(k);
        T3D(k) = T3D(k) - QG3D(k) * EFRZ(k);
        QG3D(k) = Real(0.0);
        NG3D(k) = Real(0.0);
      }

      if (!(QC3D(k) < P.qsmall && QNI3D(k) < Real(1.0e-8) && QR3D(k) < P.qsmall && QG3D(k) < Real(1.0e-8))) {
        NS3D(k) = fmax2(Real(0.0), NS3D(k));
        NR3D(k) = fmax2(Real(0.0), NR3D(k));
        NG3D(k) = fmax2(Real(0.0), NG3D(k));

        // RAIN
        if (QR3D(k) >= P.qsmall) {
          LAMR = pw(PI * P.rhow * NR3D(k) / QR3D(k), Real(1.0) / Real(3.0));
          N0RR = NR3D(k) * LAMR;
          if (LAMR < P.lamminr) {
            LAMR = P.lamminr;
            N0RR = pow4(LAMR) * QR3D(k) / (PI * P.rhow);
            NR3D(k) = N0RR / LAMR;
          } else if (LAMR > P.lammaxr) {
            LAMR = P.lammaxr;
            N0RR = pow4(LAMR) * QR3D(k) / (PI * P.rhow);
            NR3D(k) = N0RR / LAMR;
          }
        }
        // CLOUD DROPLETS
        if (QC3D(k) >= P.qsmall) {
          PGAM = Real(0.0005714) * (NC3D(k) / Real(1.0e6) * rho_k) + Real(0.2714);
          PGAM = Real(1.0) / sq(PGAM) - Real(1.0);
          PGAM = fmax2(PGAM, Real(2.0));
          PGAM = fmin2(PGAM, Real(10.0));
          NU = nu_of_pgam(PGAM);
          LAMC = pw(CONS[26] * NC3D(k) * impl::gamma(PGAM + Real(4.0)) / (QC3D(k) * impl::gamma(PGAM + Real(1.0))),
                    Real(1.0) / Real(3.0));
          const Real LAMMIN = (PGAM + Real(1.0)) / Real(60.0e-6);
          const Real LAMMAX = (PGAM + Real(1.0)) / Real(1.0e-6);
          if (LAMC < LAMMIN) {
            LAMC = LAMMIN;
            NC3D(k) = libm::exp(Real(3.0) * libm::log(LAMC) + libm::log(QC3D(k)) +
                                  libm::log(impl::gamma(PGAM + Real(1.0))) - libm::log(impl::gamma(PGAM + Real(4.0)))) /
                      CONS[26];
          } else if (LAMC > LAMMAX) {
            LAMC = LAMMAX;
            NC3D(k) = libm::exp(Real(3.0) * libm::log(LAMC) + libm::log(QC3D(k)) +
                                  libm::log(impl::gamma(PGAM + Real(1.0))) - libm::log(impl::gamma(PGAM + Real(4.0)))) /
                      CONS[26];
          }
        }
        // SNOW
        if (QNI3D(k) >= P.qsmall) {
          LAMS = pw(CONS[1] * NS3D(k) / QNI3D(k), Real(1.0) / P.ds);
          N0S = NS3D(k) * LAMS;
          if (LAMS < P.lammins) {
            LAMS = P.lammins;
            N0S = pw(LAMS, P.ds + Real(1.0)) * QNI3D(k) / CONS[1];
            NS3D(k) = N0S / LAMS;
          } else if (LAMS > P.lammaxs) {
            LAMS = P.lammaxs;
            N0S = pw(LAMS, P.ds + Real(1.0)) * QNI3D(k) / CONS[1];
            NS3D(k) = N0S / LAMS;
          }
        }
        // GRAUPEL
        if (QG3D(k) >= P.qsmall) {
          LAMG = pw(CONS[2] * NG3D(k) / QG3D(k), Real(1.0) / P.dg);
          N0G = NG3D(k) * LAMG;
          if (LAMG < P.lamming) {
            LAMG = P.lamming;
            N0G = pw(LAMG, P.dg + Real(1.0)) * QG3D(k) / CONS[2];
            NG3D(k) = N0G / LAMG;
          } else if (LAMG > P.lammaxg) {
            LAMG = P.lammaxg;
            N0G = pw(LAMG, P.dg + Real(1.0)) * QG3D(k) / CONS[2];
            NG3D(k) = N0G / LAMG;
          }
        }

        // ZERO OUT PROCESS RATES
        Real PRC = Real(0.0), NPRC = Real(0.0), NPRC1 = Real(0.0), PRA = Real(0.0), NPRA = Real(0.0), NRAGG = Real(0.0), NSMLTS = Real(0.0),
             NSMLTR = Real(0.0), EVPMS = Real(0.0), PRE = Real(0.0), NSUBR = Real(0.0), PRACG = Real(0.0), NPRACG = Real(0.0), PSMLT = Real(0.0),
             PGMLT = Real(0.0), EVPMG = Real(0.0), PRACS = Real(0.0), NGMLTG = Real(0.0), NGMLTR = Real(0.0);

        // AUTOCONVERSION (Khairoutdinov and Kogan 2000)
        if (QC3D(k) >= Real(1.0e-6)) {
          autoconversion(QC3D(k), QR3D(k), NC3D(k), rho_k, NU, PRC, NPRC, NPRC1);
        }

        // COLLECTION OF SNOW BY RAIN ABOVE FREEZING
        if (QR3D(k) >= Real(1.0e-8) && QNI3D(k) >= Real(1.0e-8)) {
          UMS = ASN(k) * CONS[3] / pw(LAMS, P.bs);
          UMR = ARN(k) * CONS[4] / pw(LAMR, P.br);
          UNS = ASN(k) * CONS[5] / pw(LAMS, P.bs);
          UNR = ARN(k) * CONS[6] / pw(LAMR, P.br);
          DUM = pw(P.rhosu / rho_k, Real(0.54));
          UMS = fmin2(UMS, Real(1.2) * DUM);
          UNS = fmin2(UNS, Real(1.2) * DUM);
          UMR = fmin2(UMR, Real(9.1) * DUM);
          UNR = fmin2(UNR, Real(9.1) * DUM);
          PRACS = CONS[41] * (pw(sq(Real(1.2) * UMR - Real(0.95) * UMS) + Real(0.08) * UMS * UMR, Real(0.5)) * rho_k * N0RR * N0S /
                              cube(LAMR) *
                              (Real(5.0) / (cube(LAMR) * LAMS) + Real(2.0) / (sq(LAMR) * sq(LAMS)) + Real(0.5) / (LAMR * cube(LAMS))));
        }

        // COLLECTION OF GRAUPEL BY RAIN ABOVE FREEZING
        if (QR3D(k) >= Real(1.0e-8) && QG3D(k) >= Real(1.0e-8)) {
          UMG = AGN(k) * CONS[7] / pw(LAMG, P.bg);
          UMR = ARN(k) * CONS[4] / pw(LAMR, P.br);
          UNG = AGN(k) * CONS[8] / pw(LAMG, P.bg);
          UNR = ARN(k) * CONS[6] / pw(LAMR, P.br);
          DUM = pw(P.rhosu / rho_k, Real(0.54));
          UMG = fmin2(UMG, Real(20.0) * DUM);
          UNG = fmin2(UNG, Real(20.0) * DUM);
          UMR = fmin2(UMR, Real(9.1) * DUM);
          UNR = fmin2(UNR, Real(9.1) * DUM);
          PRACG = CONS[41] * (pw(sq(Real(1.2) * UMR - Real(0.95) * UMG) + Real(0.08) * UMG * UMR, Real(0.5)) * rho_k * N0RR * N0G /
                              cube(LAMR) *
                              (Real(5.0) / (cube(LAMR) * LAMG) + Real(2.0) / (sq(LAMR) * sq(LAMG)) + Real(0.5) / (LAMR * cube(LAMG))));
          DUM = PRACG / Real(5.2e-7);
          NPRACG = CONS[32] * rho_k * pw(Real(1.7) * sq(UNR - UNG) + Real(0.3) * UNR * UNG, Real(0.5)) * N0RR * N0G *
                   (Real(1.0) / (cube(LAMR) * LAMG) + Real(1.0) / (sq(LAMR) * sq(LAMG)) + Real(1.0) / (LAMR * cube(LAMG)));
          NPRACG = NPRACG - DUM;
        }

        // ACCRETION OF CLOUD LIQUID WATER BY RAIN
        if (QR3D(k) >= Real(1.0e-8) && QC3D(k) >= Real(1.0e-8)) {
          accretion(QC3D(k), QR3D(k), NC3D(k), rho_k, PRA, NPRA);
        }

        // SELF-COLLECTION OF RAIN DROPS (with breakup)
        if (QR3D(k) >= Real(1.0e-8)) {
          DUM1 = P.d_b;
          if (Real(1.0) / LAMR < DUM1) {
            DUM = Real(1.0);
          } else if (Real(1.0) / LAMR >= DUM1) {
            DUM = Real(2.0) - libm::exp(Real(2300.0) * (Real(1.0) / LAMR - DUM1));
          }
          NRAGG = -Real(5.78) * DUM * QR3D(k) * NR3D(k) * rho_k;
        }

        // EVAP OF RAIN
        if (QR3D(k) >= P.qsmall) {
          EPSR = Real(2.0) * PI * N0RR * rho_k * DV *
                 (P.f1r / (LAMR * LAMR) + P.f2r * pw(ARN(k) * rho_k / MU, Real(0.5)) * pw(SC, Real(1.0) / Real(3.0)) * CONS[9] /
                                              (pw(LAMR, CONS[34])));
        } else {
          EPSR = Real(0.0);
        }
        if (QV3D(k) < QVS) {
          PRE = EPSR * (QV3D(k) - QVS) / AB;
          PRE = fmin2(PRE, Real(0.0));
          DUM = QV3D(k) - PRE * DT;
          if (DUM > QVS) PRE = (QV3D(k) - QVS) / DT;
        } else {
          PRE = Real(0.0);
        }

        // MELTING OF SNOW
        if (QNI3D(k) >= Real(1.0e-8)) {
          DUM = -P.cpw / XLF * (T3D(k) - Real(273.15)) * PRACS;
          PSMLT = Real(2.0) * PI * N0S * KAP * (P.tmelt - T3D(k)) / XLF *
                      (P.f1s / (LAMS * LAMS) + P.f2s * pw(ASN(k) * rho_k / MU, Real(0.5)) * pw(SC, Real(1.0) / Real(3.0)) *
                                                   CONS[10] / (pw(LAMS, CONS[35]))) +
                  DUM;
          if (QVQVS < Real(1.0)) {
            EPSS = Real(2.0) * PI * N0S * rho_k * DV *
                   (P.f1s / (LAMS * LAMS) + P.f2s * pw(ASN(k) * rho_k / MU, Real(0.5)) * pw(SC, Real(1.0) / Real(3.0)) * CONS[10] /
                                                (pw(LAMS, CONS[35])));
            EVPMS = (QV3D(k) - QVS) * EPSS / AB;
            EVPMS = fmax2(EVPMS, PSMLT);
            PSMLT = PSMLT - EVPMS;
          }
        }

        // MELTING OF GRAUPEL
        if (QG3D(k) >= Real(1.0e-8)) {
          DUM = -P.cpw / XLF * (T3D(k) - Real(273.15)) * PRACG;
          PGMLT = Real(2.0) * PI * N0G * KAP * (P.tmelt - T3D(k)) / XLF *
                      (P.f1s / (LAMG * LAMG) + P.f2s * pw(AGN(k) * rho_k / MU, Real(0.5)) * pw(SC, Real(1.0) / Real(3.0)) *
                                                   CONS[11] / (pw(LAMG, CONS[36]))) +
                  DUM;
          if (QVQVS < Real(1.0)) {
            EPSG = Real(2.0) * PI * N0G * rho_k * DV *
                   (P.f1s / (LAMG * LAMG) + P.f2s * pw(AGN(k) * rho_k / MU, Real(0.5)) * pw(SC, Real(1.0) / Real(3.0)) * CONS[11] /
                                                (pw(LAMG, CONS[36])));
            EVPMG = (QV3D(k) - QVS) * EPSG / AB;
            EVPMG = fmax2(EVPMG, PGMLT);
            PGMLT = PGMLT - EVPMG;
          }
        }

        PRACG = Real(0.0);
        PRACS = Real(0.0);

        // CONSERVATION OF QC
        DUM = (PRC + PRA) * DT;
        if (DUM > QC3D(k) && QC3D(k) >= P.qsmall) {
          RATIO = QC3D(k) / DUM;
          PRC = PRC * RATIO;
          PRA = PRA * RATIO;
        }
        // CONSERVATION OF SNOW
        DUM = (-PSMLT - EVPMS + PRACS) * DT;
        if (DUM > QNI3D(k) && QNI3D(k) >= P.qsmall) {
          RATIO = QNI3D(k) / DUM;
          PSMLT = PSMLT * RATIO;
          EVPMS = EVPMS * RATIO;
          PRACS = PRACS * RATIO;
        }
        // CONSERVATION OF GRAUPEL
        DUM = (-PGMLT - EVPMG + PRACG) * DT;
        if (DUM > QG3D(k) && QG3D(k) >= P.qsmall) {
          RATIO = QG3D(k) / DUM;
          PGMLT = PGMLT * RATIO;
          EVPMG = EVPMG * RATIO;
          PRACG = PRACG * RATIO;
        }
        // CONSERVATION OF QR
        DUM = (-PRACS - PRACG - PRE - PRA - PRC + PSMLT + PGMLT) * DT;
        if (DUM > QR3D(k) && QR3D(k) >= P.qsmall) {
          RATIO = (QR3D(k) / DT + PRACS + PRACG + PRA + PRC - PSMLT - PGMLT) / (-PRE);
          PRE = PRE * RATIO;
        }
        if (k <= khom) { hom(i, j, k, H_PRE) = PRE; hom(i, j, k, H_TPRE) = PRE * ECND(k); }

        QV3DTEN(k) = QV3DTEN(k) + (-PRE - EVPMS - EVPMG);
        T3DTEN(k) = T3DTEN(k) + (PRE * ECND(k) + (EVPMS + EVPMG) * EDEP(k) + (PSMLT + PGMLT - PRACS - PRACG) * EFRZ(k));
        QC3DTEN(k) = QC3DTEN(k) + (-PRA - PRC);
        QR3DTEN(k) = QR3DTEN(k) + (PRE + PRA + PRC - PSMLT - PGMLT + PRACS + PRACG);
        QNI3DTEN(k) = QNI3DTEN(k) + (PSMLT + EVPMS - PRACS);
        QG3DTEN(k) = QG3DTEN(k) + (PGMLT + EVPMG - PRACG);
        NC3DTEN(k) = NC3DTEN(k) + (-NPRA - NPRC);
        NR3DTEN(k) = NR3DTEN(k) + (NPRC1 + NRAGG - NPRACG);

        if (PRE < Real(0.0)) {
          DUM = PRE * DT / QR3D(k);
          DUM = fmax2(-Real(1.0), DUM);
          NSUBR = DUM * NR3D(k) / DT;
        }
        if (EVPMS + PSMLT < Real(0.0)) {
          DUM = (EVPMS + PSMLT) * DT / QNI3D(k);
          DUM = fmax2(-Real(1.0), DUM);
          NSMLTS = DUM * NS3D(k) / DT;
        }
        if (PSMLT < Real(0.0)) {
          DUM = PSMLT * DT / QNI3D(k);
          DUM = fmax2(-Real(1.0), DUM);
          NSMLTR = DUM * NS3D(k) / DT;
        }
        if (EVPMG + PGMLT < Real(0.0)) {
          DUM = (EVPMG + PGMLT) * DT / QG3D(k);
          DUM = fmax2(-Real(1.0), DUM);
          NGMLTG = DUM * NG3D(k) / DT;
        }
        if (PGMLT < Real(0.0)) {
          DUM = PGMLT * DT / QG3D(k);
          DUM = fmax2(-Real(1.0), DUM);
          NGMLTR = DUM * NG3D(k) / DT;
        }
        NS3DTEN(k) = NS3DTEN(k) + (NSMLTS);
        NG3DTEN(k) = NG3DTEN(k) + (NGMLTG);
        NR3DTEN(k) = NR3DTEN(k) + (NSUBR - NSMLTR - NGMLTR);
      }
      // 300 CONTINUE

      // SATURATION ADJUSTMENT
      {
        Real DUMT = T3D(k) + DT * T3DTEN(k);
        Real DUMQV = QV3D(k) + DT * QV3DTEN(k);
        Real DUMQC = QC3D(k) + DT * QC3DTEN(k);
        const Real DUMQR = QR3D(k) + DT * QR3DTEN(k);
        const Real DUMMQS = QNI3D(k) + DT * QNI3DTEN(k);
        const Real DUMQG = QG3D(k) + DT * QG3DTEN(k);
        const Real DUMQI = Real(0.0);
        if (eqtset == 2) PRES(k) = rho_k * DUMT * (P.r + P.rv * DUMQV);
        const Real SAVEQC = DUMQC;
        const Real SAVET = DUMT;
        Real prs_k = PRES(k);
        iflag |= impl::satadj2(P, DUMT, prs_k, DUMQV, DUMQC, DUMQR, DUMQI, DUMMQS, DUMQG, rho_k, eqtset, tsmall);
        PRES(k) = prs_k;
        if (Kokkos::fabs(DUMT - SAVET) >= Real(0.0001)) {
          const Real PCC = (DUMQC - SAVEQC) * RDT;
          QV3DTEN(k) = QV3DTEN(k) - PCC;
          QC3DTEN(k) = QC3DTEN(k) + PCC;
          T3DTEN(k) = T3DTEN(k) + (DUMT - SAVET) * RDT;
        }
      }
    } else {
      //=========================================================== T < Real(273.15)
      NC3D(k) = P.ndcnst * Real(1.0e6) / rho_k;

      NI3D(k) = fmax2(Real(0.0), NI3D(k));
      NS3D(k) = fmax2(Real(0.0), NS3D(k));
      NR3D(k) = fmax2(Real(0.0), NR3D(k));
      NG3D(k) = fmax2(Real(0.0), NG3D(k));

      // CLOUD ICE
      if (QI3D(k) >= P.qsmall) {
        LAMI(k) = pw(CONS[12] * NI3D(k) / QI3D(k), Real(1.0) / P.di);
        N0I = NI3D(k) * LAMI(k);
        if (LAMI(k) < P.lammini) {
          LAMI(k) = P.lammini;
          N0I = pw(LAMI(k), P.di + Real(1.0)) * QI3D(k) / CONS[12];
          NI3D(k) = N0I / LAMI(k);
        } else if (LAMI(k) > P.lammaxi) {
          LAMI(k) = P.lammaxi;
          N0I = pw(LAMI(k), P.di + Real(1.0)) * QI3D(k) / CONS[12];
          NI3D(k) = N0I / LAMI(k);
        }
      }
      // RAIN
      if (QR3D(k) >= P.qsmall) {
        LAMR = pw(PI * P.rhow * NR3D(k) / QR3D(k), Real(1.0) / Real(3.0));
        N0RR = NR3D(k) * LAMR;
        if (LAMR < P.lamminr) {
          LAMR = P.lamminr;
          N0RR = pow4(LAMR) * QR3D(k) / (PI * P.rhow);
          NR3D(k) = N0RR / LAMR;
        } else if (LAMR > P.lammaxr) {
          LAMR = P.lammaxr;
          N0RR = pow4(LAMR) * QR3D(k) / (PI * P.rhow);
          NR3D(k) = N0RR / LAMR;
        }
      }
      // CLOUD DROPLETS
      if (QC3D(k) >= P.qsmall) {
        PGAM = Real(0.0005714) * (NC3D(k) / Real(1.0e6) * rho_k) + Real(0.2714);
        PGAM = Real(1.0) / sq(PGAM) - Real(1.0);
        PGAM = fmax2(PGAM, Real(2.0));
        PGAM = fmin2(PGAM, Real(10.0));
        NU = nu_of_pgam(PGAM);
        LAMC = pw(CONS[26] * NC3D(k) * impl::gamma(PGAM + Real(4.0)) / (QC3D(k) * impl::gamma(PGAM + Real(1.0))), Real(1.0) / Real(3.0));
        const Real LAMMIN = (PGAM + Real(1.0)) / Real(60.0e-6);
        const Real LAMMAX = (PGAM + Real(1.0)) / Real(1.0e-6);
        if (LAMC < LAMMIN) {
          LAMC = LAMMIN;
          NC3D(k) = libm::exp(Real(3.0) * libm::log(LAMC) + libm::log(QC3D(k)) +
                                libm::log(impl::gamma(PGAM + Real(1.0))) - libm::log(impl::gamma(PGAM + Real(4.0)))) /
                    CONS[26];
        } else if (LAMC > LAMMAX) {
          LAMC = LAMMAX;
          NC3D(k) = libm::exp(Real(3.0) * libm::log(LAMC) + libm::log(QC3D(k)) +
                                libm::log(impl::gamma(PGAM + Real(1.0))) - libm::log(impl::gamma(PGAM + Real(4.0)))) /
                    CONS[26];
        }
        CDIST1 = NC3D(k) / impl::gamma(PGAM + Real(1.0));
      }
      // SNOW
      if (QNI3D(k) >= P.qsmall) {
        LAMS = pw(CONS[1] * NS3D(k) / QNI3D(k), Real(1.0) / P.ds);
        N0S = NS3D(k) * LAMS;
        if (LAMS < P.lammins) {
          LAMS = P.lammins;
          N0S = pw(LAMS, P.ds + Real(1.0)) * QNI3D(k) / CONS[1];
          NS3D(k) = N0S / LAMS;
        } else if (LAMS > P.lammaxs) {
          LAMS = P.lammaxs;
          N0S = pw(LAMS, P.ds + Real(1.0)) * QNI3D(k) / CONS[1];
          NS3D(k) = N0S / LAMS;
        }
      }
      // GRAUPEL
      if (QG3D(k) >= P.qsmall) {
        LAMG = pw(CONS[2] * NG3D(k) / QG3D(k), Real(1.0) / P.dg);
        N0G = NG3D(k) * LAMG;
        if (LAMG < P.lamming) {
          LAMG = P.lamming;
          N0G = pw(LAMG, P.dg + Real(1.0)) * QG3D(k) / CONS[2];
          NG3D(k) = N0G / LAMG;
        } else if (LAMG > P.lammaxg) {
          LAMG = P.lammaxg;
          N0G = pw(LAMG, P.dg + Real(1.0)) * QG3D(k) / CONS[2];
          NG3D(k) = N0G / LAMG;
        }
      }

      // ZERO OUT PROCESS RATES
      Real MNUCCC = Real(0.0), NNUCCC = Real(0.0), PRC = Real(0.0), NPRC = Real(0.0), NPRC1 = Real(0.0), NSAGG = Real(0.0), PSACWS = Real(0.0),
           NPSACWS = Real(0.0), PSACWI = Real(0.0), NPSACWI = Real(0.0), PRACS = Real(0.0), NPRACS = Real(0.0), NMULTS = Real(0.0), QMULTS = Real(0.0),
           NMULTR = Real(0.0), QMULTR = Real(0.0), NMULTG = Real(0.0), QMULTG = Real(0.0), NMULTRG = Real(0.0), QMULTRG = Real(0.0), MNUCCR = Real(0.0),
           NNUCCR = Real(0.0), PRA = Real(0.0), NPRA = Real(0.0), NRAGG = Real(0.0), PRCI = Real(0.0), NPRCI = Real(0.0), PRAI = Real(0.0), NPRAI = Real(0.0),
           NNUCCD = Real(0.0), MNUCCD = Real(0.0), PRE = Real(0.0), PRD = Real(0.0), PRDS = Real(0.0), EPRD = Real(0.0), EPRDS = Real(0.0),
           NSUBI = Real(0.0), NSUBS = Real(0.0), NSUBR = Real(0.0), PIACR = Real(0.0), NIACR = Real(0.0), PRACI = Real(0.0), PIACRS = Real(0.0),
           NIACRS = Real(0.0), PRACIS = Real(0.0), PRACG = Real(0.0), PSACR = Real(0.0), PSACWG = Real(0.0), PGSACW = Real(0.0), PGRACS = Real(0.0),
           PRDG = Real(0.0), EPRDG = Real(0.0), NPRACG = Real(0.0), NPSACWG = Real(0.0), NSCNG = Real(0.0), NGRACS = Real(0.0), NSUBG = Real(0.0);

      // FREEZING OF CLOUD DROPLETS (below -4 C)
      if (QC3D(k) >= P.qsmall && T3D(k) < Real(269.15)) {
        const Real NACNT = libm::exp(-Real(2.80) + Real(0.262) * (P.tmelt - T3D(k))) * Real(1000.0);
        DUM = Real(7.37) * T3D(k) / (Real(288.0) * Real(10.0) * PRES(k)) / Real(100.0);
        const Real DAP = CONS[37] * T3D(k) * (Real(1.0) + DUM / P.rin) / MU;
        MNUCCC = CONS[38] * DAP * NACNT *
                 libm::exp(libm::log(CDIST1) + libm::log(impl::gamma(PGAM + Real(5.0))) - Real(4.0) * libm::log(LAMC));
        NNUCCC = Real(2.0) * PI * DAP * NACNT * CDIST1 * impl::gamma(PGAM + Real(2.0)) / LAMC;
        MNUCCC = MNUCCC + CONS[39] *
                              libm::exp(libm::log(CDIST1) + libm::log(impl::gamma(Real(7.0) + PGAM)) -
                                          Real(6.0) * libm::log(LAMC)) *
                              (libm::exp(P.aimm * (Real(273.15) - T3D(k))) - Real(1.0));
        NNUCCC = NNUCCC + CONS[40] *
                              libm::exp(libm::log(CDIST1) + libm::log(impl::gamma(PGAM + Real(4.0))) -
                                          Real(3.0) * libm::log(LAMC)) *
                              (libm::exp(P.aimm * (Real(273.15) - T3D(k))) - Real(1.0));
        NNUCCC = fmin2(NNUCCC, NC3D(k) / DT);
      }

      // AUTOCONVERSION OF CLOUD LIQUID WATER TO RAIN
      if (QC3D(k) >= Real(1.0e-6)) {
        autoconversion(QC3D(k), QR3D(k), NC3D(k), rho_k, NU, PRC, NPRC, NPRC1);
      }

      // SNOW AGGREGATION
      if (QNI3D(k) >= Real(1.0e-8)) {
        NSAGG = CONS[15] * ASN(k) * pw(rho_k, (Real(2.0) + P.bs) / Real(3.0)) * pw(QNI3D(k), (Real(2.0) + P.bs) / Real(3.0)) *
                pw(NS3D(k) * rho_k, (Real(4.0) - P.bs) / Real(3.0)) / (rho_k);
      }

      // ACCRETION OF CLOUD DROPLETS ONTO SNOW
      if (QNI3D(k) >= Real(1.0e-8) && QC3D(k) >= P.qsmall) {
        PSACWS = CONS[13] * ASN(k) * QC3D(k) * rho_k * N0S / pw(LAMS, P.bs + Real(3.0));
        NPSACWS = CONS[13] * ASN(k) * NC3D(k) * rho_k * N0S / pw(LAMS, P.bs + Real(3.0));
      }
      // COLLECTION OF CLOUD WATER BY GRAUPEL
      if (QG3D(k) >= Real(1.0e-8) && QC3D(k) >= P.qsmall) {
        PSACWG = CONS[14] * AGN(k) * QC3D(k) * rho_k * N0G / pw(LAMG, P.bg + Real(3.0));
        NPSACWG = CONS[14] * AGN(k) * NC3D(k) * rho_k * N0G / pw(LAMG, P.bg + Real(3.0));
      }
      // CLOUD ICE COLLECTING DROPLETS
      if (QI3D(k) >= Real(1.0e-8) && QC3D(k) >= P.qsmall) {
        if (Real(1.0) / LAMI(k) >= Real(100.0e-6)) {
          PSACWI = CONS[16] * AIN(k) * QC3D(k) * rho_k * N0I / pw(LAMI(k), P.bi + Real(3.0));
          NPSACWI = CONS[16] * AIN(k) * NC3D(k) * rho_k * N0I / pw(LAMI(k), P.bi + Real(3.0));
        }
      }

      // ACCRETION OF RAIN WATER BY SNOW
      if (QR3D(k) >= Real(1.0e-8) && QNI3D(k) >= Real(1.0e-8)) {
        UMS = ASN(k) * CONS[3] / pw(LAMS, P.bs);
        UMR = ARN(k) * CONS[4] / pw(LAMR, P.br);
        UNS = ASN(k) * CONS[5] / pw(LAMS, P.bs);
        UNR = ARN(k) * CONS[6] / pw(LAMR, P.br);
        DUM = pw(P.rhosu / rho_k, Real(0.54));
        UMS = fmin2(UMS, Real(1.2) * DUM);
        UNS = fmin2(UNS, Real(1.2) * DUM);
        UMR = fmin2(UMR, Real(9.1) * DUM);
        UNR = fmin2(UNR, Real(9.1) * DUM);
        PRACS = CONS[41] * (pw(sq(Real(1.2) * UMR - Real(0.95) * UMS) + Real(0.08) * UMS * UMR, Real(0.5)) * rho_k * N0RR * N0S /
                            cube(LAMR) *
                            (Real(5.0) / (cube(LAMR) * LAMS) + Real(2.0) / (sq(LAMR) * sq(LAMS)) + Real(0.5) / (LAMR * cube(LAMS))));
        NPRACS = CONS[32] * rho_k * pw(Real(1.7) * sq(UNR - UNS) + Real(0.3) * UNR * UNS, Real(0.5)) * N0RR * N0S *
                 (Real(1.0) / (cube(LAMR) * LAMS) + Real(1.0) / (sq(LAMR) * sq(LAMS)) + Real(1.0) / (LAMR * cube(LAMS)));
        PRACS = fmin2(PRACS, QR3D(k) / DT);
        if (QNI3D(k) >= Real(0.1e-3) && QR3D(k) >= Real(0.1e-3)) {
          PSACR = CONS[31] * (pw(sq(Real(1.2) * UMR - Real(0.95) * UMS) + Real(0.08) * UMS * UMR, Real(0.5)) * rho_k * N0RR * N0S /
                              cube(LAMS) *
                              (Real(5.0) / (cube(LAMS) * LAMR) + Real(2.0) / (sq(LAMS) * sq(LAMR)) + Real(0.5) / (LAMS * cube(LAMR))));
        }
      }

      // COLLECTION OF RAINWATER BY GRAUPEL
      if (QR3D(k) >= Real(1.0e-8) && QG3D(k) >= Real(1.0e-8)) {
        UMG = AGN(k) * CONS[7] / pw(LAMG, P.bg);
        UMR = ARN(k) * CONS[4] / pw(LAMR, P.br);
        UNG = AGN(k) * CONS[8] / pw(LAMG, P.bg);
        UNR = ARN(k) * CONS[6] / pw(LAMR, P.br);
        DUM = pw(P.rhosu / rho_k, Real(0.54));
        UMG = fmin2(UMG, Real(20.0) * DUM);
        UNG = fmin2(UNG, Real(20.0) * DUM);
        UMR = fmin2(UMR, Real(9.1) * DUM);
        UNR = fmin2(UNR, Real(9.1) * DUM);
        PRACG = CONS[41] * (pw(sq(Real(1.2) * UMR - Real(0.95) * UMG) + Real(0.08) * UMG * UMR, Real(0.5)) * rho_k * N0RR * N0G /
                            cube(LAMR) *
                            (Real(5.0) / (cube(LAMR) * LAMG) + Real(2.0) / (sq(LAMR) * sq(LAMG)) + Real(0.5) / (LAMR * cube(LAMG))));
        NPRACG = CONS[32] * rho_k * pw(Real(1.7) * sq(UNR - UNG) + Real(0.3) * UNR * UNG, Real(0.5)) * N0RR * N0G *
                 (Real(1.0) / (cube(LAMR) * LAMG) + Real(1.0) / (sq(LAMR) * sq(LAMG)) + Real(1.0) / (LAMR * cube(LAMG)));
        PRACG = fmin2(PRACG, QR3D(k) / DT);
      }

      // RIME-SPLINTERING - SNOW
      if (QNI3D(k) >= Real(0.1e-3)) {
        if (QC3D(k) >= Real(0.5e-3) || QR3D(k) >= Real(0.1e-3)) {
          if (PSACWS > Real(0.0) || PRACS > Real(0.0)) {
            if (T3D(k) < Real(270.16) && T3D(k) > Real(265.16)) {
              if (T3D(k) > Real(270.16)) {
                FMULT = Real(0.0);
              } else if (T3D(k) <= Real(270.16) && T3D(k) > Real(268.16)) {
                FMULT = (Real(270.16) - T3D(k)) / Real(2.0);
              } else if (T3D(k) >= Real(265.16) && T3D(k) <= Real(268.16)) {
                FMULT = (T3D(k) - Real(265.16)) / Real(3.0);
              } else if (T3D(k) < Real(265.16)) {
                FMULT = Real(0.0);
              }
              if (PSACWS > Real(0.0)) {
                NMULTS = Real(35.0e4) * PSACWS * FMULT * Real(1000.0);
                QMULTS = NMULTS * P.mmult;
                QMULTS = fmin2(QMULTS, PSACWS);
                PSACWS = PSACWS - QMULTS;
              }
              if (PRACS > Real(0.0)) {
                NMULTR = Real(35.0e4) * PRACS * FMULT * Real(1000.0);
                QMULTR = NMULTR * P.mmult;
                QMULTR = fmin2(QMULTR, PRACS);
                PRACS = PRACS - QMULTR;
              }
            }
          }
        }
      }

      // RIME-SPLINTERING - GRAUPEL
      if (QG3D(k) >= Real(0.1e-3)) {
        if (QC3D(k) >= Real(0.5e-3) || QR3D(k) >= Real(0.1e-3)) {
          if (PSACWG > Real(0.0) || PRACG > Real(0.0)) {
            if (T3D(k) < Real(270.16) && T3D(k) > Real(265.16)) {
              if (T3D(k) > Real(270.16)) {
                FMULT = Real(0.0);
              } else if (T3D(k) <= Real(270.16) && T3D(k) > Real(268.16)) {
                FMULT = (Real(270.16) - T3D(k)) / Real(2.0);
              } else if (T3D(k) >= Real(265.16) && T3D(k) <= Real(268.16)) {
                FMULT = (T3D(k) - Real(265.16)) / Real(3.0);
              } else if (T3D(k) < Real(265.16)) {
                FMULT = Real(0.0);
              }
              if (PSACWG > Real(0.0)) {
                NMULTG = Real(35.0e4) * PSACWG * FMULT * Real(1000.0);
                QMULTG = NMULTG * P.mmult;
                QMULTG = fmin2(QMULTG, PSACWG);
                PSACWG = PSACWG - QMULTG;
              }
              if (PRACG > Real(0.0)) {
                NMULTRG = Real(35.0e4) * PRACG * FMULT * Real(1000.0);
                QMULTRG = NMULTRG * P.mmult;
                QMULTRG = fmin2(QMULTRG, PRACG);
                PRACG = PRACG - QMULTRG;
              }
            }
          }
        }
      }

      // CONVERSION OF RIMED CLOUD WATER ONTO SNOW TO GRAUPEL/HAIL
      if (PSACWS > Real(0.0)) {
        if (QNI3D(k) >= Real(0.1e-3) && QC3D(k) >= Real(0.5e-3)) {
          PGSACW = fmin2(PSACWS, CONS[17] * DT * N0S * QC3D(k) * QC3D(k) * ASN(k) * ASN(k) /
                                     (rho_k * pw(LAMS, Real(2.0) * P.bs + Real(2.0))));
          DUM = fmax2(P.rhosn / (P.rhog - P.rhosn) * PGSACW, Real(0.0));
          NSCNG = DUM / P.mg0 * rho_k;
          NSCNG = fmin2(NSCNG, NS3D(k) / DT);
          PSACWS = PSACWS - PGSACW;
        }
      }

      // CONVERSION OF RIMED RAINWATER ONTO SNOW CONVERTED TO GRAUPEL
      if (PRACS > Real(0.0)) {
        if (QNI3D(k) >= Real(0.1e-3) && QR3D(k) >= Real(0.1e-3)) {
          const Real a = cube(Real(4.0) / LAMS);
          const Real b = cube(Real(4.0) / LAMR);
          DUM = CONS[18] * a * a / (CONS[18] * a * a + CONS[19] * b * b);
          DUM = fmin2(DUM, Real(1.0));
          DUM = fmax2(DUM, Real(0.0));
          PGRACS = (Real(1.0) - DUM) * PRACS;
          NGRACS = (Real(1.0) - DUM) * NPRACS;
          NGRACS = fmin2(NGRACS, NR3D(k) / DT);
          NGRACS = fmin2(NGRACS, NS3D(k) / DT);
          PRACS = PRACS - PGRACS;
          NPRACS = NPRACS - NGRACS;
          PSACR = PSACR * (Real(1.0) - DUM);
        }
      }

      // FREEZING OF RAIN DROPS (below -4 C)
      if (T3D(k) < Real(269.15) && QR3D(k) >= P.qsmall) {
        MNUCCR = CONS[20] * NR3D(k) * ((libm::exp(P.aimm * (Real(273.15) - T3D(k))) - Real(1.0)) / cube(LAMR) / cube(LAMR));
        NNUCCR = PI * NR3D(k) * P.bimm * (libm::exp(P.aimm * (Real(273.15) - T3D(k))) - Real(1.0)) / cube(LAMR);
        NNUCCR = fmin2(NNUCCR, NR3D(k) / DT);
      }

      // ACCRETION OF CLOUD LIQUID WATER BY RAIN
      if (QR3D(k) >= Real(1.0e-8) && QC3D(k) >= Real(1.0e-8)) {
        accretion(QC3D(k), QR3D(k), NC3D(k), rho_k, PRA, NPRA);
      }

      // SELF-COLLECTION OF RAIN DROPS
      if (QR3D(k) >= Real(1.0e-8)) {
        DUM1 = P.d_b;
        if (Real(1.0) / LAMR < DUM1) {
          DUM = Real(1.0);
        } else if (Real(1.0) / LAMR >= DUM1) {
          DUM = Real(2.0) - libm::exp(Real(2300.0) * (Real(1.0) / LAMR - DUM1));
        }
        NRAGG = -Real(5.78) * DUM * QR3D(k) * NR3D(k) * rho_k;
      }

      // AUTOCONVERSION OF CLOUD ICE TO SNOW
      if (QI3D(k) >= Real(1.0e-8) && QVQVSI >= Real(1.0)) {
        NPRCI = CONS[21] * (QV3D(k) - QVI) * rho_k * N0I * libm::exp(-LAMI(k) * P.dcs) * DV / ABI;
        PRCI = CONS[22] * NPRCI;
        NPRCI = fmin2(NPRCI, NI3D(k) / DT);
      }

      // ACCRETION OF CLOUD ICE BY SNOW
      if (QNI3D(k) >= Real(1.0e-8) && QI3D(k) >= P.qsmall) {
        PRAI = CONS[23] * ASN(k) * QI3D(k) * rho_k * N0S / pw(LAMS, P.bs + Real(3.0));
        NPRAI = CONS[23] * ASN(k) * NI3D(k) * rho_k * N0S / pw(LAMS, P.bs + Real(3.0));
        NPRAI = fmin2(NPRAI, NI3D(k) / DT);
      }

      // COLLISION OF RAIN AND ICE TO PRODUCE SNOW OR GRAUPEL
      if (QR3D(k) >= Real(1.0e-8) && QI3D(k) >= Real(1.0e-8) && T3D(k) <= P.tmelt) {
        if (QR3D(k) >= Real(0.1e-3)) {
          NIACR = CONS[24] * NI3D(k) * N0RR * ARN(k) / pw(LAMR, P.br + Real(3.0)) * rho_k;
          PIACR = CONS[25] * NI3D(k) * N0RR * ARN(k) / pw(LAMR, P.br + Real(3.0)) / cube(LAMR) * rho_k;
          PRACI = CONS[24] * QI3D(k) * N0RR * ARN(k) / pw(LAMR, P.br + Real(3.0)) * rho_k;
          NIACR = fmin2(NIACR, NR3D(k) / DT);
          NIACR = fmin2(NIACR, NI3D(k) / DT);
        } else {
          NIACRS = CONS[24] * NI3D(k) * N0RR * ARN(k) / pw(LAMR, P.br + Real(3.0)) * rho_k;
          PIACRS = CONS[25] * NI3D(k) * N0RR * ARN(k) / pw(LAMR, P.br + Real(3.0)) / cube(LAMR) * rho_k;
          PRACIS = CONS[24] * QI3D(k) * N0RR * ARN(k) / pw(LAMR, P.br + Real(3.0)) * rho_k;
          NIACRS = fmin2(NIACRS, NR3D(k) / DT);
          NIACRS = fmin2(NIACRS, NI3D(k) / DT);
        }
      }

      // NUCLEATION OF CLOUD ICE (INUC=0)
      if ((QVQVS >= Real(0.999) && T3D(k) <= Real(265.15)) || QVQVSI >= Real(1.25)) {
        Real kc2 = Real(0.005) * libm::exp(Real(0.304) * (P.tmelt - T3D(k))) * Real(1000.0);
        kc2 = fmin2(kc2, Real(500.0e3));
        kc2 = fmax2(kc2 / rho_k, Real(0.0));
        if (kc2 > NI3D(k) + NS3D(k) + NG3D(k)) {
          NNUCCD = (kc2 - NI3D(k) - NS3D(k) - NG3D(k)) / DT;
          MNUCCD = NNUCCD * P.mi0;
        }
      }

      // EVAP/SUB/DEP TERMS FOR QI, QNI, QR
      if (QI3D(k) >= P.qsmall) {
        EPSI = Real(2.0) * PI * N0I * rho_k * DV / (LAMI(k) * LAMI(k));
      } else {
        EPSI = Real(0.0);
      }
      if (QNI3D(k) >= P.qsmall) {
        EPSS = Real(2.0) * PI * N0S * rho_k * DV *
               (P.f1s / (LAMS * LAMS) + P.f2s * pw(ASN(k) * rho_k / MU, Real(0.5)) * pw(SC, Real(1.0) / Real(3.0)) * CONS[10] /
                                            (pw(LAMS, CONS[35])));
      } else {
        EPSS = Real(0.0);
      }
      if (QG3D(k) >= P.qsmall) {
        EPSG = Real(2.0) * PI * N0G * rho_k * DV *
               (P.f1s / (LAMG * LAMG) + P.f2s * pw(AGN(k) * rho_k / MU, Real(0.5)) * pw(SC, Real(1.0) / Real(3.0)) * CONS[11] /
                                            (pw(LAMG, CONS[36])));
      } else {
        EPSG = Real(0.0);
      }
      if (QR3D(k) >= P.qsmall) {
        EPSR = Real(2.0) * PI * N0RR * rho_k * DV *
               (P.f1r / (LAMR * LAMR) + P.f2r * pw(ARN(k) * rho_k / MU, Real(0.5)) * pw(SC, Real(1.0) / Real(3.0)) * CONS[9] /
                                            (pw(LAMR, CONS[34])));
      } else {
        EPSR = Real(0.0);
      }

      if (QI3D(k) >= P.qsmall) {
        DUM = (Real(1.0) - libm::exp(-LAMI(k) * P.dcs) * (Real(1.0) + LAMI(k) * P.dcs));
        PRD = EPSI * (QV3D(k) - QVI) / ABI * DUM;
      } else {
        DUM = Real(0.0);
      }
      if (QNI3D(k) >= P.qsmall) {
        PRDS = EPSS * (QV3D(k) - QVI) / ABI + EPSI * (QV3D(k) - QVI) / ABI * (Real(1.0) - DUM);
      } else {
        PRD = PRD + EPSI * (QV3D(k) - QVI) / ABI * (Real(1.0) - DUM);
      }
      PRDG = EPSG * (QV3D(k) - QVI) / ABI;

      if (QV3D(k) < QVS) {
        PRE = EPSR * (QV3D(k) - QVS) / AB;
        PRE = fmin2(PRE, Real(0.0));
        DUM = QV3D(k) - PRE * DT;
        if (DUM > QVS) PRE = (QV3D(k) - QVS) / DT;
      } else {
        PRE = Real(0.0);
      }

      DUM = (QV3D(k) - QVI) / DT;
      const Real FUDGEF = Real(0.9999);
      const Real SUM_DEP = PRD + PRDS + MNUCCD + PRDG;
      if ((DUM > Real(0.0) && SUM_DEP > DUM * FUDGEF) || (DUM < Real(0.0) && SUM_DEP < DUM * FUDGEF)) {
        MNUCCD = FUDGEF * MNUCCD * DUM / SUM_DEP;
        PRD = FUDGEF * PRD * DUM / SUM_DEP;
        PRDS = FUDGEF * PRDS * DUM / SUM_DEP;
        PRDG = FUDGEF * PRDG * DUM / SUM_DEP;
      }
      if (PRD < Real(0.0)) { EPRD = PRD; PRD = Real(0.0); }
      if (PRDS < Real(0.0)) { EPRDS = PRDS; PRDS = Real(0.0); }
      if (PRDG < Real(0.0)) { EPRDG = PRDG; PRDG = Real(0.0); }

      // CONSERVATION OF QC
      DUM = (PRC + PRA + MNUCCC + PSACWS + PSACWI + QMULTS + PSACWG + PGSACW + QMULTG) * DT;
      if (DUM > QC3D(k) && QC3D(k) >= P.qsmall) {
        RATIO = QC3D(k) / DUM;
        PRC = PRC * RATIO;
        PRA = PRA * RATIO;
        MNUCCC = MNUCCC * RATIO;
        PSACWS = PSACWS * RATIO;
        PSACWI = PSACWI * RATIO;
        QMULTS = QMULTS * RATIO;
        QMULTG = QMULTG * RATIO;
        PSACWG = PSACWG * RATIO;
        PGSACW = PGSACW * RATIO;
      }
      // CONSERVATION OF QI
      DUM = (-PRD - MNUCCC + PRCI + PRAI - QMULTS - QMULTG - QMULTR - QMULTRG - MNUCCD + PRACI + PRACIS - EPRD -
             PSACWI) * DT;
      if (DUM > QI3D(k) && QI3D(k) >= P.qsmall) {
        RATIO = (QI3D(k) / DT + PRD + MNUCCC + QMULTS + QMULTG + QMULTR + QMULTRG + MNUCCD + PSACWI) /
                (PRCI + PRAI + PRACI + PRACIS - EPRD);
        PRCI = PRCI * RATIO;
        PRAI = PRAI * RATIO;
        PRACI = PRACI * RATIO;
        PRACIS = PRACIS * RATIO;
        EPRD = EPRD * RATIO;
      }
      // CONSERVATION OF QR
      DUM = ((PRACS - PRE) + (QMULTR + QMULTRG - PRC) + (MNUCCR - PRA) + PIACR + PIACRS + PGRACS + PRACG) * DT;
      if (DUM > QR3D(k) && QR3D(k) >= P.qsmall) {
        RATIO = (QR3D(k) / DT + PRC + PRA) /
                (-PRE + QMULTR + QMULTRG + PRACS + MNUCCR + PIACR + PIACRS + PGRACS + PRACG);
        PRE = PRE * RATIO;
        PRACS = PRACS * RATIO;
        QMULTR = QMULTR * RATIO;
        QMULTRG = QMULTRG * RATIO;
        MNUCCR = MNUCCR * RATIO;
        PIACR = PIACR * RATIO;
        PIACRS = PIACRS * RATIO;
        PGRACS = PGRACS * RATIO;
        PRACG = PRACG * RATIO;
      }
      if (k <= khom) { hom(i, j, k, H_PRE) = PRE; hom(i, j, k, H_TPRE) = PRE * ECND(k); }
      // CONSERVATION OF QNI (IGRAUP=0)
      DUM = (-PRDS - PSACWS - PRAI - PRCI - PRACS - EPRDS + PSACR - PIACRS - PRACIS) * DT;
      if (DUM > QNI3D(k) && QNI3D(k) >= P.qsmall) {
        RATIO = (QNI3D(k) / DT + PRDS + PSACWS + PRAI + PRCI + PRACS + PIACRS + PRACIS) / (-EPRDS + PSACR);
        EPRDS = EPRDS * RATIO;
        PSACR = PSACR * RATIO;
      }
      // CONSERVATION OF QG
      DUM = (-PSACWG - PRACG - PGSACW - PGRACS - PRDG - MNUCCR - EPRDG - PIACR - PRACI - PSACR) * DT;
      if (DUM > QG3D(k) && QG3D(k) >= P.qsmall) {
        RATIO = (QG3D(k) / DT + PSACWG + PRACG + PGSACW + PGRACS + PRDG + MNUCCR + PSACR + PIACR + PRACI) /
                (-EPRDG);
        EPRDG = EPRDG * RATIO;
      }

      // TENDENCIES
      QV3DTEN(k) = QV3DTEN(k) + (-PRE - PRD - PRDS - MNUCCD - EPRD - EPRDS - PRDG - EPRDG);
      T3DTEN(k) = T3DTEN(k) + (PRE * ECND(k) + (PRD + PRDS + MNUCCD + EPRD + EPRDS + PRDG + EPRDG) * EDEP(k) +
                               (PSACWS + PSACWI + MNUCCC + MNUCCR + QMULTS + QMULTG + QMULTR + QMULTRG + PRACS +
                                PSACWG + PRACG + PGSACW + PGRACS + PIACR + PIACRS) *
                                   EFRZ(k));
      QC3DTEN(k) = QC3DTEN(k) + (-PRA - PRC - MNUCCC + Real(0.0) /*PCC*/ - PSACWS - PSACWI - QMULTS - QMULTG - PSACWG -
                                 PGSACW);
      QI3DTEN(k) = QI3DTEN(k) + (PRD + EPRD + PSACWI + MNUCCC - PRCI - PRAI + QMULTS + QMULTG + QMULTR + QMULTRG +
                                 MNUCCD - PRACI - PRACIS);
      QR3DTEN(k) = QR3DTEN(k) + (PRE + PRA + PRC - PRACS - MNUCCR - QMULTR - QMULTRG - PIACR - PIACRS - PRACG -
                                 PGRACS);
      QNI3DTEN(k) = QNI3DTEN(k) + (PRAI + PSACWS + PRDS + PRACS + PRCI + EPRDS - PSACR + PIACRS + PRACIS);
      NS3DTEN(k) = NS3DTEN(k) + (NSAGG + NPRCI - NSCNG - NGRACS + NIACRS);
      QG3DTEN(k) = QG3DTEN(k) + (PRACG + PSACWG + PGSACW + PGRACS + PRDG + EPRDG + MNUCCR + PIACR + PRACI + PSACR);
      NG3DTEN(k) = NG3DTEN(k) + (NSCNG + NGRACS + NNUCCR + NIACR);
      NC3DTEN(k) = NC3DTEN(k) + (-NNUCCC - NPSACWS - NPRA - NPRC - NPSACWI - NPSACWG);
      NI3DTEN(k) = NI3DTEN(k) + (NNUCCC - NPRCI - NPRAI + NMULTS + NMULTG + NMULTR + NMULTRG + NNUCCD - NIACR -
                                 NIACRS);
      NR3DTEN(k) = NR3DTEN(k) + (NPRC1 - NPRACS - NNUCCR + NRAGG - NIACR - NIACRS - NPRACG - NGRACS);

      if (EPRD < Real(0.0)) {
        DUM = EPRD * DT / QI3D(k);
        DUM = fmax2(-Real(1.0), DUM);
        NSUBI = DUM * NI3D(k) / DT;
      }
      if (EPRDS < Real(0.0)) {
        DUM = EPRDS * DT / QNI3D(k);
        DUM = fmax2(-Real(1.0), DUM);
        NSUBS = DUM * NS3D(k) / DT;
      }
      if (PRE < Real(0.0)) {
        DUM = PRE * DT / QR3D(k);
        DUM = fmax2(-Real(1.0), DUM);
        NSUBR = DUM * NR3D(k) / DT;
      }
      if (EPRDG < Real(0.0)) {
        DUM = EPRDG * DT / QG3D(k);
        DUM = fmax2(-Real(1.0), DUM);
        NSUBG = DUM * NG3D(k) / DT;
      }
      NI3DTEN(k) = NI3DTEN(k) + NSUBI;
      NS3DTEN(k) = NS3DTEN(k) + NSUBS;
      NG3DTEN(k) = NG3DTEN(k) + NSUBG;
      NR3DTEN(k) = NR3DTEN(k) + NSUBR;

      // SATURATION ADJUSTMENT
      {
        Real DUMT = T3D(k) + DT * T3DTEN(k);
        Real DUMQV = QV3D(k) + DT * QV3DTEN(k);
        Real DUMQC = QC3D(k) + DT * QC3DTEN(k);
        const Real DUMQR = QR3D(k) + DT * QR3DTEN(k);
        const Real DUMMQS = QNI3D(k) + DT * QNI3DTEN(k);
        const Real DUMQG = QG3D(k) + DT * QG3DTEN(k);
        const Real DUMQI = QI3D(k) + DT * QI3DTEN(k);
        if (eqtset == 2) PRES(k) = rho_k * DUMT * (P.r + P.rv * DUMQV);
        const Real SAVEQC = DUMQC;
        const Real SAVET = DUMT;
        Real prs_k = PRES(k);
        iflag |= impl::satadj2(P, DUMT, prs_k, DUMQV, DUMQC, DUMQR, DUMQI, DUMMQS, DUMQG, rho_k, eqtset, tsmall);
        PRES(k) = prs_k;
        if (Kokkos::fabs(DUMT - SAVET) >= Real(0.0001)) {
          const Real PCC = (DUMQC - SAVEQC) * RDT;
          QV3DTEN(k) = QV3DTEN(k) - PCC;
          QC3DTEN(k) = QC3DTEN(k) + PCC;
          T3DTEN(k) = T3DTEN(k) + (DUMT - SAVET) * RDT;
        }
      }
    }
    LTRUE = 1;
  }   // kloop1

  precrt = Real(0.0);
  if (LTRUE == 0) return iflag;   // GOTO 400

  //---------------------------------------------------------- sedimentation
  int NSTEPR = 1, NSTEPI = 1, NSTEPS = 1, NSTEPC = 1, NSTEPG = 1;
  bool has_r = false, has_i = false, has_s = false, has_c = false, has_g = false;   // anything to fall

  Real DLAMI = Real(0.0), DLAMR = Real(0.0), DLAMC = Real(0.0), DLAMS = Real(0.0), DLAMG = Real(0.0);
  for (int k = KTE; k >= KTS; --k) {
    const Real rho_k = RHO(k);
    const Real temz = Real(1.0) / DZQ(k);
    DUMI(k) = QI3D(k) + QI3DTEN(k) * DT;
    DUMQS(k) = QNI3D(k) + QNI3DTEN(k) * DT;
    DUMR(k) = QR3D(k) + QR3DTEN(k) * DT;
    DUMFNI(k) = NI3D(k) + NI3DTEN(k) * DT;
    DUMFNS(k) = NS3D(k) + NS3DTEN(k) * DT;
    DUMFNR(k) = NR3D(k) + NR3DTEN(k) * DT;
    DUMC(k) = QC3D(k) + QC3DTEN(k) * DT;
    DUMFNC(k) = NC3D(k) + NC3DTEN(k) * DT;
    DUMG(k) = QG3D(k) + QG3DTEN(k) * DT;
    DUMFNG(k) = NG3D(k) + NG3DTEN(k) * DT;
    DUMFNC(k) = NC3D(k);

    DUMFNI(k) = fmax2(Real(0.0), DUMFNI(k));
    DUMFNS(k) = fmax2(Real(0.0), DUMFNS(k));
    DUMFNC(k) = fmax2(Real(0.0), DUMFNC(k));
    DUMFNR(k) = fmax2(Real(0.0), DUMFNR(k));
    DUMFNG(k) = fmax2(Real(0.0), DUMFNG(k));

    if (DUMI(k) >= P.qsmall) {
      DLAMI = pw(CONS[12] * DUMFNI(k) / DUMI(k), Real(1.0) / P.di);
      DLAMI = fmax2(DLAMI, P.lammini);
      DLAMI = fmin2(DLAMI, P.lammaxi);
    }
    if (DUMR(k) >= P.qsmall) {
      DLAMR = pw(PI * P.rhow * DUMFNR(k) / DUMR(k), Real(1.0) / Real(3.0));
      DLAMR = fmax2(DLAMR, P.lamminr);
      DLAMR = fmin2(DLAMR, P.lammaxr);
    }
    Real PGAM = Real(0.0);
    if (DUMC(k) >= P.qsmall) {
      PGAM = Real(0.0005714) * (NC3D(k) / Real(1.0e6) * rho_k) + Real(0.2714);
      PGAM = Real(1.0) / sq(PGAM) - Real(1.0);
      PGAM = fmax2(PGAM, Real(2.0));
      PGAM = fmin2(PGAM, Real(10.0));
      DLAMC = pw(CONS[26] * DUMFNC(k) * impl::gamma(PGAM + Real(4.0)) / (DUMC(k) * impl::gamma(PGAM + Real(1.0))), Real(1.0) / Real(3.0));
      const Real LAMMIN = (PGAM + Real(1.0)) / Real(60.0e-6);
      const Real LAMMAX = (PGAM + Real(1.0)) / Real(1.0e-6);
      DLAMC = fmax2(DLAMC, LAMMIN);
      DLAMC = fmin2(DLAMC, LAMMAX);
    }
    if (DUMQS(k) >= P.qsmall) {
      DLAMS = pw(CONS[1] * DUMFNS(k) / DUMQS(k), Real(1.0) / P.ds);
      DLAMS = fmax2(DLAMS, P.lammins);
      DLAMS = fmin2(DLAMS, P.lammaxs);
    }
    if (DUMG(k) >= P.qsmall) {
      DLAMG = pw(CONS[2] * DUMFNG(k) / DUMG(k), Real(1.0) / P.dg);
      DLAMG = fmax2(DLAMG, P.lamming);
      DLAMG = fmin2(DLAMG, P.lammaxg);
    }

    Real UNC, UMC, UNI, UMI, UNR, UMR, UMS, UNS, UMG, UNG;
    if (DUMC(k) >= P.qsmall) {
      UNC = ACN(k) * impl::gamma(Real(1.0) + P.bc + PGAM) / (pw(DLAMC, P.bc) * impl::gamma(PGAM + Real(1.0)));
      UMC = ACN(k) * impl::gamma(Real(4.0) + P.bc + PGAM) / (pw(DLAMC, P.bc) * impl::gamma(PGAM + Real(4.0)));
    } else {
      UMC = Real(0.0);
      UNC = Real(0.0);
    }
    if (lognormal && DUMC(k) >= P.qsmall) UMC = P.fall_c1 * pw(rho_k * DUMC(k), Real(2.0) / Real(3.0)) * P.fall_c2;
    if (P.drop_fall != Real(1.0)) { UMC = UMC * P.drop_fall; UNC = UNC * P.drop_fall; }
    if (DUMI(k) >= P.qsmall) {
      UNI = AIN(k) * CONS[27] / pw(DLAMI, P.bi);
      UMI = AIN(k) * CONS[28] / (pw(DLAMI, P.bi));
    } else {
      UMI = Real(0.0);
      UNI = Real(0.0);
    }
    if (DUMR(k) >= P.qsmall) {
      UNR = ARN(k) * CONS[6] / pw(DLAMR, P.br);
      UMR = ARN(k) * CONS[4] / (pw(DLAMR, P.br));
      if (P.rain_fall != 0) rain_speeds(DLAMR, rho_k, UMR, UNR);
    } else {
      UMR = Real(0.0);
      UNR = Real(0.0);
    }
    if (DUMQS(k) >= P.qsmall) {
      UMS = ASN(k) * CONS[3] / (pw(DLAMS, P.bs));
      UNS = ASN(k) * CONS[5] / pw(DLAMS, P.bs);
    } else {
      UMS = Real(0.0);
      UNS = Real(0.0);
    }
    if (DUMG(k) >= P.qsmall) {
      UMG = AGN(k) * CONS[7] / (pw(DLAMG, P.bg));
      UNG = AGN(k) * CONS[8] / pw(DLAMG, P.bg);
    } else {
      UMG = Real(0.0);
      UNG = Real(0.0);
    }

    const Real dum = pw(P.rhosu / rho_k, Real(0.54));
    UMS = fmin2(UMS, Real(1.2) * dum);
    UNS = fmin2(UNS, Real(1.2) * dum);
    UMI = fmin2(UMI, Real(1.2) * pw(P.rhosu / rho_k, Real(0.35)));
    UNI = fmin2(UNI, Real(1.2) * pw(P.rhosu / rho_k, Real(0.35)));
    UMR = fmin2(UMR, Real(9.1) * dum);
    UNR = fmin2(UNR, Real(9.1) * dum);
    UMG = fmin2(UMG, Real(20.0) * dum);
    UNG = fmin2(UNG, Real(20.0) * dum);

    FR(k) = UMR;
    FI(k) = UMI;
    FNI(k) = UNI;
    FS(k) = UMS;
    FNS(k) = UNS;
    FNR(k) = UNR;
    FC(k) = UMC;
    FNC(k) = UNC;
    FG(k) = UMG;
    FNG(k) = UNG;

    if (k <= KTE - 1) {
      if (FR(k) < Real(1.0e-10)) FR(k) = FR(k + 1);
      if (FI(k) < Real(1.0e-10)) FI(k) = FI(k + 1);
      if (FNI(k) < Real(1.0e-10)) FNI(k) = FNI(k + 1);
      if (FS(k) < Real(1.0e-10)) FS(k) = FS(k + 1);
      if (FNS(k) < Real(1.0e-10)) FNS(k) = FNS(k + 1);
      if (FNR(k) < Real(1.0e-10)) FNR(k) = FNR(k + 1);
      if (FC(k) < Real(1.0e-10)) FC(k) = FC(k + 1);
      if (FNC(k) < Real(1.0e-10)) FNC(k) = FNC(k + 1);
      if (FG(k) < Real(1.0e-10)) FG(k) = FG(k + 1);
      if (FNG(k) < Real(1.0e-10)) FNG(k) = FNG(k + 1);
    }

    Real RGVM = fmax2(FR(k), FNR(k));
    NSTEPR = Kokkos::max(int(RGVM * DT * temz + Real(1.0)), NSTEPR);
    RGVM = fmax2(FI(k), FNI(k));
    NSTEPI = Kokkos::max(int(RGVM * DT * temz + Real(1.0)), NSTEPI);
    RGVM = fmax2(FS(k), FNS(k));
    NSTEPS = Kokkos::max(int(RGVM * DT * temz + Real(1.0)), NSTEPS);
    RGVM = fmax2(FC(k), FNC(k));
    NSTEPC = Kokkos::max(int(RGVM * DT * temz + Real(1.0)), NSTEPC);
    RGVM = fmax2(FG(k), FNG(k));
    NSTEPG = Kokkos::max(int(RGVM * DT * temz + Real(1.0)), NSTEPG);

    has_r = has_r || DUMR(k) != Real(0.0) || DUMFNR(k) != Real(0.0);
    has_i = has_i || DUMI(k) != Real(0.0) || DUMFNI(k) != Real(0.0);
    has_s = has_s || DUMQS(k) != Real(0.0) || DUMFNS(k) != Real(0.0);
    has_c = has_c || DUMC(k) != Real(0.0) || DUMFNC(k) != Real(0.0);
    has_g = has_g || DUMG(k) != Real(0.0) || DUMFNG(k) != Real(0.0);
    DUMR(k) = DUMR(k) * rho_k;
    DUMI(k) = DUMI(k) * rho_k;
    DUMFNI(k) = DUMFNI(k) * rho_k;
    DUMQS(k) = DUMQS(k) * rho_k;
    DUMFNS(k) = DUMFNS(k) * rho_k;
    DUMFNR(k) = DUMFNR(k) * rho_k;
    DUMC(k) = DUMC(k) * rho_k;
    DUMFNC(k) = DUMFNC(k) * rho_k;
    DUMG(k) = DUMG(k) * rho_k;
    DUMFNG(k) = DUMFNG(k) * rho_k;
  }

  // Substepped fallout of one species (mass q, number n): the Fortran's
  // FALOUT arrays are formed from the values before this substep's
  // updates, so carry FALOUT(k+1) down the column in a scalar.
  auto fall = [&](int nstep, int iF, int iFN, int iD, int iDN, int iSTEN, int iNTEN) {
    const Real dttmp = DT / Real(nstep);
    for (int n = 1; n <= nstep; ++n) {
      int k = KTE;
      Real fq_kp1 = wk(ic, iF, k) * wk(ic, iD, k);
      Real fn_kp1 = wk(ic, iFN, k) * wk(ic, iDN, k);
      Real temz = Real(1.0) / DZQ(k);
      Real temr = Real(1.0) / (Real(nstep) * RHO(k));
      Real faltnd = fq_kp1 * temz;
      Real faltndn = fn_kp1 * temz;
      wk(ic, iSTEN, k) = wk(ic, iSTEN, k) - faltnd * temr;
      wk(ic, iNTEN, k) = wk(ic, iNTEN, k) - faltndn * temr;
      wk(ic, iD, k) = wk(ic, iD, k) - faltnd * dttmp;
      wk(ic, iDN, k) = wk(ic, iDN, k) - faltndn * dttmp;
      Real fq_k = fq_kp1;
      for (k = KTE - 1; k >= KTS; --k) {
        fq_k = wk(ic, iF, k) * wk(ic, iD, k);
        const Real fn_k = wk(ic, iFN, k) * wk(ic, iDN, k);
        temz = Real(1.0) / DZQ(k);
        temr = Real(1.0) / (Real(nstep) * RHO(k));
        faltnd = (fq_kp1 - fq_k) * temz;
        faltndn = (fn_kp1 - fn_k) * temz;
        wk(ic, iSTEN, k) = wk(ic, iSTEN, k) + faltnd * temr;
        wk(ic, iNTEN, k) = wk(ic, iNTEN, k) + faltndn * temr;
        wk(ic, iD, k) = wk(ic, iD, k) + faltnd * dttmp;
        wk(ic, iDN, k) = wk(ic, iDN, k) + faltndn * dttmp;
        fq_kp1 = fq_k;
        fn_kp1 = fn_k;
      }
      precrt = precrt + (fq_k) * dttmp;
    }
  };
  if (has_r) fall(NSTEPR, W_FR, W_FNR, W_DUMR, W_DUMFNR, W_QRS, W_NRT);    // RAIN
  if (has_i) fall(NSTEPI, W_FI, W_FNI, W_DUMI, W_DUMFNI, W_QIS, W_NIT);     // CLOUD ICE
  if (has_c) fall(NSTEPC, W_FC, W_FNC, W_DUMC, W_DUMFNC, W_QCS, W_NCT);    // CLOUD DROPLETS
  if (has_s) fall(NSTEPS, W_FS, W_FNS, W_DUMQS, W_DUMFNS, W_QNIS, W_NST);   // SNOW
  if (has_g) fall(NSTEPG, W_FG, W_FNG, W_DUMG, W_DUMFNG, W_QGS, W_NGT);     // GRAUPEL

  //---------------------------------------------------------- final kloop
  for (int k = KTS; k <= KTE; ++k) {
    const Real rho_k = RHO(k);
    QR3DTEN(k) = QR3DTEN(k) + QRSTEN(k);
    QI3DTEN(k) = QI3DTEN(k) + QISTEN(k);
    QC3DTEN(k) = QC3DTEN(k) + QCSTEN(k);
    QG3DTEN(k) = QG3DTEN(k) + QGSTEN(k);
    QNI3DTEN(k) = QNI3DTEN(k) + QNISTEN(k);

    if (QI3D(k) >= P.qsmall && T3D(k) < P.tmelt && LAMI(k) >= Real(1.0e-10)) {
      if (Real(1.0) / LAMI(k) >= Real(2.0) * P.dcs) {
        QNI3DTEN(k) = QNI3DTEN(k) + QI3D(k) / DT + QI3DTEN(k);
        NS3DTEN(k) = NS3DTEN(k) + NI3D(k) / DT + NI3DTEN(k);
        QI3DTEN(k) = -QI3D(k) / DT;
        NI3DTEN(k) = -NI3D(k) / DT;
      }
    }

    QC3D(k) = QC3D(k) + QC3DTEN(k) * DT;
    QI3D(k) = QI3D(k) + QI3DTEN(k) * DT;
    QNI3D(k) = QNI3D(k) + QNI3DTEN(k) * DT;
    QR3D(k) = QR3D(k) + QR3DTEN(k) * DT;
    NC3D(k) = NC3D(k) + NC3DTEN(k) * DT;
    NI3D(k) = NI3D(k) + NI3DTEN(k) * DT;
    NS3D(k) = NS3D(k) + NS3DTEN(k) * DT;
    NR3D(k) = NR3D(k) + NR3DTEN(k) * DT;
    QG3D(k) = QG3D(k) + QG3DTEN(k) * DT;
    NG3D(k) = NG3D(k) + NG3DTEN(k) * DT;

    if (fix_round) {      // near 290 K single precision drops changes below 1.5e-5 K per step: keep what is rounded off
      const double t = double(T3D(k)) + double(T3DTEN(k)) * double(DT);
      T3D(k) = Real(t);
      wk(ic, W_TREST, k) += Real(t - double(T3D(k)));
    } else {
      T3D(k) = T3D(k) + T3DTEN(k) * DT;
    }
    QV3D(k) = QV3D(k) + QV3DTEN(k) * DT;
    if (eqtset == 2) PRES(k) = rho_k * T3D(k) * (P.r + P.rv * QV3D(k));

    Real EVS = fmin2(PRES(k) * Real(0.5), Real(611.2) * libm::exp(Real(17.67) * (T3D(k) - Real(273.15)) / (T3D(k) - Real(29.65))));
    Real EIS = fmin2(PRES(k) * Real(0.5), Real(611.2) * libm::exp(Real(21.8745584) * (T3D(k) - Real(273.15)) / (T3D(k) - Real(7.66))));
    if (EIS > EVS) EIS = EVS;
    const Real QVS = P.ep_2 * EVS / (PRES(k) - EVS);
    const Real QVI = P.ep_2 * EIS / (PRES(k) - EIS);
    const Real QVQVS = QV3D(k) / QVS;
    const Real QVQVSI = QV3D(k) / QVI;

    if (QVQVS < Real(0.9)) {
      if (QR3D(k) < P.qthr) {
        QV3D(k) = QV3D(k) + QR3D(k);
        T3D(k) = T3D(k) - QR3D(k) * ECND(k);
        QR3D(k) = Real(0.0);
      }
      if (QC3D(k) < P.qthr) {
        QV3D(k) = QV3D(k) + QC3D(k);
        T3D(k) = T3D(k) - QC3D(k) * ECND(k);
        QC3D(k) = Real(0.0);
      }
    }
    if (QVQVSI < Real(0.9)) {
      if (QI3D(k) < P.qthr) {
        QV3D(k) = QV3D(k) + QI3D(k);
        T3D(k) = T3D(k) - QI3D(k) * EDEP(k);
        QI3D(k) = Real(0.0);
      }
      if (QNI3D(k) < P.qthr) {
        QV3D(k) = QV3D(k) + QNI3D(k);
        T3D(k) = T3D(k) - QNI3D(k) * EDEP(k);
        QNI3D(k) = Real(0.0);
      }
      if (QG3D(k) < P.qthr) {
        QV3D(k) = QV3D(k) + QG3D(k);
        T3D(k) = T3D(k) - QG3D(k) * EDEP(k);
        QG3D(k) = Real(0.0);
      }
    }

    if (QC3D(k) < P.qsmall) { QC3D(k) = Real(0.0); NC3D(k) = Real(0.0); }
    if (QR3D(k) < P.qsmall) { QR3D(k) = Real(0.0); NR3D(k) = Real(0.0); }
    if (QI3D(k) < P.qsmall) { QI3D(k) = Real(0.0); NI3D(k) = Real(0.0); }
    if (QNI3D(k) < P.qsmall) { QNI3D(k) = Real(0.0); NS3D(k) = Real(0.0); }
    if (QG3D(k) < P.qsmall) { QG3D(k) = Real(0.0); NG3D(k) = Real(0.0); }

    Real LAMS = Real(0.0), LAMR = Real(0.0), LAMG = Real(0.0), LAMC = Real(0.0), PGAM = Real(0.0);
    if (!(QC3D(k) < P.qsmall && QI3D(k) < P.qsmall && QNI3D(k) < P.qsmall && QR3D(k) < P.qsmall &&
          QG3D(k) < P.qsmall)) {
      // INSTANTANEOUS PROCESSES
      if (QI3D(k) >= P.qsmall && T3D(k) >= P.tmelt) {
        QR3D(k) = QR3D(k) + QI3D(k);
        T3D(k) = T3D(k) - QI3D(k) * EFRZ(k);
        QI3D(k) = Real(0.0);
        NR3D(k) = NR3D(k) + NI3D(k);
        NI3D(k) = Real(0.0);
      }
      // HOMOGENEOUS FREEZING OF CLOUD WATER
      if (T3D(k) <= Real(233.15) && QC3D(k) >= P.qsmall) {
        QI3D(k) = QI3D(k) + QC3D(k);
        T3D(k) = T3D(k) + QC3D(k) * EFRZ(k);
        QC3D(k) = Real(0.0);
        NI3D(k) = NI3D(k) + NC3D(k);
        NC3D(k) = Real(0.0);
      }
      // HOMOGENEOUS FREEZING OF RAIN (IGRAUP=0)
      if (T3D(k) <= Real(233.15) && QR3D(k) >= P.qsmall) {
        QG3D(k) = QG3D(k) + QR3D(k);
        T3D(k) = T3D(k) + QR3D(k) * EFRZ(k);
        QR3D(k) = Real(0.0);
        NG3D(k) = NG3D(k) + NR3D(k);
        NR3D(k) = Real(0.0);
      }

      NI3D(k) = fmax2(Real(0.0), NI3D(k));
      NS3D(k) = fmax2(Real(0.0), NS3D(k));
      NC3D(k) = fmax2(Real(0.0), NC3D(k));
      NR3D(k) = fmax2(Real(0.0), NR3D(k));
      NG3D(k) = fmax2(Real(0.0), NG3D(k));

      // CLOUD ICE
      if (QI3D(k) >= P.qsmall) {
        LAMI(k) = pw(CONS[12] * NI3D(k) / QI3D(k), Real(1.0) / P.di);
        if (LAMI(k) < P.lammini) {
          LAMI(k) = P.lammini;
          const Real N0I = pw(LAMI(k), P.di + Real(1.0)) * QI3D(k) / CONS[12];
          NI3D(k) = N0I / LAMI(k);
        } else if (LAMI(k) > P.lammaxi) {
          LAMI(k) = P.lammaxi;
          const Real N0I = pw(LAMI(k), P.di + Real(1.0)) * QI3D(k) / CONS[12];
          NI3D(k) = N0I / LAMI(k);
        }
      }
      // RAIN
      if (QR3D(k) >= P.qsmall) {
        LAMR = pw(PI * P.rhow * NR3D(k) / QR3D(k), Real(1.0) / Real(3.0));
        if (LAMR < P.lamminr) {
          LAMR = P.lamminr;
          const Real N0RR = pow4(LAMR) * QR3D(k) / (PI * P.rhow);
          NR3D(k) = N0RR / LAMR;
        } else if (LAMR > P.lammaxr) {
          LAMR = P.lammaxr;
          const Real N0RR = pow4(LAMR) * QR3D(k) / (PI * P.rhow);
          NR3D(k) = N0RR / LAMR;
        }
      }
      // CLOUD DROPLETS
      if (QC3D(k) >= P.qsmall) {
        PGAM = Real(0.0005714) * (NC3D(k) / Real(1.0e6) * rho_k) + Real(0.2714);
        PGAM = Real(1.0) / sq(PGAM) - Real(1.0);
        PGAM = fmax2(PGAM, Real(2.0));
        PGAM = fmin2(PGAM, Real(10.0));
        LAMC = pw(CONS[26] * NC3D(k) * impl::gamma(PGAM + Real(4.0)) / (QC3D(k) * impl::gamma(PGAM + Real(1.0))), Real(1.0) / Real(3.0));
        const Real LAMMIN = (PGAM + Real(1.0)) / Real(60.0e-6);
        const Real LAMMAX = (PGAM + Real(1.0)) / Real(1.0e-6);
        if (LAMC < LAMMIN) {
          LAMC = LAMMIN;
          NC3D(k) = libm::exp(Real(3.0) * libm::log(LAMC) + libm::log(QC3D(k)) +
                                libm::log(impl::gamma(PGAM + Real(1.0))) - libm::log(impl::gamma(PGAM + Real(4.0)))) /
                    CONS[26];
        } else if (LAMC > LAMMAX) {
          LAMC = LAMMAX;
          NC3D(k) = libm::exp(Real(3.0) * libm::log(LAMC) + libm::log(QC3D(k)) +
                                libm::log(impl::gamma(PGAM + Real(1.0))) - libm::log(impl::gamma(PGAM + Real(4.0)))) /
                    CONS[26];
        }
      }
      // SNOW
      if (QNI3D(k) >= P.qsmall) {
        LAMS = pw(CONS[1] * NS3D(k) / QNI3D(k), Real(1.0) / P.ds);
        if (LAMS < P.lammins) {
          LAMS = P.lammins;
          const Real N0S = pw(LAMS, P.ds + Real(1.0)) * QNI3D(k) / CONS[1];
          NS3D(k) = N0S / LAMS;
        } else if (LAMS > P.lammaxs) {
          LAMS = P.lammaxs;
          const Real N0S = pw(LAMS, P.ds + Real(1.0)) * QNI3D(k) / CONS[1];
          NS3D(k) = N0S / LAMS;
        }
      }
      // GRAUPEL
      if (QG3D(k) >= P.qsmall) {
        LAMG = pw(CONS[2] * NG3D(k) / QG3D(k), Real(1.0) / P.dg);
        if (LAMG < P.lamming) {
          LAMG = P.lamming;
          const Real N0G = pw(LAMG, P.dg + Real(1.0)) * QG3D(k) / CONS[2];
          NG3D(k) = N0G / LAMG;
        } else if (LAMG > P.lammaxg) {
          LAMG = P.lammaxg;
          const Real N0G = pw(LAMG, P.dg + Real(1.0)) * QG3D(k) / CONS[2];
          NG3D(k) = N0G / LAMG;
        }
      }
    }
    // 500 CONTINUE

    if (dorad) {
      out.effi(i, j, k) = (QI3D(k) >= P.qsmall) ? Real(3.0) / LAMI(k) / Real(2.0) * Real(1.0e6) : Real(25.0);
      out.effs(i, j, k) = (QNI3D(k) >= P.qsmall) ? Real(3.0) / LAMS / Real(2.0) * Real(1.0e6) : Real(25.0);
      out.effc(i, j, k) = (QC3D(k) >= P.qsmall)
                          ? impl::gamma(PGAM + Real(4.0)) / impl::gamma(PGAM + Real(3.0)) / LAMC / Real(2.0) * Real(1.0e6)
                          : Real(25.0);
      if (dorad6) {
        out.effr(i, j, k) = (QR3D(k) >= P.qsmall) ? Real(3.0) / LAMR / Real(2.0) * Real(1.0e6) : Real(25.0);
        out.effg(i, j, k) = (QG3D(k) >= P.qsmall) ? Real(3.0) / LAMG / Real(2.0) * Real(1.0e6) : Real(25.0);
        if (QI3D(k) >= P.qsmall && QNI3D(k) >= P.qsmall)
          out.effis(i, j, k) = Real(3.0) / Real(2.0) * Real(1.0e6) * (Real(1.0) / pow4(LAMI(k)) + Real(1.0) / pow4(LAMS)) /
                           (Real(1.0) / cube(LAMI(k)) + Real(1.0) / cube(LAMS));
        if (QI3D(k) >= P.qsmall && QNI3D(k) < P.qsmall) out.effis(i, j, k) = out.effi(i, j, k);
        if (QI3D(k) < P.qsmall && QNI3D(k) >= P.qsmall) out.effis(i, j, k) = out.effs(i, j, k);
        if (QI3D(k) < P.qsmall && QNI3D(k) < P.qsmall) out.effis(i, j, k) = Real(25.0);
      }
    }

    NI3D(k) = fmin2(NI3D(k), Real(0.3e6) / rho_k);
    NC3D(k) = P.ndcnst * Real(1.0e6) / rho_k;
  }
  return iflag;
}

//---------------------------------------------------------------------------
// MP_GRAUPEL's part of one column: W_T holds the temperature on entry and exit.
KOKKOS_INLINE_FUNCTION void Column::column(int i, int j, int ic, int& err) const {
  for (int v = 0; v < W_NZERO; ++v)
    for (int k = 1; k <= nk; ++k) wk(ic, v, k) = Real(0.0);
  for (int k = 1; k <= nk; ++k) PRES(k) = prs(i, j, k);

  Real precprt = Real(0.0);
  if (micro(i, j, ic, precprt) != 0) err += 1;

  if (dorad) {
    if (radopt == 1) {
      for (int k = 1; k <= nk; ++k) {
        out.effi(i, j, k) = fmin2(out.effi(i, j, k), Real(400.0));
        out.effs(i, j, k) = fmin2(out.effs(i, j, k), Real(400.0));
        out.effis(i, j, k) = fmin2(out.effis(i, j, k), Real(400.0));
      }
    } else if (radopt == 2) {
      for (int k = 1; k <= nk; ++k) {
        out.effc(i, j, k) = out.effc(i, j, k) * Real(1.0e-6);
        out.effi(i, j, k) = fmin2(Real(140.0), out.effi(i, j, k)) * Real(1.0e-6);
        out.effs(i, j, k) = out.effs(i, j, k) * Real(1.0e-6);
      }
    }
  }
  if (getvt) {
    for (int k = 1; k <= nk; ++k) {
      out.vtc(i, j, k) = FC(k);
      out.vtr(i, j, k) = FR(k);
      out.vti(i, j, k) = FI(k);
      out.vts(i, j, k) = FS(k);
      out.vtg(i, j, k) = FG(k);
    }
  }
  out.rain(i, j) = out.rain(i, j) + Real(0.1) * precprt;
  if (out.rain2.is_allocated()) out.rain2(i, j) = out.rain2(i, j) + Real(0.1) * precprt;
  out.prate(i, j) = precprt * rdt;
}

KOKKOS_INLINE_FUNCTION void Column::mp_graupel(int i, int j, int ic, int& err) const {
  for (int k = 1; k <= nk; ++k) T3D(k) = t(i, j, k);
  for (int k = 1; k <= khom; ++k) hom(i, j, k, H_PRE) = hom(i, j, k, H_TPRE) = Real(0.0);
  column(i, j, ic, err);
  for (int k = 1; k <= nk; ++k) t(i, j, k) = T3D(k);
  for (int k = 1; k <= khom; ++k) hom(i, j, k, H_T) = T3D(k);
}

// misclibs.F pdefqtest (pdscheme = 1): clip values below rmax and rescale the
// column to keep its mass. The sums are double in every build.
KOKKOS_INLINE_FUNCTION void Column::pdefq(int i, int j, int n, Real rmax) const {
  double t1 = 0.0, t2 = 0.0;
  for (int k = 1; k <= nk; ++k) {
    t1 = t1 + double(rho(i, j, k) * q(i, j, k, n));
    if (q(i, j, k, n) < rmax) q(i, j, k, n) = Real(0.0);
    t2 = t2 + double(rho(i, j, k) * q(i, j, k, n));
  }
  double t3 = (t1 + 1.0e-20) / (t2 + 1.0e-20);
  if (t3 < 0.0) t3 = 1.0;
  for (int k = 1; k <= nk; ++k) q(i, j, k, n) = Real(t3 * double(q(i, j, k, n)));
}

// cm1k option fix_clip_water (issue 41): pdefq sets negative condensate to zero, and where the column's total is
// negative too it cannot rescale, so it makes water. Before it, fill each negative value of qc, qr, qi, qs, qg
// from the vapour of the same point, as far as there is vapour, and warm the air by the latent heat, with the
// same factors as the condensation and deposition of the scheme (kloop1), so that water and energy are kept.
// What vapour cannot fill is left to pdefq as before.
KOKKOS_INLINE_FUNCTION void Column::refill(int i, int j, int ic) const {
  for (int k = 1; k <= nk; ++k) {
    const Real qliq = q(i, j, k, nqc) + q(i, j, k, nqr), qice = q(i, j, k, nqi) + q(i, j, k, nqs) + q(i, j, k, nqg);
    const Real cvm = Real(1.0) / (p.cv + p.cvv * QV3D(k) + p.cpl * qliq + p.cpi * qice);
    const Real cpm = p.cp * (Real(1.0) + Real(0.887) * QV3D(k));
    const Real lv = p.lv1 - p.lv2 * T3D(k), ls = p.ls1 - p.ls2 * T3D(k);
    for (int n = nqc; n <= nqg; ++n) {
      if (!(q(i, j, k, n) < Real(0.0)) || !(QV3D(k) > Real(0.0))) continue;
      const Real take = Kokkos::fmin(-q(i, j, k, n), QV3D(k));
      const Real l = (n == nqc || n == nqr) ? lv : ls;
      QV3D(k) = QV3D(k) - take;
      q(i, j, k, n) = q(i, j, k, n) + take;
      T3D(k) = T3D(k) + take * (eqtset == 2 ? (l - p.rv * T3D(k)) * cvm : l / cpm);
    }
  }
}

// cm1k option fix_mp_rounding: finish() for eqtset = 2 in double precision. In single precision 1/p00 is 2.5e-8 too
// small, so that finish() makes the Exner function too small and theta 2.1e-6 K too large on average each time, always with that sign.
KOKKOS_INLINE_FUNCTION void Column::finish_double(int i, int j, int k, double tnew) const {
  const double pnew = double(RHO(k)) * (double(rd) + double(p.rv) * double(QV3D(k))) * tnew;
  prs(i, j, k) = Real(pnew);
  pp3d(i, j, k) = Real(Kokkos::pow(pnew / 1.0e5, double(rd) / double(cp)) - double(pi0(k)));
  th3d(i, j, k) = Real(tnew / (double(pi0(k)) + double(pp3d(i, j, k))) - double(th0(k)));
}

// mp_driver.F: pressure and theta (or density) from the new temperature, with the constants of constants.F, not those of the scheme
KOKKOS_INLINE_FUNCTION void Column::finish(int i, int j, int k, Real tnew, Real told, Real qvold) const {
  constexpr Real rp00 = Real(1.0) / Real(1.0e5);
  const Real rovcp = rd / cp, reps = p.rv / rd;
  if (Kokkos::fabs(tnew - told) >= tsmall || Kokkos::fabs(QV3D(k) - qvold) >= qsmall) {
    if (eqtset == 2) {
      prs(i, j, k) = RHO(k) * (rd + p.rv * QV3D(k)) * tnew;
      pp3d(i, j, k) = pw(prs(i, j, k) * rp00, rovcp) - pi0(k);
      th3d(i, j, k) = tnew / (pi0(k) + pp3d(i, j, k)) - th0(k);
    } else {
      th3d(i, j, k) = tnew / (pi0(k) + pp3d(i, j, k)) - th0(k);
      rho(i, j, k) = prs(i, j, k) / (rd * tnew * (Real(1.0) + QV3D(k) * reps));
    }
  }
}

KOKKOS_INLINE_FUNCTION void Column::driver(int i, int j, int ic, int& err) const {
  for (int k = 1; k <= nk; ++k) {
    T3D(k) = (th0(k) + th3d(i, j, k)) * (pi0(k) + pp3d(i, j, k));
    wk(ic, W_TOLD, k) = T3D(k);
    if (fix_round) wk(ic, W_TREST, k) = Real((double(th0(k)) + double(th3d(i, j, k))) * (double(pi0(k)) + double(pp3d(i, j, k))) - double(T3D(k)));
    wk(ic, W_QVOLD, k) = QV3D(k);
  }
  for (int k = 1; k <= khom; ++k) hom(i, j, k, H_PRE) = hom(i, j, k, H_TPRE) = Real(0.0);
  if (fix_clip) refill(i, j, ic);
  pdefq(i, j, nqv, Real(0.0));
  for (int n = nqc; n <= nqg; ++n) pdefq(i, j, n, qsmall);

  column(i, j, ic, err);

  for (int k = 1; k <= khom; ++k) {      // homogenize() finishes these levels
    hom(i, j, k, H_T) = T3D(k);
    hom(i, j, k, H_TOLD) = wk(ic, W_TOLD, k);
    hom(i, j, k, H_QVOLD) = wk(ic, W_QVOLD, k);
  }
  for (int k = khom + 1; k <= nk; ++k) {
    const Real told = wk(ic, W_TOLD, k), qvold = wk(ic, W_QVOLD, k);
    if (!fix_round) finish(i, j, k, T3D(k), told, qvold);
    else if (Kokkos::fabs(T3D(k) - told) >= tsmall || Kokkos::fabs(QV3D(k) - qvold) >= qsmall) finish_double(i, j, k, double(T3D(k)) + double(wk(ic, W_TREST, k)));
  }
}

// Columns that the scheme leaves as they are: no negative vapour, all
// condensate below qsmall (and not negative with fix_clip_water), and no level near saturation, so that micro() skips
// every level. Applies what driver() does to such a column (clips, default
// radii, no rain) and returns true; otherwise changes nothing.
KOKKOS_INLINE_FUNCTION bool Column::clear(int i, int j) const {
  const Params& P = p;
  const ColumnOf th(th3d, i, j), pp(pp3d, i, j), pr(prs, i, j);
  const auto species = [&](int n) { return &q(i, j, 0, n); };
  const int sk = q.stride_k();
  const Real *const v = species(nqv), *const c = species(nqc), *const r = species(nqr), *const ice = species(nqi),
             *const s = species(nqs), *const g = species(nqg);
  for (int k = 1; k <= nk; ++k) {
    const int o = k * sk;
    const Real qv = v[o];
    if (!(qv >= Real(0.0) && c[o] < qsmall && r[o] < qsmall && ice[o] < qsmall && s[o] < qsmall && g[o] < qsmall)) return false;
    // refill() warms the air here, as in the Fortran
    if (fix_clip && qv > Real(0.0) && (c[o] < Real(0.0) || r[o] < Real(0.0) || ice[o] < Real(0.0) || s[o] < Real(0.0) || g[o] < Real(0.0))) return false;
    const Real T = (th0(k) + th(k)) * (pi0(k) + pp(k)), pres = pr(k);
    Real es = fmin2(pres * Real(0.5), Real(611.2) * libm::exp(Real(17.67) * (T - Real(273.15)) / (T - Real(29.65))));
    if (T < P.tmelt) {
      const Real EIS = fmin2(pres * Real(0.5), Real(611.2) * libm::exp(Real(21.8745584) * (T - Real(273.15)) / (T - Real(7.66))));
      if (!(EIS > es)) es = EIS;
    }
    const Real qs = P.ep_2 * es / (pres - es);
    if (!(qv / qs < Real(0.999))) return false;
  }
  for (int n : {nqc, nqi, nqs, nqr, nqg, nnci, nncs, nncr, nncg}) {
    Real* const x = species(n);
    for (int k = 1; k <= nk; ++k) if (x[k * sk] != Real(0.0) || Kokkos::signbit(x[k * sk])) x[k * sk] = Real(0.0);   // also -0
  }
  if (dorad) {
    const Real radius = radopt == 2 ? Real(25.0) * Real(1.0e-6) : Real(25.0);
    for (const FArray3* a : {&out.effc, &out.effi, &out.effs}) {
      const ColumnOf x(*a, i, j);
      for (int k = 1; k <= nk; ++k) if (x(k) != radius) x(k) = radius;
    }
    if (dorad6) for (int k = 1; k <= nk; ++k) out.effr(i, j, k) = out.effg(i, j, k) = out.effis(i, j, k) = radius;
  }
  out.prate(i, j) = Real(0.0);
  return true;
}

// The columns in a list. The Column must be the first member, as in
// GraupelColumn: with a lambda that held the list first, ROCm's compiler made
// micro(), which both kernels call, use the stack 4 times as often, and the
// kernel took 1.4 times as long on an MI250X (docs/reports/10_scaling.md).
struct ListedColumn {
  Column c;
  Kokkos::View<int*, Device> list;
  int first, ni;
  KOKKOS_INLINE_FUNCTION void operator()(int ic, int& err) const {
    const int n = list(first + ic);
    c.driver(n % ni + 1, n / ni + 1, ic, err);
  }
};

struct GraupelColumn {
  Column c;
  KOKKOS_INLINE_FUNCTION void operator()(int i, int j, int ic, int& err) const { c.mp_graupel(i, j, ic, err); }
};

Column make_column(const Options& o, const Params& p, int nk, Real dt, const Kokkos::View<Real***, Device>& wk,
                   const Output& out) {
  if (!out.rain.is_allocated() || !out.prate.is_allocated())
    throw std::runtime_error("cm1k morrison: the rain and prate arrays are required");
  Column c;
  c.p = p;
  c.nk = nk;
  c.eqtset = o.eqtset;
  c.radopt = o.radopt;
  c.fix_clip = o.fix_clip_water;
  c.fix_round = o.fix_rounding;   // check(): eqtset = 2 only
  c.rd = o.rd;
  c.cp = o.cp;
  c.lognormal = o.lognormal_droplets;
  auto group = [](const char* what, std::initializer_list<const FArray3*> a) {
    int n = 0;
    for (const auto* x : a) n += x->is_allocated();
    if (n != 0 && n != int(a.size())) throw std::runtime_error(std::string("cm1k morrison: allocate all or none of ") + what);
    return n != 0;
  };
  c.getvt = group("the fall speeds", {&out.vtc, &out.vtr, &out.vti, &out.vts, &out.vtg});
  c.dorad = group("effc, effi, effs", {&out.effc, &out.effi, &out.effs});
  c.dorad6 = group("effr, effg, effis", {&out.effr, &out.effg, &out.effis});
  if (o.radopt == 1 ? c.dorad != c.dorad6 : c.dorad6)
    throw std::runtime_error("cm1k morrison: effr, effg and effis go with effc, effi and effs for radopt = 1, and only then");
  c.dt = dt;
  c.rdt = Real(1.0) / dt;
  c.tsmall = o.tsmall;
  c.qsmall = o.qsmall;
  c.wk = wk;
  c.out = out;
  return c;
}

} // namespace

//---------------------------------------------------------------------------
Morrison::Morrison(const Options& o, int ni, int nj, int nk, int ncol_block)
    : m_o(o), m_ni(ni), m_nj(nj), m_nk(nk)
{
  m_o.check();
  m_p = Params::init(m_o);
  if (ncol_block <= 0) {
    // A GPU wants as many columns at once as fit in about 1.5 GB of work space.
    const size_t column = size_t(NWORK) * size_t(nk + 1) * sizeof(Real);
    ncol_block = std::is_same_v<MemSpace, Kokkos::HostSpace> ? ni : int(std::min<size_t>(1500000000 / column, 131072));
  }
  // Fewer than 2^31 elements: Kokkos indexes device views with 32 bits, and a
  // larger one crashes on a GPU (tests/core/big_array_tests.cpp).
  ncol_block = int(std::min<size_t>(ncol_block, 2147483647 / (size_t(NWORK) * size_t(nk + 1))));
  m_njb = std::clamp(ncol_block / ni, 1, nj);
  m_wk = Kokkos::View<Real***, Device>(Kokkos::view_alloc("morrison_wk", Kokkos::WithoutInitializing), ni * m_njb,
                                       NWORK, nk + 1);
  m_list = Kokkos::View<int*, Device>("morrison_list", 2 * size_t(ni) * nj);
}

template <typename Col>
void Morrison::run(const char* name, Col col) const {
  const int ni = m_ni;
  int nerr = 0;
  for (int j0 = 0; j0 < m_nj; j0 += m_njb) {
    const int ncol = ni * std::min(m_njb, m_nj - j0);
    int e = 0;
    Kokkos::parallel_reduce(
        name, Kokkos::RangePolicy<ExeSpace>(0, ncol),
        KOKKOS_LAMBDA(int ic, int& err) { col(ic % ni + 1, j0 + ic / ni + 1, ic, err); }, e);
    nerr += e;
  }
  check(nerr);
}

void Morrison::check(int nerr) {
  if (nerr != 0)
    throw std::runtime_error("cm1k morrison: satadj2 did not converge in " + std::to_string(nerr) + " column(s)");
}

//---------------------------------------------------------------------------
// do_subcloud_homog

FArray4 Morrison::hom_space(int kzcb) const {
  if (kzcb < 1 || kzcb > m_nk) throw std::runtime_error("cm1k morrison: the subcloud layer has no levels, or more than the grid");
  if (!m_hom.is_allocated() || m_hom.ub(2) < kzcb) m_hom = FArray4("morrison_hom", {1, 1, 1, 1}, {m_ni, m_nj, kzcb, NHOM});
  return m_hom;
}

// compute_kzcb and misclibs.F cloud_base_level: the level below the lowest one with at least 0.2% cloudy points, else
// below the condensation level of the mean air of level 1, else below the first level at 100 m or more. The Fortran
// calls it after refill_condensate and pdefqtest. qc is taken as they leave it, so the first criterion is exact; the
// second uses pressure, theta and vapour from before them (it acts in cloudless fields, where they change next to nothing).
int Morrison::subcloud_top(const SubcloudHomog& h, const FArray1& pi0, const FArray1& th0, const FArray3& rho,
                           const FArray3& prs, const FArray3& pp3d, const FArray3& th3d, const FArray4& q3d) const {
  const int ni = m_ni, nj = m_nj, nk = m_nk;
  const Decomp& d = *h.decomp;
  const bool fix_clip = m_o.fix_clip_water;
  const Real qsmall = m_o.qsmall;
  const std::int64_t points = std::int64_t(d.nx) * d.ny;
  ExactSum::check_terms(std::int64_t(ni) * nj);

  const Kokkos::View<std::int64_t*, Device> count("morrison_ncld", size_t(nk) + 1);
  Kokkos::parallel_for("morrison_ncld", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) {
    const auto refilled = [&](int k) {
      const Real qc = q3d(i, j, k, nqc), qv = q3d(i, j, k, nqv);
      return fix_clip && qc < Real(0.0) && qv > Real(0.0) ? qc + Kokkos::fmin(-qc, qv) : qc;
    };
    double t1 = 0.0, t2 = 0.0;
    Real most = Real(0.0);
    for (int k = 1; k <= nk; ++k) {
      const Real qc = refilled(k);
      t1 = t1 + double(rho(i, j, k) * qc);
      t2 = t2 + double(rho(i, j, k) * (qc < qsmall ? Real(0.0) : qc));
      most = fmax2(most, qc);
    }
    if (!(most > Real(0.0))) return;
    double t3 = (t1 + 1.0e-20) / (t2 + 1.0e-20);
    if (t3 < 0.0) t3 = 1.0;
    for (int k = 1; k <= nk; ++k) {
      const Real qc = refilled(k);
      if (Real(t3 * double(qc < qsmall ? Real(0.0) : qc)) >= Real(1.0e-5)) Kokkos::atomic_inc(&count(k));
    }
  });
  const auto n = Kokkos::create_mirror_view_and_copy(HostSpace(), count);
  std::vector<ExactSum> cloudy(static_cast<size_t>(nk));
  for (int k = 1; k <= nk; ++k) cloudy[size_t(k - 1)].hi = n(k);
  allreduce(d, cloudy);
  int kcb = 0;
  for (int k = 1; k <= nk && kcb == 0; ++k) {
    const auto& c = cloudy[size_t(k - 1)];
    if (((c.top << 32) + c.hi) * 500 >= points) kcb = k;
  }

  if (kcb == 0) {
    const Real rovcp = m_o.rd / m_o.cp;
    std::vector<ExactSum> s(static_cast<size_t>(nk) + 2);
    const auto level = [&](ExactSum& to, int k, int what) {
      const double scale = what == 0 ? 1.0 / 1024.0 : what == 1 ? 1.0 / 8.0 : 1.0;   // for the range of ExactSum
      Kokkos::parallel_reduce("morrison_lcl", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j, std::int64_t& hi, std::int64_t& lo) {
        double v = double(prs(i, j, k));
        if (what == 1) {
          const Real tk = (th0(k) + th3d(i, j, k)) * (pi0(k) + pp3d(i, j, k));
          v = double(tk * pw(phys::p00 / prs(i, j, k), rovcp));
        } else if (what == 2) {
          v = double(q3d(i, j, k, nqv));
        }
        ExactSum::add(v * scale, hi, lo);
      }, to.hi, to.lo);
    };
    for (int k = 1; k <= nk; ++k) level(s[size_t(k - 1)], k, 0);
    level(s[size_t(nk)], 1, 1);
    level(s[size_t(nk) + 1], 1, 2);
    allreduce(d, s);
    const double thp = s[size_t(nk)].value() * 8.0 / double(points), qvp = s[size_t(nk) + 1].value() / double(points);
    if (qvp > 0.0 && thp > 0.0) {
      for (int k = 1; k <= nk && kcb == 0; ++k) {
        const double p = s[size_t(k - 1)].value() * 1024.0 / double(points);
        if (qvp >= double(rslf(Real(p), Real(thp * std::pow(p / double(phys::p00), double(rovcp))), m_o.rd / m_p.rv))) kcb = k;
      }
    }
  }
  if (kcb == 0) {
    const auto zh = h.zh.to_host();
    kcb = nk;
    for (int k = nk; k >= 1; --k) if (zh(k) >= Real(100.0)) kcb = k;
  }
  return std::max(1, kcb - 1);
}

// The end of MP_GRAUPEL: takes back the evaporation and cooling of each point and applies the mean of the level.
// Rain has evaporated where it fell. The sums do not depend on the ranks.
void Morrison::homogenize(const Decomp& d, int kzcb, Real dt, const FArray4& q3d, bool vapour, std::vector<double>* means) const {
  const int ni = m_ni, nj = m_nj;
  const auto hom = m_hom;
  ExactSum::check_terms(std::int64_t(ni) * nj);
  constexpr double scale[2] = {65536.0, 64.0};    // of the evaporation and the cooling, for the range of ExactSum
  std::vector<ExactSum> s(size_t(kzcb) * 2);
  for (int k = 1; k <= kzcb; ++k)
    for (int n = 0; n < 2; ++n) {
      auto& x = s[size_t(2 * (k - 1) + n)];
      const double up = scale[n];
      Kokkos::parallel_reduce("morrison_homog_sum", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j, std::int64_t& hi, std::int64_t& lo) {
        ExactSum::add(double(hom(i, j, k, H_PRE + n)) * up, hi, lo);
      }, x.hi, x.lo);
    }
  allreduce(d, s);
  const double points = double(d.nx) * double(d.ny);
  for (int k = 1; k <= kzcb; ++k) {
    const double mean[2] = {s[size_t(2 * (k - 1))].value() / scale[0] / points, s[size_t(2 * (k - 1) + 1)].value() / scale[1] / points};
    if (means) { means->push_back(mean[0]); means->push_back(mean[1]); }
    const Real pre = means ? Real(0.0) : Real(mean[0]), tpre = means ? Real(0.0) : Real(mean[1]);
    Kokkos::parallel_for("morrison_homog", box2(1, ni, 1, nj), KOKKOS_LAMBDA(int i, int j) {
      if (vapour) q3d(i, j, k, nqv) = q3d(i, j, k, nqv) + (hom(i, j, k, H_PRE) - pre) * dt;
      hom(i, j, k, H_T) = hom(i, j, k, H_T) + (tpre - hom(i, j, k, H_TPRE)) * dt;
    });
  }
}

// cm1k option fix_homog_means: the mean evaporation and cooling of the level, added to theta', pi' and vapour as small changes at
// constant density. Through the temperature, as in the Fortran, a good part of them is lost in single precision: a step has 1e-5 to
// 1e-4 K, the last digit of 290 K is 3e-5 K, and finish() passes over changes below tsmall = 1e-4 K where the vapour is as before.
void Morrison::add_means(const std::vector<double>& means, int kzcb, Real dt, bool vapour, const FArray1& pi0, const FArray1& th0,
                         const FArray3& rho, const FArray3& prs, const FArray3& pp3d, const FArray3& th3d, const FArray4& q3d) const {
  const Real rd = m_o.rd, rv = m_p.rv, rovcp = m_o.rd / m_o.cp;
  const bool full = m_o.eqtset == 2;
  for (int k = 1; k <= kzcb; ++k) {
    const Real dq = vapour ? Real(-means[size_t(2 * (k - 1))] * double(dt)) : Real(0.0);
    const Real dtk = Real(means[size_t(2 * (k - 1) + 1)] * double(dt));
    if (dq == Real(0.0) && dtk == Real(0.0)) continue;
    Kokkos::parallel_for("morrison_homog_means", box2(1, m_ni, 1, m_nj), KOKKOS_LAMBDA(int i, int j) {
      const Real pi = pi0(k) + pp3d(i, j, k), t = (th0(k) + th3d(i, j, k)) * pi;
      const Real dlnt = dtk / t, dlnr = rv * dq / (rd + rv * q3d(i, j, k, nqv));
      if (full) {
        const Real dlnp = dlnt + dlnr;
        prs(i, j, k) = prs(i, j, k) + prs(i, j, k) * dlnp;
        pp3d(i, j, k) = pp3d(i, j, k) + rovcp * pi * dlnp;
        th3d(i, j, k) = th3d(i, j, k) + (dtk - t * rovcp * dlnp) / pi;
      } else {
        rho(i, j, k) = rho(i, j, k) - rho(i, j, k) * (dlnt + dlnr);
        th3d(i, j, k) = th3d(i, j, k) + dtk / pi;
      }
      q3d(i, j, k, nqv) = q3d(i, j, k, nqv) + dq;
    });
  }
}

void Morrison::driver(Real dt, const FArray1& pi0, const FArray1& th0, const FArray1& dzq, const FArray3& rho,
                      const FArray3& prs, const FArray3& pp3d, const FArray3& th3d, const FArray4& q3d,
                      const Output& out, const SubcloudHomog* homog) const {
  Column c = make_column(m_o, m_p, m_nk, dt, m_wk, out);
  if (homog && !homog->decomp) throw std::runtime_error("cm1k morrison: subcloud homogenization needs the decomposition");
  c.pi0 = pi0;
  c.th0 = th0;
  c.dzq = dzq;
  c.rho = rho;
  c.prs = prs;
  c.pp3d = pp3d;
  c.th3d = th3d;
  c.q = q3d;
  if (homog) {
    c.khom = subcloud_top(*homog, pi0, th0, rho, prs, pp3d, th3d, q3d);
    c.hom = hom_space(c.khom);
  }
  // Often most columns are clear. Settle those first with a small kernel, so that
  // the large one, with its work arrays, gets only the others.
  const int ni = m_ni, columns = m_ni * m_nj;
  const auto list = m_list;
  Kokkos::parallel_for("morrison_clear", box2(1, ni, 1, m_nj), KOKKOS_LAMBDA(int i, int j) {
    list(i - 1 + ni * (j - 1)) = !c.getvt && c.khom == 0 && c.clear(i, j) ? 0 : 1;
  });
  int active = 0;
  Kokkos::parallel_scan("morrison_list", Kokkos::RangePolicy<ExeSpace, Kokkos::IndexType<int>>(0, columns),
                        KOKKOS_LAMBDA(int n, int& sum, bool final) {
    if (list(n) != 0) { if (final) list(columns + sum) = n; ++sum; }
  }, active);
  int nerr = 0;
  const int block = m_ni * m_njb;
  for (int n0 = 0; n0 < active; n0 += block) {
    int e = 0;
    Kokkos::parallel_reduce("morrison_driver", Kokkos::RangePolicy<ExeSpace, Kokkos::IndexType<int>, Kokkos::LaunchBounds<64>>(0, std::min(block, active - n0)),
                            ListedColumn{c, list, columns + n0, ni}, e);
    nerr += e;
  }
  check(nerr);
  if (homog) {
    const bool direct = homog->direct_means || !homog->vapour;
    std::vector<double> means;
    homogenize(*homog->decomp, c.khom, dt, q3d, homog->vapour, direct ? &means : nullptr);
    Kokkos::parallel_for("morrison_homog_finish", box3(1, ni, 1, m_nj, 1, c.khom), KOKKOS_LAMBDA(int i, int j, int k) {
      c.finish(i, j, k, c.hom(i, j, k, H_T), c.hom(i, j, k, H_TOLD), c.hom(i, j, k, H_QVOLD));
    });
    if (direct) add_means(means, c.khom, dt, homog->vapour, pi0, th0, rho, prs, pp3d, th3d, q3d);
  }
}

void Morrison::mp_graupel(Real dt, const FArray1& dzq, const FArray3& rho, const FArray3& prs, const FArray3& t,
                          const FArray4& q3d, const Output& out, const Decomp* decomp, int kzcb) const {
  Column c = make_column(m_o, m_p, m_nk, dt, m_wk, out);
  c.dzq = dzq;
  c.rho = rho;
  c.prs = prs;
  c.t = t;
  if (decomp) { c.khom = kzcb; c.hom = hom_space(kzcb); }
  c.q = q3d;
  run("morrison_mp_graupel", GraupelColumn{c});
  if (decomp) {
    homogenize(*decomp, kzcb, dt, q3d);
    const auto hom = c.hom;
    Kokkos::parallel_for("morrison_homog_t", box3(1, m_ni, 1, m_nj, 1, kzcb), KOKKOS_LAMBDA(int i, int j, int k) { t(i, j, k) = hom(i, j, k, H_T); });
  }
}

} // namespace cm1k::morrison
