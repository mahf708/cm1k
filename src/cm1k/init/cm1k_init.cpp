#include "cm1k_init.hpp"

#include "cm1k_random.hpp"
#include "share/cm1k_input_file.hpp"
#include "share/cm1k_math.hpp"
#include "share/cm1k_saturation.hpp"

#include <cmath>
#include <fstream>
#include <stdexcept>

namespace cm1k {

namespace {

[[noreturn]] void unported(const std::string& what) { throw std::runtime_error("cm1k: not ported: " + what); }
[[noreturn]] void bad_grid(const std::string& what) { throw std::runtime_error("cm1k: vertical grid: " + what); }

using Column = FArray<1, HostSpace>;

// Host copies of columns that are written back to the model together.
class HostColumns {
public:
  Column operator()(const FArray1& a) {
    m_dev.push_back(a);
    m_host.push_back(a.to_host());
    return m_host.back();
  }
  void write_back() const {
    for (size_t n = 0; n < m_dev.size(); ++n) Kokkos::deep_copy(m_dev[n].view(), m_host[n].view());
  }
private:
  std::vector<FArray1> m_dev;
  std::vector<Column> m_host;
};

// Piecewise-linear sounding: theta (K) and specific humidity (g/g) at heights
// z (m) above the surface, and the surface pressure (Pa).
struct Sounding {
  std::vector<Real> z, th, qv;
  Real prs_sfc;
};

Sounding sounding(int isnd) {
  switch (isnd) {
    case 19:   // BOMEX (Siebesma et al 2003)
      return {{0.0_r, 520.0_r, 1480.0_r, 2000.0_r, 3000.0_r},
              {298.7_r, 298.7_r, 302.4_r, 308.2_r, 311.85_r},
              {0.0170_r, 0.0163_r, 0.0107_r, 0.0042_r, 0.0030_r}, 101500.0_r};
    case 20:   // RICO (VanZanten et al 2011)
      return {{0.0_r, 740.0_r, 3260.0_r, 4000.0_r},
              {297.9_r, 297.9_r, 312.6644_r, 317.0_r},
              {0.0160_r, 0.0138_r, 0.0024_r, 0.0018_r}, 101540.0_r};
    default: unported("isnd = " + std::to_string(isnd));
  }
}

} // namespace

InitConfig InitConfig::from_namelist(const Namelist& nl, const Config& c) {
  InitConfig ic;
  ic.isnd = nl.geti("isnd"); ic.iwnd = nl.geti("iwnd");
  ic.iinit = nl.geti("iinit"); ic.irandp = nl.geti("irandp");
  ic.iorigin = nl.geti("iorigin");
  ic.stretch_z = nl.geti("stretch_z");
  // base.F: testcase 11 changes the sounding of isnd = 19; the other
  // testcases have forcing that is not ported
  if (c.testcase != 0 && c.testcase != 3 && c.testcase != 4 && c.testcase != 5 && c.testcase != 7 && c.testcase != 16 && c.testcase != 17 && c.testcase != 20) unported("initial state of testcase = " + std::to_string(c.testcase) + " (only 0, 3, 4, 5, 7, 16, 17 and 20)");
  if (ic.isnd != 7 && ic.isnd != 15 && ic.isnd != 16 && ic.isnd != 19 && ic.isnd != 20) unported("isnd = " + std::to_string(ic.isnd) + " (only 7, 15, 16, 19 and 20)");
  const bool dycoms = c.testcase == 4 || c.testcase == 5;
  if (dycoms != (ic.isnd == 15)) unported("testcase = " + std::to_string(c.testcase) + " with isnd = " + std::to_string(ic.isnd) + " (4 and 5 go with 15)");
  if (c.testcase == 0 && c.lspgrad != 0 && !c.lsforce_tv) unported("testcase = 0 with lspgrad = " + std::to_string(c.lspgrad) + " and without do_lsforce_tv");
  if (c.sounding.empty() && ic.iwnd == 6 && c.testcase != 4) unported("iwnd = 6 with testcase = " + std::to_string(c.testcase) + " (only 4)");
  if (c.sounding.empty() && ic.iwnd != 6 && ic.iwnd != 9 && ic.iwnd != 10 && ic.iwnd != 11) unported("iwnd = " + std::to_string(ic.iwnd) + " (only 6, 9, 10 and 11)");
  if (ic.iinit < 0 || ic.iinit > 1) unported("iinit = " + std::to_string(ic.iinit) + " (only 0 and 1)");
  if (ic.irandp < 0 || ic.irandp > 1) unported("irandp = " + std::to_string(ic.irandp));
  ic.pert_ztop = nl.getr("pert_ztop", -1.0_r); ic.pert_th_amp = nl.getr("pert_th_amp", -1.0_r); ic.pert_qv_amp = nl.getr("pert_qv_amp", -1.0_r);
  if (ic.irandp != 1 && (ic.pert_ztop >= 0 || ic.pert_th_amp >= 0 || ic.pert_qv_amp >= 0)) throw std::runtime_error("cm1k: pert_ztop, pert_th_amp and pert_qv_amp need irandp = 1");
  if (c.testcase == 17 && ic.irandp == 1 && ic.pert_ztop < 0) throw std::runtime_error("cm1k: testcase = 17 with irandp = 1 needs pert_ztop in &param2, the height (m) up to which the start is perturbed (docs/MAGPIE.md)");
  if (ic.iorigin < 1 || ic.iorigin > 2) unported("iorigin = " + std::to_string(ic.iorigin));
  if (nl.geti("ibalance") != 0) unported("ibalance = " + std::to_string(nl.geti("ibalance")) + " (only 0)");
  if (nl.geti("irst", 0) != 0) unported("irst = 1 (restart)");
  switch (ic.stretch_z) {
    case 0: break;
    case 1:
      ic.ztop = nl.getr("ztop"); ic.str_bot = nl.getr("str_bot"); ic.str_top = nl.getr("str_top");
      ic.dz_bot = nl.getr("dz_bot"); ic.dz_top = nl.getr("dz_top");
      break;
    case 3: case 4: {
      const std::string path = nl.input_path("input_grid_z");
      std::ifstream f = open_input_file(path);
      const int n = c.nz + (ic.stretch_z == 4);
      for (std::string line; int(ic.levels.size()) < n && std::getline(f, line);) {
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
        ic.levels.push_back(Namelist::from_string("&z\n z = " + line + "\n/\n").getr("z"));
      }
      if (int(ic.levels.size()) < n) throw std::runtime_error("cm1k: " + path + " has fewer than " + std::to_string(n) + " levels");
      break;
    }
    default: unported("stretch_z = " + std::to_string(ic.stretch_z));
  }
  return ic;
}

void init_vertical_grid(const InitConfig& ic, Grid& g) {
  HostColumns col;
  const auto zh = col(g.zh), mh = col(g.mh), rmh = col(g.rmh), c1 = col(g.c1), c2 = col(g.c2);
  const auto zf = col(g.zf), mf = col(g.mf), rmf = col(g.rmf);
  const int kb = g.b.kb, ke = g.b.ke, nk = g.b.nk;
  const Real dz = g.dz;

  for (int k = kb; k <= ke + 1; ++k) { zf(k) = dz*Real(k - 1); mf(k) = 1.0_r; }
  for (int k = kb; k <= ke; ++k) { zh(k) = 0.5_r*(zf(k)+zf(k + 1)); mh(k) = 1.0_r; }

  if (ic.stretch_z == 1) {
    // spacing dz_bot below str_bot, dz_top above str_top, smooth in between
    if (!(ic.dz_bot > 0 && ic.dz_top > 0)) bad_grid("dz_bot and dz_top must be positive");
    const Real dz_bot = ic.dz_bot, dz_top = ic.dz_top, str_bot = ic.str_bot, str_top = ic.str_top, ztop = ic.ztop;
    Real nominal_dz = 0.5_r*(dz_bot+dz_top);
    const int nk1 = int(std::lround(str_bot/dz_bot));
    const int nk3 = int(std::lround((ztop-str_top)/dz_top));
    const int nk2 = nk-(nk1+nk3);
    if (std::abs(Real(nk1)*dz_bot-str_bot) > 0.01_r) bad_grid("str_bot is not a multiple of dz_bot");
    if (nk1 < 0 || nk2 < 2 || nk3 < 0 || std::abs(Real(nk2)*nominal_dz-(str_top-str_bot)) >= 0.01_r)
      bad_grid("str_top - str_bot is not (nz - levels below - levels above) * (dz_bot + dz_top)/2; nz = " +
               std::to_string(nk) + ", needed " + std::to_string(double(nk1+nk3)+double((str_top-str_bot)/nominal_dz)));
    if (std::abs(Real(nk3)*dz_top-(ztop-str_top)) > 0.01_r) bad_grid("ztop - str_top is not a multiple of dz_top");
    nominal_dz = (str_top-str_bot)/Real(nk2);
    const Real s2 = (nominal_dz-dz_bot)/(nominal_dz*nominal_dz*Real(nk2 - 1));
    const Real s1 = (dz_bot/nominal_dz)-s2*nominal_dz;
    for (int k = 1; k <= nk1 + 1; ++k) zf(k) = Real(k - 1)*dz_bot;
    const Real zb = zf(nk1 + 1);
    for (int k = nk1 + 1; k <= nk1 + nk2 + 1; ++k)
      zf(k) = zb+(s1+s2*Real(k - 1 - nk1)*nominal_dz)*Real(k - 1 - nk1)*nominal_dz;
    for (int k = nk1 + nk2 + 2; k <= nk1 + nk2 + nk3 + 1; ++k) zf(k) = zf(k - 1)+dz_top;
  } else if (ic.stretch_z == 3) {
    zf(1) = 0.0_r;
    for (int k = 1; k <= nk; ++k) zf(k + 1) = 2.0_r*ic.levels[k - 1]-zf(k);
  } else if (ic.stretch_z == 4) {
    for (int k = 1; k <= nk + 1; ++k) zf(k) = ic.levels[k - 1];
  }
  if (ic.stretch_z >= 1) {
    zf(0) = -zf(2);
    zf(nk + 2) = zf(nk + 1)+(zf(nk + 1)-zf(nk));
    for (int k = 0; k <= nk + 1; ++k) {
      zh(k) = 0.5_r*(zf(k + 1)+zf(k));
      mh(k) = dz/(zf(k + 1)-zf(k));
    }
    zh(0) = -zh(1);
    zh(nk + 1) = zh(nk)+2.0_r*(zf(nk + 1)-zh(nk));
    for (int k = 1; k <= nk + 1; ++k) mf(k) = dz/(zh(k)-zh(k - 1));
    mf(0) = mf(1);
    mf(nk + 2) = mf(nk + 1);
  }
  for (int k = 1; k <= nk; ++k)
    if (!(zf(k + 1)-zf(k) >= smeps)) bad_grid("dz <= 0 at level " + std::to_string(k));
  for (int k = kb; k <= ke; ++k) rmh(k) = 1.0_r/mh(k);
  for (int k = kb; k <= ke + 1; ++k) rmf(k) = 1.0_r/mf(k);
  for (int k = 1; k <= nk + 1; ++k) {
    c2(k) = (zf(k)-zh(k - 1))/(zh(k)-zh(k - 1));
    c1(k) = 1.0_r-c2(k);
  }
  zh(0) = zf(1);             // param.F, at its end: the boundary-value convention of extrapbcs
  zh(nk + 1) = zf(nk + 1);
  col.write_back();
  g.set_extrapolation_weights();
}

void init_damping(const Config& c, Grid& g) {
  HostColumns col;
  const auto tauh = col(g.tauh), taus = col(g.taus), tauf = col(g.tauf);
  const auto zh = g.zh.to_host(), zf = g.zf.to_host();
  const int nk = g.b.nk;
  const Real maxz = zf(nk + 1), zd = c.zd;
  for (int k = g.b.kb; k <= g.b.ke; ++k) { tauh(k) = 0.0_r; taus(k) = 0.0_r; }
  for (int k = g.b.kb; k <= g.b.ke + 1; ++k) tauf(k) = 0.0_r;
  if (c.irdamp >= 1 && zd < maxz) {
    if (zd < 0.5_r*maxz) throw std::runtime_error("cm1k: Rayleigh damping (zd) would cover more than half the domain");
    for (int k = 1; k <= nk; ++k)
      if (zh(k) > zd) { tauh(k) = 0.5_r*(1.0_r-std::cos(phys::pi*(zh(k)-zd)/(maxz-zd))); taus(k) = tauh(k); }
    for (int k = 1; k <= nk + 1; ++k)
      if (zf(k) > zd) tauf(k) = 0.5_r*(1.0_r-std::cos(phys::pi*(zf(k)-zd)/(maxz-zd)));
  }
  col.write_back();
}

namespace {

// isnd = 16: input_sounding with theta_l and total water. Each level is adjusted
// to saturation, and the condensate goes to qc0. The wind is in the ground frame.
struct BaseColumns { Column pi0, th0, qv0, qc0, u0, v0; };

// Pressure, theta, vapour and cloud from theta_l and total water (at(z) returns the pair), level by level from the surface
template <typename At>
void balance_with_cloud(const At& at, Real p_sfc, Real thl_sfc, Real qt_sfc, const Constants& cst, const Column& zh, int nk, const BaseColumns& b) {
  const Real g = cst.g, cp = cst.cp, reps = cst.reps, xlv = cst.xlv;
  Real pilast = std::pow(p_sfc/phys::p00, cst.rovcp), zlast = 0.0_r;
  Real thvlast = thl_sfc*(1.0_r+qt_sfc*reps)/(1.0_r+qt_sfc);
  for (int k = 1; k <= nk; ++k) {
    const auto [thl, qt] = at(zh(k));
    Real th = thl, qv = qt, qc = 0.0_r, last = 0.0_r, thv = 0.0_r, pi = 0.0_r;
    for (int n = 0; std::abs(th-last) >= 0.0001_r;) {
      last = th;
      thv = th*(1.0_r+reps*qv)/(1.0_r+qv+qc);
      pi = pilast-g*(zh(k)-zlast)/(cp*0.5_r*(thvlast+thv));
      const Real t = th*pi, qvs = rslf(phys::p00*std::pow(pi, cst.cpdrd), t, cst.eps);
      if (qt < qvs) { qv = qt; qc = 0.0_r; th = thl; }
      else { qv = qvs; qc = qt-qvs; th = thl/(1.0_r-xlv*qc/(cp*t)); }
      th = last+0.3_r*(th-last);
      if (++n > 100) throw std::runtime_error("cm1k: the sounding has no balance between vapour and cloud water at " + std::to_string(int(zh(k))) + " m");
    }
    b.pi0(k) = pi; b.th0(k) = th; b.qv0(k) = qv; b.qc0(k) = qc;
    thvlast = thv; pilast = pi; zlast = zh(k);
  }
}

void sounding_to_grid(const InputSounding& s, const Constants& cst, const Column& zh, int nk, const BaseColumns& b) {
  if (s.z.back() < zh(nk))
    throw std::runtime_error("cm1k: input_sounding ends at " + std::to_string(int(s.z.back())) + " m, below the highest level of the grid");
  const auto level = [&](Real z, const std::vector<Real>& a) {
    std::size_t up = 1;
    while (s.z[up] < z) ++up;
    const Real frac = (z-s.z[up - 1])/(s.z[up]-s.z[up - 1]);
    return a[up - 1]+(a[up]-a[up - 1])*frac;
  };
  for (int k = 1; k <= nk; ++k) { b.u0(k) = level(zh(k), s.u); b.v0(k) = level(zh(k), s.v); }
  balance_with_cloud([&](Real z) { return std::pair<Real, Real>{level(z, s.thl), level(z, s.qt)}; }, s.p_sfc, s.thl[0], s.qt[0], cst, zh, nk, b);
}

// isnd = 15: DYCOMS-II RF01 (testcase 4; Stevens et al. 2005) and RF02 (testcase 5; Ackerman et al. 2009). A well-mixed
// layer under an inversion at z_inv; above: factor on the total water over it (ft_qt_fac). RF01's vapour above it is a specific humidity, the other values are mixing ratios (base.F).
void dycoms_to_grid(int testcase, Real above, const Constants& cst, const Column& zh, int nk, const BaseColumns& b) {
  const bool rf01 = testcase == 4;
  const Real thl_sfc = rf01 ? 289.0_r : 288.3_r, qt_sfc = rf01 ? 0.009_r : 0.00945_r, z_inv = rf01 ? 840.0_r : 795.0_r;
  balance_with_cloud([&](Real z) -> std::pair<Real, Real> {
    if (z <= z_inv) return {thl_sfc, qt_sfc};
    if (rf01) return {297.5_r+std::pow(z-z_inv, 1.0_r/3.0_r), above*(0.0015_r/(1.0_r-0.0015_r))};
    return {295.0_r+std::pow(z-z_inv, 1.0_r/3.0_r), above*0.001_r*( 5.0_r-3.0_r*(1.0_r-std::exp((z_inv-z)/500.0_r)) )};
  }, 101780.0_r, thl_sfc, qt_sfc, cst, zh, nk, b);
}

// isnd = 7: input_sounding with theta and vapour. Interpolates pressure, temperature and relative humidity
// too, and takes the vapour from them. Returns pi_sfc and thv_sfc; pi0 comes from th0 and qv0, below.
SoundingLevels vapour_sounding_to_grid(const InputSounding& s, const Constants& cst, const Column& zh, int nk, const BaseColumns& b) {
  if (s.z.back() < zh(nk))
    throw std::runtime_error("cm1k: input_sounding ends below the highest level of the grid, " + std::to_string(int(zh(nk))) + " m");
  const SoundingLevels l = SoundingLevels::of(s, cst);
  for (int k = 1; k <= nk; ++k) {
    std::size_t up = 1;
    while (s.z[up] < zh(k)) ++up;
    const Real frac = (zh(k)-s.z[up - 1])/(s.z[up]-s.z[up - 1]);
    auto at = [&](const std::vector<Real>& a) { return a[up - 1]+(a[up]-a[up - 1])*frac; };
    b.u0(k) = at(s.u);
    b.v0(k) = at(s.v);
    b.th0(k) = at(s.thl);
    b.qv0(k) = at(l.rh)*rslf(at(l.p), at(l.t), cst.eps);
  }
  return l;
}

} // namespace

void init_base_state(const InitConfig& ic, const Config& c, const Constants& cst, Grid& gr) {
  using namespace phys;
  HostColumns col;
  const auto pi0 = col(gr.pi0), th0 = col(gr.th0), rho0 = col(gr.rho0), prs0 = col(gr.prs0), thv0 = col(gr.thv0);
  const auto rth0 = col(gr.rth0), qv0 = col(gr.qv0), qc0 = col(gr.qc0), qi0 = col(gr.qi0);
  const auto rr0 = col(gr.rr0), rf0 = col(gr.rf0), rrf0 = col(gr.rrf0), u0 = col(gr.u0), v0 = col(gr.v0);
  const auto zh = gr.zh.to_host(), c1 = gr.c1.to_host(), c2 = gr.c2.to_host();
  const int kb = gr.b.kb, ke = gr.b.ke, nk = gr.b.nk;
  const Real g = cst.g, cp = cst.cp, rd = cst.rd, reps = cst.reps;
  const Real cgs1 = gr.cgs1, cgs2 = gr.cgs2, cgs3 = gr.cgs3, cgt1 = gr.cgt1, cgt2 = gr.cgt2, cgt3 = gr.cgt3;
  auto extrap = [=](const Column& s) {   // bc.F, extrapbcs
    s(0) = cgs1*s(1)+cgs2*s(2)+cgs3*s(3);
    s(nk + 1) = cgt1*s(nk)+cgt2*s(nk - 1)+cgt3*s(nk - 2);
  };

  // sounding
  for (int k = kb; k <= ke; ++k) { qc0(k) = 0.0_r; qi0(k) = 0.0_r; }
  const bool from_file = !c.sounding.empty();
  if (from_file && c.sounding.thetal_qt) sounding_to_grid(c.sounding, cst, zh, nk, {pi0, th0, qv0, qc0, u0, v0});
  else if (ic.isnd == 15) dycoms_to_grid(c.testcase, c.ft_qt_fac, cst, zh, nk, {pi0, th0, qv0, qc0, u0, v0});
  else {
  Real pi_sfc, thv_sfc;
  if (from_file) {
    const SoundingLevels l = vapour_sounding_to_grid(c.sounding, cst, zh, nk, {pi0, th0, qv0, qc0, u0, v0});
    pi_sfc = l.pi_sfc; thv_sfc = l.thv_sfc;
  } else {
  const Sounding s = sounding(ic.isnd);
  const int np = int(s.z.size());
  if (zh(nk) > s.z[np - 1])   // the Fortran would leave theta = 0 there
    throw std::runtime_error("cm1k: the sounding isnd = " + std::to_string(ic.isnd) + " ends at " + std::to_string(int(s.z[np - 1])) +
                             " m, below the highest level of the grid");
  pi_sfc = std::pow(s.prs_sfc*rp00, cst.rovcp);
  thv_sfc = s.th[0]*(1.0_r+reps*s.qv[0])/(1.0_r+s.qv[0]);
  for (int k = 1; k <= nk; ++k) {
    int n = 1;
    while (zh(k) > s.z[n]) ++n;
    th0(k) = s.th[n - 1]+(s.th[n]-s.th[n - 1])*(zh(k)-s.z[n - 1])/(s.z[n]-s.z[n - 1]);
    const Real sh = s.qv[n - 1]+(s.qv[n]-s.qv[n - 1])*(zh(k)-s.z[n - 1])/(s.z[n]-s.z[n - 1]);
    qv0(k) = sh/(1.0_r-sh);   // specific humidity to mixing ratio
  }
  }
  for (int k = 1; k <= nk; ++k) thv0(k) = th0(k)*(1.0_r+reps*qv0(k))/(1.0_r+qv0(k));
  pi0(1) = pi_sfc-g*zh(1)/(cp*0.5_r*(thv_sfc+thv0(1)));
  for (int k = 2; k <= nk; ++k) pi0(k) = pi0(k - 1)-g*(zh(k)-zh(k - 1))/(cp*0.5_r*(thv0(k)+thv0(k - 1)));
  }
  extrap(pi0); extrap(th0); extrap(qv0); extrap(qc0);

  // pressure, density, virtual potential temperature
  for (int k = kb; k <= ke; ++k) {
    prs0(k) = p00*std::pow(pi0(k), cst.cpdrd);
    rho0(k) = prs0(k)/(rd*th0(k)*pi0(k)*(1.0_r+qv0(k)*reps));
    thv0(k) = (th0(k)+0.0_r)*(1.0_r+reps*std::max(0.0_r, qv0(k)))/(1.0_r+std::max(0.0_r, qv0(k))+std::max(0.0_r, qc0(k)+qi0(k)));
  }
  extrap(rho0);
  for (int k = kb; k <= ke; ++k) rr0(k) = 1.0_r/rho0(k);
  for (int k = 2; k <= nk; ++k) rf0(k) = c1(k)*rho0(k - 1)+c2(k)*rho0(k);
  rf0(1) = cgs1*rho0(1)+cgs2*rho0(2)+cgs3*rho0(3);
  rf0(0) = rf0(1);
  rf0(nk + 1) = cgt1*rho0(nk)+cgt2*rho0(nk - 1)+cgt3*rho0(nk - 2);
  for (int k = kb; k <= ke; ++k) { rrf0(k) = 1.0_r/rf0(k); rth0(k) = 1.0_r/th0(k); }

  // wind
  if (ic.iwnd == 6 || ic.iwnd == 10) {   // DYCOMS-II RF01, RF02
    for (int k = 1; !from_file && k <= nk; ++k) {
      u0(k) = ic.iwnd == 6 ? 7.0_r : 3.0_r+4.3_r*zh(k)/1000.0_r;
      v0(k) = ic.iwnd == 6 ? -5.5_r : -9.0_r+5.6_r*zh(k)/1000.0_r;
    }
  } else if (!from_file) {   // linear shear of u between udep1 and udep2, constant v
  Real udep1, udep2, uconst1, uconst2, vconst;
  if (ic.iwnd == 9) { udep1 = 700.0_r; udep2 = 3000.0_r; uconst1 = -8.75_r; uconst2 = -4.61_r; vconst = 0.0_r; }
  else if (ic.iwnd == 11) { udep1 = 0.0_r; udep2 = 4000.0_r; uconst1 = -9.9_r; uconst2 = -1.9_r; vconst = -3.8_r; }
  else unported("iwnd = " + std::to_string(ic.iwnd));
  for (int k = 1; k <= nk; ++k) {
    const Real zu = zh(k);
    if (zu <= udep1) u0(k) = uconst1;
    else if (zu < udep2) u0(k) = (uconst2-uconst1)*(zu-udep1)/(udep2-udep1)+uconst1;
    else u0(k) = uconst2;
    v0(k) = vconst;
  }
  }
  for (int k = 1; k <= nk; ++k) {   // frame moving at (umove, vmove)
    u0(k) = u0(k)-c.umove;
    v0(k) = v0(k)-c.vmove;
  }
  extrap(u0); extrap(v0);
  col.write_back();
}

void init_forcing(const Config& c, const Constants& cst, const Grid& g, Forcing& f) {
  HostColumns col;
  const auto wprof = col(f.wprof), ufrc = col(f.ufrc), vfrc = col(f.vfrc), thfrc = col(f.thfrc), qvfrc = col(f.qvfrc);
  const auto ug = col(f.ug), vg = col(f.vg);
  const auto zh = g.zh.to_host(), zf = g.zf.to_host(), u0 = g.u0.to_host(), v0 = g.v0.to_host();
  const int kb = g.b.kb, ke = g.b.ke, nk = g.b.nk;
  for (int k = kb; k <= ke; ++k) {
    wprof(k) = 0.0_r; ufrc(k) = 0.0_r; vfrc(k) = 0.0_r; thfrc(k) = 0.0_r; qvfrc(k) = 0.0_r;
    ug(k) = 0.0_r; vg(k) = 0.0_r;
  }
  if (c.testcase == 3) {   // BOMEX (Siebesma et al 2003)
    const Real wmin = -0.0065_r, radsfc = -2.0_r/(3600.0_r*24.0_r), qvsfc = -1.2e-8_r;
    for (int k = 1; k <= nk; ++k) {
      Real z1 = 1500.0_r, z2 = 2100.0_r;
      if (zf(k) <= z1) wprof(k) = 0.0_r+(wmin-0.0_r)*(zf(k)-0.0_r)/(z1-0.0_r);
      else if (zf(k) <= z2) wprof(k) = wmin+(0.0_r-wmin)*(zf(k)-z1)/(z2-z1);
      // radiative cooling
      if (c.fix_bomex_cooling) z2 = 3000.0_r;
      if (zh(k) <= z1) thfrc(k) = radsfc;
      else if (zh(k) <= z2) thfrc(k) = radsfc+(0.0_r-radsfc)*(zh(k)-z1)/(z2-z1);
      // moisture advection
      z1 = 300.0_r; z2 = 500.0_r;
      if (zh(k) <= z1) qvfrc(k) = -1.2e-8_r;
      else if (zh(k) <= z2) qvfrc(k) = qvsfc+(0.0_r-qvsfc)*(zh(k)-z1)/(z2-z1);
      ug(k) = -10.0_r+0.0018_r*zh(k);
    }
  } else if (c.testcase == 4 || c.testcase == 5) {   // DYCOMS-II: a uniform divergence
    for (int k = 2; k <= nk; ++k) wprof(k) = -3.75e-6_r*zf(k);
  } else if (c.testcase == 7) {   // RICO (VanZanten et al 2011)
    const Real wmin = -0.005_r, zw = 2260.0_r, thsfc = -2.5_r/(3600.0_r*24.0_r);
    const Real qv1 = -1.0_r/1000.0_r/(3600.0_r*24.0_r), qv2 = 0.3456_r/1000.0_r/(3600.0_r*24.0_r), zq = 2980.0_r;
    for (int k = 1; k <= nk; ++k) {
      wprof(k) = zf(k) <= zw ? 0.0_r+(wmin-0.0_r)*(zf(k)-0.0_r)/(zw-0.0_r) : wmin;
      thfrc(k) = thsfc;
      qvfrc(k) = zh(k) <= zq ? qv1+(qv2-qv1)*(zh(k)-0.0_r)/(zq-0.0_r) : qv2;
      // the initial wind, in the ground frame
      ug(k) = u0(k)+c.umove;
      vg(k) = v0(k)+c.vmove;
    }
  } else if (c.testcase == 16) {   // Sandu and Stevens (2011); subsidence of Bretherton and Blossey (2014) at t = 0
    const auto prs0 = g.prs0.to_host(), rf0 = g.rf0.to_host(), c1 = g.c1.to_host(), c2 = g.c2.to_host();
    for (int k = 2; k <= nk; ++k) {
      const Real p = c1(k)*prs0(k - 1)+c2(k)*prs0(k);
      wprof(k) = std::min(1.84e-6_r*(c.sounding.p_sfc-p), 0.0180_r);    // Pa/s
      wprof(k) = wprof(k)/(-rf0(k)*cst.g);
    }
  } else if (c.testcase != 0 && c.testcase != 17 && c.testcase != 20) {   // these: the initial wind and nothing else, or lsforce_tv.dat (driver/cm1k_time_varying.hpp)
    unported("forcing of testcase = " + std::to_string(c.testcase));
  }
  for (int k = kb; k <= ke; ++k) { ug(k) = ug(k)-c.umove; vg(k) = vg(k)-c.vmove; }
  if (c.testcase >= 16) for (int k = 1; k <= nk; ++k) { ug(k) = u0(k); vg(k) = v0(k); }   // the initial wind
  if (c.testcase == 17) { ug(kb) = ug(1); vg(kb) = vg(1); ug(ke) = ug(nk); vg(ke) = vg(nk); }
  wprof(1) = 0.0_r;
  wprof(nk + 1) = 0.0_r;
  col.write_back();
}

void diagnose_density(const Constants& cst, const Grid& g, const State& s, int nqv) {
  const auto pi0 = g.pi0, th0 = g.th0;
  const auto th = s.tha, ppi = s.ppi, prs = s.prs, rho = s.rho;
  const FArray3 qv = species(s.qa, nqv);
  const Real rd = cst.rd, rv = cst.rv, cpdrd = cst.cpdrd;
  Kokkos::parallel_for("init_rho", box3(1, g.b.ni, 1, g.b.nj, 1, g.b.nk), KOKKOS_LAMBDA(int i, int j, int k) {
    using namespace phys;
    prs(i, j, k) = p00*pow_pos(pi0(k)+ppi(i, j, k), cpdrd);
    rho(i, j, k) = prs(i, j, k)/( (th0(k)+th(i, j, k))*(pi0(k)+ppi(i, j, k))*(rd+Kokkos::max(0.0_r, qv(i, j, k))*rv) );
  });
}

void init_fields(const InitConfig& ic, const Config& c, const Constants& cst, const Decomp& d, const Grid& g, State& s) {
  const auto& b = g.b;
  const int ni = b.ni, nj = b.nj, nk = b.nk;
  const auto zh = g.zh.to_host(), zf = g.zf.to_host();

  // theta perturbation and qv on the host: cos() and the random sequence then
  // give the same bits in CPU and GPU runs
  auto host = [](const FArray3& a) {
    return FArray<3, HostSpace>(Kokkos::create_mirror_view(a.view()), {a.lb(0), a.lb(1), a.lb(2)});
  };
  const FArray3 qv = species(s.qa, c.nqv);
  const auto tha = host(s.tha);
  const auto qa = FArray<3, HostSpace>("qv_init", {qv.lb(0), qv.lb(1), qv.lb(2)}, {qv.ub(0), qv.ub(1), qv.ub(2)});
  Kokkos::deep_copy(tha.view(), 0.0_r);
  {
    const auto qv0 = g.qv0.to_host();
    for (int k = b.kb; k <= b.ke; ++k)
      for (int j = b.jb; j <= b.je; ++j)
        for (int i = b.ib; i <= b.ie; ++i) qa(i, j, k) = qv0(k);
  }

  if (ic.iinit == 1) {   // warm bubble
    auto face = [&](int i, Real dx, int n) {   // param.F, xfdp and yfdp
      return ic.iorigin == 1 ? double(dx)*(i - 1) : double(dx)*(i - 1)-0.5*double(dx)*n;
    };
    auto centre = [&](Real dx, int n) {
      const Real lo = Real(face(1, dx, n)), hi = Real(face(n + 1, dx, n));
      return lo+0.5_r*(hi-lo);
    };
    const Real ric = centre(g.dx, d.nx), rjc = centre(g.dy, d.ny);
    const Real zc = 1400.0_r, bhrad = 10000.0_r, bvrad = 1400.0_r, bptpert = 1.0_r;
    auto sq = [](Real x) { return x*x; };
    for (int k = 1; k <= nk; ++k)
      for (int j = 1; j <= nj; ++j) {
        const int jg = j + d.myj1 - 1;
        const Real yh = Real(0.5*(face(jg + 1, g.dy, d.ny)+face(jg, g.dy, d.ny)));
        for (int i = 1; i <= ni; ++i) {
          const int ig = i + d.myi1 - 1;
          const Real xh = Real(0.5*(face(ig + 1, g.dx, d.nx)+face(ig, g.dx, d.nx)));
          const Real beta = std::sqrt(sq((xh-ric)/bhrad)+sq((yh-rjc)/bhrad)+sq((zh(k)-zc)/bvrad));
          tha(i, j, k) = beta < 1.0_r ? bptpert*sq(std::cos(0.5_r*phys::pi*beta)) : 0.0_r;
        }
      }
  }

  if (ic.irandp == 1) {
    // init3d.F draws `draws` numbers for every point (ii,jj) = 0:nx+1, 0:ny+1 (testcase 0: to nx+2, ny+2)
    // of the whole domain on each level up to `ztop`, i fastest
    const bool plain = c.testcase == 0, pair = c.testcase == 3 || c.testcase == 17 || c.testcase == 20;      // BOMEX, MAGPIE and LBA: vapour too
    const Real ztop = ic.pert_ztop >= 0 ? ic.pert_ztop : plain ? zh(nk) : c.testcase == 3 ? 1600.0_r : 1000.0_r;   // 17 has no default: from_namelist
    const Real amplitude = ic.pert_th_amp >= 0 ? ic.pert_th_amp : plain ? 0.25_r : 0.10_r, qamplitude = ic.pert_qv_amp >= 0 ? ic.pert_qv_amp : c.testcase == 20 ? 0.1_r : pair ? 0.025_r : 0.0_r;
    const bool two = pair || qamplitude > 0.0_r;
    const std::uint64_t draws = two || plain ? 2 : 1, edge = plain ? 3 : 2;
    const std::uint64_t row = (std::uint64_t(d.nx) + edge) * draws;
    FortranRandom rng(ic.member);
    rng.skip(std::uint64_t(d.myj1) * row + std::uint64_t(d.myi1) * draws);
    const FortranRandom::Jump next_row(row - std::uint64_t(ni) * draws);
    const FortranRandom::Jump next_level((std::uint64_t(d.ny) + edge - std::uint64_t(nj)) * row);
    for (int k = 1; k <= nk; ++k) {
      if (!(zh(k) <= ztop)) continue;
      for (int j = 1; j <= nj; ++j) {
        for (int i = 1; i <= ni; ++i) {
          const Real rand = rng.next();
          tha(i, j, k) = tha(i, j, k)+amplitude*(2.0_r*rand-1.0_r);
          if (two) {
            const Real rand2 = rng.next();
            qa(i, j, k) = qa(i, j, k)+0.001_r*qamplitude*(2.0_r*rand2-1.0_r);
          } else if (plain) {
            rng.next();   // the second number is not used
          }
        }
        rng.skip(next_row);
      }
      rng.skip(next_level);
    }
  }

  Kokkos::deep_copy(s.qa.view(), 0.0_r);
  Kokkos::deep_copy(s.tha.view(), tha.view());
  Kokkos::deep_copy(s.prs.view(), qa.view());   // through prs (set below): qv is a slice of qa
  Kokkos::deep_copy(qv.view(), s.prs.view());
  // the cloud of the sounding (qc0 is zero for the others); cm1-ucla before f18f4d5 left it out
  if ((c.fix_cloud_start || ic.isnd == 15) && c.nqc > 0) {
    const auto qc = species(s.qa, c.nqc);
    const auto qc0 = g.qc0;
    Kokkos::parallel_for("initial cloud", box3(b.ib, b.ie, b.jb, b.je, b.kb, b.ke), KOKKOS_LAMBDA(int i, int j, int k) { qc(i, j, k) = qc0(k); });
  }

  const auto u0 = g.u0, v0 = g.v0, zfd = g.zf;
  const auto ua = s.ua, va = s.va, ppi = s.ppi, ppx = s.ppx;
  Kokkos::parallel_for("init_wind", box3(b.ib, b.ie + 1, b.jb, b.je + 1, b.kb, b.ke), KOKKOS_LAMBDA(int i, int j, int k) {
    if (j <= ua.ub(1)) ua(i, j, k) = u0(k);
    if (i <= va.ub(0)) va(i, j, k) = v0(k);
  });
  s.wa.fill(0.0_r);
  ppi.fill(0.0_r);
  ppx.fill(0.0_r);
  diagnose_density(cst, g, s, c.nqv);

  if (c.use_tke()) {
    const auto tkea = s.tkea;
    tkea.fill(0.0_r);
    if (c.testcase == 3 || c.testcase == 17)
      Kokkos::parallel_for("init_tke", box3(b.ib, b.ie, b.jb, b.je, 1, nk + 1), KOKKOS_LAMBDA(int i, int j, int k) {
        // getset: zero at the top, and at the surface the value of the level above
        tkea(i, j, k) = k == nk + 1 ? 0.0_r : Kokkos::max(0.0_r, 1.0_r-zfd(Kokkos::max(k, 2))/3000.0_r);
      });
    if (c.testcase == 4 || c.testcase == 5)
      Kokkos::parallel_for("init_tke", box3(b.ib, b.ie, b.jb, b.je, 1, nk + 1), KOKKOS_LAMBDA(int i, int j, int k) { tkea(i, j, k) = k == nk + 1 ? 0.0_r : 1.0_r; });
  }
  if (c.ptype >= 1) for (const auto& a : {s.qpten, s.qtten, s.qvten, s.qcten}) a.fill(0.0_r);
}

int saturated_levels(const Constants& k, const Grid& g) {
  const auto prs0 = g.prs0.to_host(), th0 = g.th0.to_host(), pi0 = g.pi0.to_host(), qv0 = g.qv0.to_host();
  int n = 0;
  for (int l = 1; l <= g.b.nk; ++l) n += qv0(l)/rslf(prs0(l), th0(l)*pi0(l), k.eps) > 0.999_r;
  return n;
}

void build_case(Model& m, const InitConfig& ic) {
  Grid g = m.grid();   // the copies share the model's arrays
  Forcing f = m.forcing();
  State s = m.state();
  init_vertical_grid(ic, g);
  init_damping(m.config(), g);
  init_base_state(ic, m.config(), m.constants(), g);
  init_forcing(m.config(), m.constants(), g, f);
  init_fields(ic, m.config(), m.constants(), m.decomp(), g, s);
}

void initialize_case(Model& m, const InitConfig& ic) {
  build_case(m, ic);
  m.start();
}

} // namespace cm1k
