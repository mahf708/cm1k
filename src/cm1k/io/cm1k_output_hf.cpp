// The slabs and planes of cm1out_hf_NNNNNN.nc (hifrq.F): levels, rows and columns from the hf_slab_z_* and
// hf_vslab_* settings, and the cloud-base height that the cold-pool maps use (misclibs.F).

#include "io/cm1k_output_impl.hpp"
#include "dynamics/cm1k_numdiss.hpp"
#include "share/cm1k_libm.hpp"
#include "share/cm1k_saturation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace cm1k {

namespace {

// index (from 1) of the value nearest to x; a tie goes to the higher one
template <typename At> int nearest(int n, const At& at, Real x) {
  Real least = std::numeric_limits<Real>::max();
  int best = 1;
  for (int k = n; k >= 1; --k) if (const Real d = std::fabs(at(k) - x); d < least) { least = d; best = k; }
  return best;
}

} // namespace

void Output::choose_slabs() {
  Model& m = m_m;
  const Config& c = m.config();
  if (!(c.hifrqfrq > 0)) return;
  const int nk = c.nz;
  const auto zh = m.grid().zh.to_host(), zf = m.grid().zf.to_host();
  auto missing = [&](const std::string& n) { m_missing.push_back(n); };

  // planes: a position outside the domain, or one whose row or column is taken, is left out
  const bool centred = m_nl.geti("iorigin", 2) == 2;
  auto positions = [&](const char* key, Real h, int n) {
    std::vector<int> at;
    const Real west = centred ? -0.5_r*h*Real(n) : 0.0_r;
    for (const Real x : m_nl.getrs(key)) {
      if (x <= -1.0e29_r) continue;                                   // CM1's "not used"
      const int i = nearest(n, [&](int k) { return west+(Real(k)-0.5_r)*h; }, x);
      if (x < west || x > west+Real(n)*h || std::count(at.begin(), at.end(), i)) missing(std::string("a plane of ") + key);
      else at.push_back(i);
    }
    return at;
  };
  const auto rows = positions("hf_vslab_xz_y", c.dy, c.ny);
  m_columns = positions("hf_vslab_yz_x", c.dx, c.nx);
  for (const int j : rows) if (j > m_band.j0 && j <= m_band.j0 + m_band.ny) m_rows.push_back(j);
  m_nxz = int(rows.size());
  Real top = m_nl.getr("hf_vslab_ztop", -1.0_r);
  if (top < 0.0_r) top = c.irdamp >= 1 ? c.zd : zf(nk + 1);
  m_nkv = 1;
  for (int k = 2; k <= nk; ++k) if (zh(k) <= top) m_nkv = k;

  auto levels_of = [&](const std::string& key) {
    std::vector<int> lev;
    Real last = -1;
    for (const Real z : m_nl.getrs(key)) {
      if (z < 0.0_r) break;
      if (z <= last) throw std::runtime_error("cm1k: the heights of " + key + " must increase");
      last = z;
      const int k = nearest(nk, zh, z);
      if (z >= zf(nk + 1) || (!lev.empty() && k <= lev.back())) missing("a level of " + key);
      else lev.push_back(k);
    }
    return lev;
  };
  // tag: of the namelist; name, plane: of the variables
  auto field = [&](const std::string& tag, const std::string& name, const std::string& plane, const std::string& longname, const char* units, auto f) {
    if (const auto lev = levels_of("hf_slab_z_" + tag); !lev.empty())
      m_slabs.push_back({name, longname, units, Var::Slab, [=, this](NcFile& nc, int v) { m_w.put_levels(nc, v, 0, f, lev); }, "", "", lev});
    if (m_nl.geti("hf_vslab_" + tag, 0) < 1) return;
    if (m_nxz > 0)
      m_slabs.push_back({plane + "_xz", longname + ", x-z planes", units, Var::XZ, [=, this](NcFile& nc, int v) { m_w.put_xz(nc, v, 0, f, m_rows, m_nkv); }, "", ""});
    if (!m_columns.empty())
      m_slabs.push_back({plane + "_yz", longname + ", y-z planes", units, Var::YZ, [=, this](NcFile& nc, int v) { m_w.put_yz(nc, v, 0, f, m_columns, m_nkv); }, "", ""});
  };
  auto absent = [&](const std::string& tag) { if (!levels_of("hf_slab_z_" + tag).empty() || m_nl.geti("hf_vslab_" + tag, 0) >= 1) missing("hf slabs of " + tag); };

  const auto& st = m.state();
  const auto& reg = m.fields();
  const auto tha = st.tha, ppi = st.ppi, prs = st.prs, ua = st.ua, va = st.va, wa = st.wa;
  const auto th0 = m.grid().th0, pi0 = m.grid().pi0;
  field("th", "th", "th", "potential temperature", "K", KOKKOS_LAMBDA(int i, int j, int k) { return th0(k)+tha(i, j, k); });
  field("prs", "prs", "prs", "pressure", "Pa", KOKKOS_LAMBDA(int i, int j, int k) { return prs(i, j, k); });
  field("u", "u_xh", "u", "u interpolated to scalar points (grid-relative)", "m/s", KOKKOS_LAMBDA(int i, int j, int k) { return 0.5_r*(ua(i, j, k)+ua(i + 1, j, k)); });
  field("v", "v_yh", "v", "v interpolated to scalar points (grid-relative)", "m/s", KOKKOS_LAMBDA(int i, int j, int k) { return 0.5_r*(va(i, j, k)+va(i, j + 1, k)); });
  field("w", "w_zh", "w", "w interpolated to scalar points", "m/s", KOKKOS_LAMBDA(int i, int j, int k) { return 0.5_r*(wa(i, j, k)+wa(i, j, k + 1)); });
  if (m_nl.geti("imoist", 1) == 1 && c.nqv > 0) {
    const auto qv = species(st.qa, c.nqv);
    const Real eps = m.constants().eps;
    const auto x = DensityTheta::of(m);
    field("qv", "qv", "qv", "water vapor mixing ratio", "kg/kg", KOKKOS_LAMBDA(int i, int j, int k) { return qv(i, j, k); });
    field("rh", "RH", "RH", "relative humidity wrt liquid (fraction, not %)", "nondimensional", KOKKOS_LAMBDA(int i, int j, int k) {
      return qv(i, j, k)/rslf(prs(i, j, k), (th0(k)+tha(i, j, k))*(pi0(k)+ppi(i, j, k)), eps);
    });
    if (c.nqc > 0) {
      const auto qc = species(st.qa, c.nqc);
      field("qc", "qc", "qc", "cloud water mixing ratio", "kg/kg", KOKKOS_LAMBDA(int i, int j, int k) { return qc(i, j, k); });
    } else absent("qc");
    field("thv", "thv", "thv", "density potential temperature: theta*(1+repsm1*qv-ql-qice)", "K", KOKKOS_LAMBDA(int i, int j, int k) { return x.thv(i, j, k); });
    field("thl", "thl", "thl", "liquid-water potential temperature (simple definition)", "K", KOKKOS_LAMBDA(int i, int j, int k) { return x.thl(i, j, k); });
    field("qt", "qt", "qt", "total water mixing ratio (vapor + all liquid + all ice)", "kg/kg", KOKKOS_LAMBDA(int i, int j, int k) { return x.qt(i, j, k); });
    int nqr = 0;
    for (int n = 1; n <= c.numq; ++n) if (c.qname[size_t(n - 1)] == "qr") nqr = n;
    if (nqr > 0) {
      const auto qr = species(st.qa, nqr);
      field("qr", "qr", "qr", "rain water mixing ratio", "kg/kg", KOKKOS_LAMBDA(int i, int j, int k) { return qr(i, j, k); });
    } else absent("qr");
  } else for (const char* t : {"qv", "rh", "qc", "thv", "thl", "qt", "qr"}) absent(t);
  if (const auto it = reg.f3.find("tkea"); it != reg.f3.end() && it->second.a.ub(2) >= nk + 1) {
    const auto e = it->second.a;
    field("tke", "tke_sgs", "tke_sgs", "subgrid turbulence kinetic energy, averaged to scalar points", "m^2/s^2",
          KOKKOS_LAMBDA(int i, int j, int k) { return 0.5_r*(e(i, j, k)+e(i, j, k + 1)); });
  } else absent("tke");
  for (const int n : {int(OpticalTurbulence::Ct2), int(OpticalTurbulence::Cq2), int(OpticalTurbulence::Ctq)}) {      // cm1k's own
    const auto& x = OpticalTurbulence::names[n];
    if (!m.numdiss()) { absent(x.name); continue; }
    const auto o = m.numdiss()->optical(m);
    field(x.name, x.name, x.name, x.long_name, x.units, KOKKOS_LAMBDA(int i, int j, int k) { return o(i, j, k, n); });
  }
  absent("dbz");
}

// zref_cp = 0.8 x the height of the domain's cloud base: the lowest level with cloud (qc >= 1e-5 kg/kg) at one point in
// 500, else the level where air with the mean properties of the lowest level saturates, else the first one above 100 m.
double Output::cold_pool_height() {
  Model& m = m_m;
  const Config& c = m.config();
  const auto& st = m.state();
  const int nk = c.nz;
  const auto qc = species(st.qa, c.nqc), qv = species(st.qa, c.nqv);
  const auto prs = st.prs, tha = st.tha;
  const auto th0 = m.grid().th0;
  const auto zh = m.grid().zh.to_host();
  const double points = double(c.nx)*c.ny;
  const auto s = level_sums<4>(m.decomp(), 1, nk, KOKKOS_LAMBDA(int i, int j, int k, double* t) {
    t[0] += qc(i, j, k) >= 1.0e-5_r ? 1.0 : 0.0; t[1] += prs(i, j, k); t[2] += th0(k)+tha(i, j, k); t[3] += qv(i, j, k);
  });
  for (int k = 1; k <= nk; ++k) if (s[size_t(k - 1)].v[0]*500 >= points) return 0.8_r*zh(k);
  const Constants p = m.constants();
  const double th = s[0].v[2]/points, q = s[0].v[3]/points;
  if (th > 0 && q > 0 && std::isfinite(th) && std::isfinite(q))
    for (int k = 1; k <= nk; ++k) {
      const double pm = s[size_t(k - 1)].v[1]/points;
      if (q >= double(rslf(Real(pm), Real(th*std::pow(pm/double(phys::p00), double(p.rovcp))), p.eps))) return 0.8_r*zh(k);
    }
  for (int k = 1; k <= nk; ++k) if (zh(k) >= 100.0_r) return 0.8_r*zh(k);
  return 0.8_r*zh(nk);
}

} // namespace cm1k
