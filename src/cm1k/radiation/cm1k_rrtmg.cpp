#include "radiation/cm1k_rrtmg.hpp"

#include <algorithm>
#include <cstdio>
#include <limits>
#include <type_traits>
#include <cmath>
#include <stdexcept>

namespace cm1k::rrtmg {

namespace {

// Effective radius of ice crystals [micron] at 180, 181, ... K
constexpr Real kRetab[95] = {
  5.92779_r, 6.26422_r, 6.61973_r, 6.99539_r, 7.39234_r, 7.81177_r, 8.25496_r, 8.72323_r, 9.21800_r, 9.74075_r,
  10.2930_r, 10.8765_r, 11.4929_r, 12.1440_r, 12.8317_r, 13.5581_r, 14.2319_r, 15.0351_r, 15.8799_r, 16.7674_r,
  17.6986_r, 18.6744_r, 19.6955_r, 20.7623_r, 21.8757_r, 23.0364_r, 24.2452_r, 25.5034_r, 26.8125_r, 27.7895_r,
  28.6450_r, 29.4167_r, 30.1088_r, 30.7306_r, 31.2943_r, 31.8151_r, 32.3077_r, 32.7870_r, 33.2657_r, 33.7540_r,
  34.2601_r, 34.7892_r, 35.3442_r, 35.9255_r, 36.5316_r, 37.1602_r, 37.8078_r, 38.4720_r, 39.1508_r, 39.8442_r,
  40.5552_r, 41.2912_r, 42.0635_r, 42.8876_r, 43.7863_r, 44.7853_r, 45.9170_r, 47.2165_r, 48.7221_r, 50.4710_r,
  52.4980_r, 54.8315_r, 57.4898_r, 60.4785_r, 63.7898_r, 65.5604_r, 71.2885_r, 75.4113_r, 79.7368_r, 84.2351_r,
  88.8833_r, 93.6658_r, 98.5739_r, 103.603_r, 108.752_r, 114.025_r, 119.424_r, 124.954_r, 130.630_r, 136.457_r,
  142.446_r, 148.608_r, 154.956_r, 161.503_r, 168.262_r, 175.248_r, 182.473_r, 189.952_r, 197.699_r, 205.728_r,
  214.055_r, 222.694_r, 231.661_r, 240.971_r, 250.639_r};
// A mean atmosphere: pressure [hPa], temperature [K] (PPROF, TPROF) and water
// vapour [g/kg] (QPROF)
constexpr Real kPprof[60] = {
  1000.00_r, 855.47_r, 731.82_r, 626.05_r, 535.57_r, 458.16_r, 391.94_r, 335.29_r, 286.83_r, 245.38_r,
  209.91_r, 179.57_r, 153.62_r, 131.41_r, 112.42_r, 96.17_r, 82.27_r, 70.38_r, 60.21_r, 51.51_r, 44.06_r,
  37.69_r, 32.25_r, 27.59_r, 23.60_r, 20.19_r, 17.27_r, 14.77_r, 12.64_r, 10.81_r, 9.25_r, 7.91_r, 6.77_r,
  5.79_r, 4.95_r, 4.24_r, 3.63_r, 3.10_r, 2.65_r, 2.27_r, 1.94_r, 1.66_r, 1.42_r, 1.22_r, 1.04_r, 0.89_r,
  0.76_r, 0.65_r, 0.56_r, 0.48_r, 0.41_r, 0.35_r, 0.30_r, 0.26_r, 0.22_r, 0.19_r, 0.16_r, 0.14_r, 0.12_r, 0.10_r};
constexpr Real kTprof[60] = {
  286.96_r, 281.07_r, 275.16_r, 268.11_r, 260.56_r, 253.02_r, 245.62_r, 238.41_r, 231.57_r, 225.91_r, 221.72_r,
  217.79_r, 215.06_r, 212.74_r, 210.25_r, 210.16_r, 210.69_r, 212.14_r, 213.74_r, 215.37_r, 216.82_r, 217.94_r,
  219.03_r, 220.18_r, 221.37_r, 222.64_r, 224.16_r, 225.88_r, 227.63_r, 229.51_r, 231.50_r, 233.73_r, 236.18_r,
  238.78_r, 241.60_r, 244.44_r, 247.35_r, 250.33_r, 253.32_r, 256.30_r, 259.22_r, 262.12_r, 264.80_r, 266.50_r,
  267.59_r, 268.44_r, 268.69_r, 267.76_r, 266.13_r, 263.96_r, 261.54_r, 258.93_r, 256.15_r, 253.23_r, 249.89_r,
  246.67_r, 243.48_r, 240.25_r, 236.66_r, 233.86_r};
constexpr Real kQprof[60] = {
  9.809e+00_r, 6.644e+00_r, 3.863e+00_r, 2.011e+00_r, 1.189e+00_r, 7.006e-01_r, 3.944e-01_r, 2.129e-01_r,
  1.095e-01_r, 4.187e-02_r, 1.391e-02_r, 4.827e-03_r, 3.249e-03_r, 2.480e-03_r, 2.266e-03_r, 2.204e-03_r,
  2.165e-03_r, 2.159e-03_r, 2.179e-03_r, 2.225e-03_r, 2.286e-03_r, 2.377e-03_r, 2.456e-03_r, 2.547e-03_r,
  2.597e-03_r, 2.651e-03_r, 2.707e-03_r, 2.766e-03_r, 2.822e-03_r, 2.866e-03_r, 2.908e-03_r, 2.945e-03_r,
  2.981e-03_r, 3.015e-03_r, 3.047e-03_r, 3.083e-03_r, 3.121e-03_r, 3.166e-03_r, 3.218e-03_r, 3.268e-03_r,
  3.309e-03_r, 3.341e-03_r, 3.364e-03_r, 3.384e-03_r, 3.395e-03_r, 3.398e-03_r, 3.386e-03_r, 3.371e-03_r,
  3.358e-03_r, 3.337e-03_r, 3.308e-03_r, 3.278e-03_r, 3.242e-03_r, 3.202e-03_r, 3.131e-03_r, 3.059e-03_r,
  2.971e-03_r, 2.903e-03_r, 2.816e-03_r, 2.703e-03_r};
// O3DATA: ozone mass mixing ratio at 31 pressures [hPa] in summer and in winter
constexpr Real kO3sum[31] = {
  5.297e-8_r, 5.852e-8_r, 6.579e-8_r, 7.505e-8_r, 8.577e-8_r, 9.895e-8_r, 1.175e-7_r, 1.399e-7_r, 1.677e-7_r,
  2.003e-7_r, 2.571e-7_r, 3.325e-7_r, 4.438e-7_r, 6.255e-7_r, 8.168e-7_r, 1.036e-6_r, 1.366e-6_r, 1.855e-6_r,
  2.514e-6_r, 3.240e-6_r, 4.033e-6_r, 4.854e-6_r, 5.517e-6_r, 6.089e-6_r, 6.689e-6_r, 1.106e-5_r, 1.462e-5_r,
  1.321e-5_r, 9.856e-6_r, 5.960e-6_r, 5.960e-6_r};
constexpr Real kPpsum[31] = {
  955.890_r, 850.532_r, 754.599_r, 667.742_r, 589.841_r, 519.421_r, 455.480_r, 398.085_r, 347.171_r, 301.735_r,
  261.310_r, 225.360_r, 193.419_r, 165.490_r, 141.032_r, 120.125_r, 102.689_r, 87.829_r, 75.123_r, 64.306_r,
  55.086_r, 47.209_r, 40.535_r, 34.795_r, 29.865_r, 19.122_r, 9.277_r, 4.660_r, 2.421_r, 1.294_r, 0.647_r};
constexpr Real kO3win[31] = {
  4.629e-8_r, 4.686e-8_r, 5.017e-8_r, 5.613e-8_r, 6.871e-8_r, 8.751e-8_r, 1.138e-7_r, 1.516e-7_r, 2.161e-7_r,
  3.264e-7_r, 4.968e-7_r, 7.338e-7_r, 1.017e-6_r, 1.308e-6_r, 1.625e-6_r, 2.011e-6_r, 2.516e-6_r, 3.130e-6_r,
  3.840e-6_r, 4.703e-6_r, 5.486e-6_r, 6.289e-6_r, 6.993e-6_r, 7.494e-6_r, 8.197e-6_r, 9.632e-6_r, 1.113e-5_r,
  1.146e-5_r, 9.389e-6_r, 6.135e-6_r, 6.135e-6_r};
constexpr Real kPpwin[31] = {
  955.747_r, 841.783_r, 740.199_r, 649.538_r, 568.404_r, 495.815_r, 431.069_r, 373.464_r, 322.354_r, 277.190_r,
  237.635_r, 203.433_r, 174.070_r, 148.949_r, 127.408_r, 108.915_r, 93.114_r, 79.551_r, 67.940_r, 58.072_r,
  49.593_r, 42.318_r, 36.138_r, 30.907_r, 26.362_r, 16.423_r, 7.583_r, 3.620_r, 1.807_r, 0.938_r, 0.469_r};

// The annual mean on the summer pressures, and the interfaces between them
void annual_ozone(std::vector<Real>& o3wrk, std::vector<Real>& ppwrkh) {
  o3wrk.assign(31, 0.0_r);
  ppwrkh.assign(32, 0.0_r);
  o3wrk[0] = 0.5_r*(kO3sum[0] + kO3win[0]);
  for (int k = 1; k < 31; ++k) {
    const Real winter = kO3win[k - 1] + (kO3win[k] - kO3win[k - 1])/(kPpwin[k] - kPpwin[k - 1])*(kPpsum[k] - kPpwin[k - 1]);
    o3wrk[k] = 0.5_r*(winter + kO3sum[k]);
  }
  ppwrkh[0] = 1100.0_r;
  for (int k = 1; k < 31; ++k) ppwrkh[k] = (kPpsum[k] + kPpsum[k - 1])/2.0_r;
}

// module_model_constants: what rrtmg_lw_ini and rrtmg_sw_ini get for cp and g
constexpr Real kCp = 1005.7_r, kG = 9.81_r;

Real co2_vmr(int year) { return (280.0_r + 90.0_r*std::exp(0.02_r*Real(year - 2000)))*1.0e-6_r; }

} // namespace

const char* error_message(int e) {
  switch (e) {
  case kPressure: return "the pressure increases with height at the lowest level";
  case kIceRadius: return "effective radius of cloud ice outside 5-140 micron";
  case kSnowRadius: return "effective radius of snow outside 5-140 micron";
  case kLiquidRadius: return "effective radius of cloud droplets outside 2.5-60 micron";
  case kTropopause: return "pressures above and below 96 hPa alternate with height";
  case kCloudOptics: return "cloud optical properties outside their physical range";
  default: return "no error";
  }
}

Rrtmg::Rrtmg(const Options& o, const Decomp& d) : m_o(o) {
  m_lw_tables = lw_tables(kCp, kG, read_data_file("RRTMG_LW_DATA", o.data_dir, d));
  m_sw_tables = sw_tables(kCp, kG, read_data_file("RRTMG_SW_DATA", o.data_dir, d));
  m_nlayers = lw_nlayers(o.nk, o.p_top);
  if (o.nk < 4 || !(o.p_top >= 450.0_r)) throw std::runtime_error("cm1k: RRTMG needs 4 levels and at least 4.5 hPa at the model top");
  const Profiles none;
  auto vmr = [](Real ppm, Real otherwise) { return ppm >= 0.0_r ? ppm*1.0e-6_r : otherwise; };
  const Real co2 = vmr(o.co2_ppm, co2_vmr(o.year)), ch4 = vmr(o.ch4_ppm, kCh4), n2o = vmr(o.n2o_ppm, kN2o);
  m_lw = std::make_unique<LongwaveScheme>(m_lw_tables->dev, none, o.nk, m_nlayers, co2, ch4, n2o);
  m_sw = std::make_unique<ShortwaveScheme>(m_sw_tables->dev, none, o.nk, co2, o.full_sun, ch4);
  m_rank = d.myid;
  set_background({}, {}, {});

  const int ncols = o.ni*o.nj;
  const bool host = std::is_same_v<ExeSpace, Kokkos::DefaultHostExecutionSpace>;
  m_ncol = host ? ExeSpace().concurrency() : int(double(o.scratch_bytes)/double(scratch_bytes(1024))*1024.0);
  if (o.ncol > 0) m_ncol = o.ncol;
  const int most = std::numeric_limits<int>::max()/(20*(m_nlayers + 2));   // CArr counts with 32 bits: up to 16 g-points x layers x columns
  m_ncol = std::clamp(m_ncol, 1, std::max(std::min(ncols, most), 1));
}

size_t Rrtmg::scratch_bytes(int ncol) const {
  Columns x;
  x.nk = m_o.nk;
  x.clear_sky = m_o.clear_sky;
  x.dry_paths = m_o.dry_paths;
  Clouds cld;
  ColumnPool count(ncol, nullptr);
  x.layout(count);
  cld.layout(count, m_o.nk);
  return count.bytes() + std::max(m_lw->scratch_bytes(ncol), m_sw->scratch_bytes(ncol));
}

void Rrtmg::set_background(const std::vector<Real>& p, const std::vector<Real>& t, const std::vector<Real>& q,
                           const std::vector<Real>& p_o3, const std::vector<Real>& o3) {
  if (p.size() != t.size() || p.size() != q.size() || p.size() == 1) throw std::runtime_error("cm1k: RRTMG: bad background sounding");
  for (size_t k = 0; k < p.size(); ++k)
    if (!(p[k] > 0 && t[k] > 0) || (k > 0 && !(p[k] < p[k - 1]))) throw std::runtime_error("cm1k: RRTMG: bad background sounding");
  std::vector<Real> o3wrk, ppwrkh;
  if (o3.empty()) annual_ozone(o3wrk, ppwrkh);
  else {
    if (o3.size() != p_o3.size()) throw std::runtime_error("cm1k: RRTMG: bad ozone profile");
    o3wrk = o3;
    ppwrkh = {1100.0_r};
    for (size_t k = 1; k < o3.size(); ++k) {
      if (!(p_o3[k] < p_o3[k - 1])) throw std::runtime_error("cm1k: RRTMG: bad ozone profile");
      ppwrkh.push_back(0.5_r*(p_o3[k - 1]+p_o3[k]));
    }
    ppwrkh.push_back(0.0_r);
  }
  auto v = [](const auto& a) { return std::vector<Real>(std::begin(a), std::end(a)); };
  const std::vector<std::vector<Real>> tables{v(kRetab), v(kPprof), v(kTprof), v(kQprof), o3wrk, ppwrkh, p, t, q};
  size_t n = 0;
  for (const auto& a : tables) n += a.size();
  m_profile_data = Kokkos::View<Real*, Device>("rrtmg_profiles", n);
  auto h = Kokkos::create_mirror_view(m_profile_data);
  Profiles f;
  FA<1>* dst[] = {&f.retab, &f.pprof, &f.tprof, &f.qprof, &f.o3wrk, &f.ppwrkh, &f.pbg, &f.tbg, &f.qbg};
  long off = 0;
  for (size_t i = 0; i < tables.size(); ++i) {
    for (size_t k = 0; k < tables[i].size(); ++k) h(size_t(off) + k) = tables[i][k];
    bind_at(*dst[i], m_profile_data.data(), off, {1}, {int(tables[i].size())});
    off += long(tables[i].size());
  }
  Kokkos::deep_copy(m_profile_data, h);
  f.nbg = int(p.size());
  f.no3 = int(o3wrk.size());
  f.rcemip_ozone = m_o.rcemip_ozone; f.no_cfc = m_o.no_cfc;
  m_profiles = f;
  m_lw->set_profiles(f);
  m_sw->set_profiles(f);
}

void Rrtmg::run(Real solcon, const Loader& load, const LwOutput& lw, const SwOutput& sw, const Loader& done, const Seeds& seeds) const {
  const int ncols = m_o.ni*m_o.nj;
  if (ncols == 0) return;
  // allocated for the call only: radiation runs once in hundreds of steps
  Kokkos::View<char*, Device> scratch;
  while (!scratch.data()) {
    try {
      scratch = Kokkos::View<char*, Device>(Kokkos::view_alloc("rrtmg_scratch", Kokkos::WithoutInitializing), scratch_bytes(m_ncol));
    } catch (const std::exception&) {            // the results do not depend on the size of the blocks
      if (m_ncol <= 64) throw;
      m_ncol = std::max(64, m_ncol/2);
      std::fprintf(stderr, "cm1k: rank %d: not enough device memory for RRTMG; trying blocks of %d columns\n", m_rank, m_ncol);
    }
  }
  Columns x;
  x.nk = m_o.nk;
  x.ni = m_o.ni;
  x.clear_sky = m_o.clear_sky;
  x.dry_paths = m_o.dry_paths;
  x.seeds = seeds;
  Clouds cld;
  ColumnPool pool(m_ncol, scratch.data());
  x.layout(pool);
  cld.layout(pool, m_o.nk);
  char* rest = scratch.data() + pool.bytes();
  for (x.first = 0; x.first < ncols; x.first += m_ncol) {
    x.n = std::min(m_ncol, ncols - x.first);
    load(x);
    const Columns xx = x;
    const Profiles prof = m_profiles;
    const Real g = m_o.g;
    Kokkos::parallel_for("rrtmg_clouds", Kokkos::RangePolicy<ExeSpace, Kokkos::IndexType<int>>(0, x.n),
                         KOKKOS_LAMBDA(int c) { cld.prepare(xx, prof, g, c); });
    int error = m_lw->run(x, cld, rest, m_ncol, lw);
    if (error == kOk) error = m_sw->run(x, cld, solcon, rest, m_ncol, sw);
    if (error != kOk) throw std::runtime_error("cm1k: RRTMG: " + std::string(error_message(error)) + " (rank " + std::to_string(m_rank) +
                                                ", columns " + std::to_string(x.first + 1) + " to " + std::to_string(x.first + x.n) + " of " +
                                                std::to_string(ncols) + ", i fastest)");
    if (done) done(x);
  }
}

} // namespace cm1k::rrtmg
