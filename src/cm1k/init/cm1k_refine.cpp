#include "init/cm1k_refine.hpp"

#include "io/cm1k_restart.hpp"
#include "share/cm1k_comm.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <utility>

namespace cm1k {

namespace refine {

Stencil horizontal(int i, int r, bool face) {
  // position in units of coarse points, as a fraction with denominator 2r
  const int n = face ? 2*i : 2*i + 1 - r, d = 2*r;
  const int base = n >= 0 ? n/d : -((-n + d - 1)/d);
  const double t = double(n - base*d)/d;
  return {base - 1, {-t*(t-1)*(t-2)/6, (t+1)*(t-1)*(t-2)/2, -(t+1)*t*(t-2)/2, (t+1)*t*(t-1)/6}};
}

Stencil vertical(double z, const std::vector<double>& zc) {
  const int n = int(zc.size());
  if (n < 2) throw std::runtime_error("cm1k refinement: the coarse grid needs two levels");
  if (z <= zc.front()) return {-1, {0, 1, 0, 0}};
  if (z >= zc.back()) return {n - 3, {0, 0, 1, 0}};
  const int k = int(std::upper_bound(zc.begin(), zc.end(), z) - zc.begin()) - 1;   // zc[k] <= z < zc[k+1]
  Stencil s{k - 1, {0, 0, 0, 0}};
  if (k == 0 || k == n - 2) {
    s.w[2] = (z - zc[k])/(zc[k + 1] - zc[k]);
    s.w[1] = 1 - s.w[2];
    return s;
  }
  for (int a = 0; a < 4; ++a) {
    s.w[a] = 1;
    for (int b = 0; b < 4; ++b) if (b != a) s.w[a] *= (z - zc[k - 1 + b])/(zc[k - 1 + a] - zc[k - 1 + b]);
  }
  return s;
}

} // namespace refine

#ifndef CM1K_HAVE_PNETCDF

RefineStats refine_case(Model&, const InitConfig&, const std::string&, const IoHints&) {
  throw std::runtime_error("cm1k: refinement reads a restart file and needs a build with CM1K_ENABLE_PNETCDF=ON");
}

#else

namespace {

using refine::Stencil;

struct Part { NcFile file; int j0 = 0, ny = 0; };

MPI_Comm comm_of(const Decomp& d) { return d.numprocs > 1 ? d.comm : MPI_COMM_SELF; }

[[noreturn]] void refuse(const std::string& why) { throw std::runtime_error("cm1k refinement: " + why); }

// All ranks open all files: a coarse restart has few parts.
std::vector<Part> open_coarse(const Decomp& d, const std::string& path, const IoHints& hints) {
  const MPI_Comm comm = comm_of(d);
  int single = d.myid == 0 && std::ifstream(path).good();
  MPI_Bcast(&single, 1, MPI_INT, 0, comm);
  std::vector<Part> out;
  if (single) {
    out.push_back({NcFile::open(comm, path, false, hints)});
    out[0].ny = int(out[0].file.dim_len("nj"));
    return out;
  }
  std::string id;
  for (int p = 0, n = 1; p < n; ++p) {
    out.push_back({NcFile::open(comm, restart_part(path, p), false, hints)});
    auto& q = out.back();
    const auto this_id = q.file.att_text(NcFile::global, "restart_id");
    if (p == 0) { n = int(q.file.att_double(NcFile::global, "parts")); id = this_id; }
    if (this_id != id) refuse(restart_part(path, p) + " belongs to another restart than part 0");
    q.j0 = p == 0 ? 0 : out[std::size_t(p) - 1].j0 + out[std::size_t(p) - 1].ny;
    q.ny = int(q.file.dim_len("nj"));
    if (int(q.file.att_double(NcFile::global, "first_row")) != q.j0 + 1) refuse("the parts of " + path + " do not follow each other");
  }
  return out;
}

int wrap(int i, int n) { return ((i % n) + n) % n; }

// Pieces of the index range a..b (0-based, periodic with n) that lie in 0..n-1:
// first index of the range, first index in the file, length.
struct Piece { int at, from, count; };
std::vector<Piece> pieces(int a, int b, int n) {
  std::vector<Piece> out;
  for (int i = a; i <= b;) {
    const int from = wrap(i, n), count = std::min(b - i + 1, n - from);
    out.push_back({i - a, from, count});
    i += count;
  }
  return out;
}

using Weights = Kokkos::View<Real*[4], Device>;
using Firsts = Kokkos::View<int*, Device>;

// Stencils of consecutive fine points on the device, `first` relative to `origin`
struct Line {
  Firsts first;
  Weights w;
  Line(const std::vector<Stencil>& s, int origin) : first("refine_first", s.size()), w("refine_weights", s.size()) {
    const auto f = Kokkos::create_mirror_view(first);
    const auto h = Kokkos::create_mirror_view(w);
    for (std::size_t n = 0; n < s.size(); ++n) {
      f(n) = s[n].first - origin;
      for (int a = 0; a < 4; ++a) h(n, a) = Real(s[n].w[a]);
    }
    Kokkos::deep_copy(first, f);
    Kokkos::deep_copy(w, h);
  }
};

class Coarse {
public:
  Coarse(const Decomp& d, const std::string& path, const IoHints& hints) : m_d(d), m_path(path), m_parts(open_coarse(d, path, hints)) {
    const NcFile& f = m_parts.front().file;
    nx = int(f.dim_len("ni")); ny = m_parts.back().j0 + m_parts.back().ny; nz = int(f.dim_len("nk"));
  }
  void close() { for (auto& p : m_parts) p.file.close(); }
  double number(const std::string& name) const {
    const NcFile& f = m_parts.front().file;
    if (!f.has_att(NcFile::global, name)) refuse(m_path + " has no " + name);
    return f.att_double(NcFile::global, name);
  }
  double number(const std::string& name, double otherwise) const {
    return m_parts.front().file.has_att(NcFile::global, name) ? number(name) : otherwise;
  }
  bool has(const std::string& name) const { return m_parts.front().file.has_var(name); }
  std::vector<std::string> names() const { return m_parts.front().file.var_names(); }

  // Values 1..n of a column, without its ghost levels
  std::vector<double> column(const std::string& name, int n, int ghosts) const {
    const NcFile& f = m_parts.front().file;
    const int id = f.var(name);
    const auto shape = f.shape(id);
    if (shape != std::vector<std::int64_t>{n + 2*ghosts}) refuse("column " + name + " of " + m_path + " has an unexpected length");
    std::vector<Real> x(static_cast<std::size_t>(shape[0]));
    f.get(id, {0}, shape, x.data());
    return std::vector<double>(x.begin() + ghosts, x.end() - ghosts);
  }

  // Points ia..ib, ja..jb (0-based, periodic) and all levels, as a(1:, 1:, 1:).
  // rx, ry: this rank verifies the coarse points whose first fine point it owns.
  FArray3 read(const std::string& name, Stagger s, int ia, int ib, int ja, int jb, int rx, int ry) const {
    const int ni = ib - ia + 1, nj = jb - ja + 1, nk = nz + (s == Stagger::W);
    // each point once: PnetCDF 1.12.3 returns wrong values for boxes that overlap. The rest repeats them (patches wider than the domain)
    const auto px = pieces(ia, std::min(ib, ia + nx - 1), nx), py = pieces(ja, std::min(jb, ja + ny - 1), ny);
    FArray3 a("refine_coarse", {1, 1, 1}, {ni, nj, nk});
    const auto host = Kokkos::create_mirror_view(a.view());
    std::vector<Real> some;
    for (const auto& q : m_parts) {
      const int id = q.file.var(name);
      const bool last = q.j0 + q.ny == ny;
      if (q.file.shape(id) != std::vector<std::int64_t>{nk, q.ny + (s == Stagger::V && last), nx + (s == Stagger::U)}) refuse("field " + name + " of " + m_path + " has an unexpected shape");
      std::vector<NcFile::Box> boxes;
      std::vector<std::pair<Piece, Piece>> places;
      std::size_t points = 0;
      for (const Piece& y : py)
        for (const Piece& x : px) {
          const int j1 = std::max(y.from, q.j0), j2 = std::min(y.from + y.count, q.j0 + q.ny);
          if (j2 <= j1) continue;
          places.emplace_back(x, Piece{y.at + j1 - y.from, j1 - q.j0, j2 - j1});
          boxes.push_back({{0, j1 - q.j0, x.from}, {nk, j2 - j1, x.count}});
          points += std::size_t(nk)*std::size_t(j2 - j1)*std::size_t(x.count);
        }
      some.resize(points + 1);
      q.file.get_boxes(id, boxes, some.data());      // one collective call for each part, with nothing if need be
      const Real* from = some.data();
      for (const auto& [x, y] : places)
        for (int k = 0; k < nk; ++k)
          for (int j = 0; j < y.count; ++j)
            for (int i = 0; i < x.count; ++i) host(x.at + i, y.at + j, k) = *from++;
    }
    if (ni > nx || nj > ny)
      for (int k = 0; k < nk; ++k)
        for (int j = 0; j < nj; ++j)
          for (int i = 0; i < ni; ++i) host(i, j, k) = host(i % nx, j % ny, k);
    verify(name, s, host, ia, ja, rx, ry);
    Kokkos::deep_copy(a.view(), host);
    return a;
  }

  int nx = 0, ny = 0, nz = 0;

private:
  template <typename Host>
  void verify(const std::string& name, Stagger s, const Host& host, int ia, int ja, int rx, int ry) const {
    const int i1 = (m_d.myi1 - 1 + rx - 1)/rx, i2 = (m_d.myi2 - 1)/rx, j1 = (m_d.myj1 - 1 + ry - 1)/ry, j2 = (m_d.myj2 - 1)/ry;
    std::uint64_t sum = 0;
    for (std::size_t k = 0; k < host.extent(2); ++k)
      for (int j = j1; j <= j2; ++j)
        for (int i = i1; i <= i2; ++i) {
          const Real x = host(std::size_t(i - ia), std::size_t(j - ja), k);
          // the file repeats the first face behind the last point
          for (const int jj : {j, ny}) for (const int ii : {i, nx}) {
            if ((ii == nx && !(s == Stagger::U && i == 0)) || (jj == ny && !(s == Stagger::V && j == 0))) continue;
            sum += restart_point_hash(x, std::uint64_t(ii) + 1, std::uint64_t(jj) + 1, std::uint64_t(k) + 1, std::uint64_t(nx) + 1, std::uint64_t(ny) + 1);
          }
        }
    MPI_Allreduce(MPI_IN_PLACE, &sum, 1, MPI_UINT64_T, MPI_SUM, comm_of(m_d));
    const NcFile& f = m_parts.front().file;
    if (sum != std::stoull(f.att_text(f.var(name), "checksum"), nullptr, 16)) refuse("field " + name + " of " + m_path + " is damaged (its checksum does not match)");
  }
  Decomp m_d;
  std::string m_path;
  std::vector<Part> m_parts;
};

FArray1 device_column(const std::vector<double>& x) {
  FArray1 a("refine_column", {1}, {int(x.size())});
  const auto h = a.to_host();
  for (std::size_t n = 0; n < x.size(); ++n) h(int(n) + 1) = Real(x[n]);
  a.deep_copy_from(h);
  return a;
}

// Volume mean and largest absolute value over 1:ni, 1:nj, 1:nk, thickness dz(k)
void mean_and_max(const Decomp& d, const FArray3& a, int i1, int i2, int j1, int j2, const FArray1& dz, double cells, double& mean, double& most) {
  double sum = 0, big = 0;
  Kokkos::parallel_reduce("refine_mean", box3(i1, i2, j1, j2, 1, dz.ub(0)), KOKKOS_LAMBDA(int i, int j, int k, double& s, double& m) {
    const double x = a(i, j, k);
    s += x*double(dz(k));
    m = Kokkos::fmax(m, Kokkos::fabs(x));
  }, sum, Kokkos::Max<double>(big));
  double depth = 0;
  const auto h = dz.to_host();
  for (int k = 1; k <= dz.ub(0); ++k) depth += double(h(k));
  if (d.numprocs > 1) MPI_Allreduce(MPI_IN_PLACE, &sum, 1, MPI_DOUBLE, MPI_SUM, d.comm);
  mean = sum/(cells*depth);
  most = allreduce_max(d, big);
}

// f(1:ni, 1:nj, 1:nk) from the coarse patch c, whose value 1 belongs to the origin of the lines
void interpolate(const FArray3& c, const FArray3& f, const Line& x, const Line& y, const Line& z, bool limit, Real factor) {
  const int ni = int(x.first.extent(0)), nj = int(y.first.extent(0)), nk = int(z.first.extent(0)), nc = c.ub(2);
  const auto xf = x.first, yf = y.first, zf = z.first;
  const auto xw = x.w, yw = y.w, zw = z.w;
  Kokkos::parallel_for("refine_interpolate", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    const int i0 = xf(i - 1) + 1, j0 = yf(j - 1) + 1, k0 = zf(k - 1) + 1;
    Real sum = 0, lo = 0, hi = 0;
    bool any = false;
    for (int kk = 0; kk < 4; ++kk) {
      if (k0 + kk < 1 || k0 + kk > nc || zw(k - 1, kk) == Real(0)) continue;   // nvcc 12.6 does not find _r here
      Real plane = 0;
      for (int jj = 0; jj < 4; ++jj) {
        Real row = 0;
        for (int ii = 0; ii < 4; ++ii) {
          const Real v = c(i0 + ii, j0 + jj, k0 + kk);
          row += xw(i - 1, ii)*v;
          // the points next to this one: no new extremes
          if ((ii == 1 || ii == 2) && (jj == 1 || jj == 2) && (kk == 1 || kk == 2) && xw(i - 1, ii) != Real(0) && yw(j - 1, jj) != Real(0)) {
            lo = any ? Kokkos::fmin(lo, v) : v;
            hi = any ? Kokkos::fmax(hi, v) : v;
            any = true;
          }
        }
        plane += yw(j - 1, jj)*row;
      }
      sum += zw(k - 1, kk)*plane;
    }
    if (limit) sum = Kokkos::fmax(lo, Kokkos::fmin(hi, sum));
    f(i, j, k) = factor*sum;
  });
}

void check_options(const Config& c, const Coarse& f) {
  const std::string start = "the clock of a refined run starts at 0, which does not fit ";
  if (c.testcase == 16 || c.testcase == 20) refuse(start + "testcase = " + std::to_string(c.testcase));
  if (c.lsforce_tv || c.lsnudge_tv || c.radheat_tv || c.ps_tv || c.sst_tv || c.shflx_tv || c.lhflx_tv || c.nudging.on) refuse(start + "forcing files or nudging");
  if (c.use_sgs() && c.sgs.ramp_sgs == 1) refuse("ramp_sgs = 1 would start again with almost no sub-grid mixing; set it to 0");
  if (c.radopt == 2 && !c.radiation.fixed_sza) refuse(start + "a moving sun (radopt = 2 without rad_fixed_sza)");
  for (const auto& [name, v] : std::vector<std::pair<std::string, double>>{{"testcase", c.testcase}, {"ptype", c.ptype}, {"cm1setup", c.cm1setup}, {"sgsmodel", c.sgsmodel}, {"imove", c.imove}, {"umove", c.umove}, {"vmove", c.vmove}})
    if (f.number(name) != v) refuse("the coarse run had another " + name);
  if (f.number("input_sounding", 0) != c.sounding.checksum()) refuse("the coarse run had another input_sounding");
}

int ratio(double coarse, double fine, int nc, int n, const char* what) {
  const int r = nc > 0 ? n/nc : 0;
  if (r < 1 || n != r*nc || std::fabs(coarse - r*fine) > 1.0e-5*coarse)
    refuse(std::string("the points along ") + what + " must be a whole multiple of the coarse ones, on the same domain");
  return r;
}

} // namespace

RefineStats refine_case(Model& m, const InitConfig& ic, const std::string& path, const IoHints& hints) {
  Kokkos::fence();
  const double t0 = MPI_Wtime();
  const Config& c = m.config();
  const Decomp& d = m.decomp();
  Coarse f(d, path, hints);
  check_options(c, f);
  RefineStats st;
  st.nx = f.nx; st.ny = f.ny; st.nz = f.nz;
  st.rx = ratio(f.number("dx"), c.dx, f.nx, d.nx, "x");
  st.ry = ratio(f.number("dy"), c.dy, f.ny, d.ny, "y");
  st.mtime = f.number("mtime");

  build_case(m, ic);
  const Grid& g = m.grid();
  const State& s = m.state();
  const int ni = d.ni, nj = d.nj, nk = c.nz, ghosts = g.b.ngz;
  const auto zh_c = f.column("zh", f.nz, ghosts), zf_c = f.column("zf", f.nz + 1, ghosts), qv0_c = f.column("qv0", f.nz, ghosts);
  const auto zh = g.zh.to_host(), zf = g.zf.to_host();
  if (double(zf(nk + 1)) > zf_c.back()*(1 + 1.0e-5)) refuse("the coarse run has a lower model top");
  const bool same_top = std::fabs(double(zf(nk + 1)) - zf_c.back()) <= 1.0e-5*zf_c.back();
  {   // the perturbations belong to a base state: that of the coarse run must be this one, up to the kinks between its levels
    const auto th0 = g.th0.to_host(), qv0 = g.qv0.to_host(), qc0 = g.qc0.to_host();
    std::vector<double> z;
    for (int k = 1; k <= nk; ++k) z.push_back(double(zh(k)));
    const auto th0_c = f.column("th0", f.nz, ghosts);
    for (int l = 0; l < f.nz; ++l) {
      if (zh_c[std::size_t(l)] > z.back()) break;
      const Stencil x = refine::vertical(zh_c[std::size_t(l)], z);
      double th = 0, qv = 0;
      for (int a = 1; a <= 2; ++a) {                  // the two levels around it
        const double lower = z[std::size_t(x.first + 1)], upper = z[std::size_t(x.first + 2)];
        const double t = std::min(1.0, std::max(0.0, (zh_c[std::size_t(l)] - lower)/(upper - lower)));
        th += (a == 1 ? 1 - t : t)*double(th0(x.first + a + 1)); qv += (a == 1 ? 1 - t : t)*double(qv0(x.first + a + 1));
      }
      if (std::fabs(th - th0_c[std::size_t(l)]) > 0.5 || std::fabs(qv - qv0_c[std::size_t(l)]) > 1.0e-3)
        refuse("the coarse run had another base state (sounding) at " + std::to_string(zh_c[std::size_t(l)]) + " m");
    }
    for (int k = 1; k <= nk; ++k) if (qc0(k) > 0.0_r) refuse("a base state with cloud is not supported");
  }

  // stencils of the owned points, and for the wind the face behind them
  auto line = [&](int first, int n, int r, bool face) {
    std::vector<Stencil> x;
    for (int i = 0; i < n; ++i) x.push_back(refine::horizontal(first - 1 + i, r, face));
    return x;
  };
  auto levels = [&](const FArray<1, HostSpace>& z, int n, const std::vector<double>& zc) {
    std::vector<Stencil> x;
    for (int k = 1; k <= n; ++k) x.push_back(refine::vertical(double(z(k)), zc));
    return Line(x, 0);
  };
  const Line at_zh = levels(zh, nk, zh_c), at_zf = levels(zf, nk + 1, zf_c);
  std::vector<double> dz, dz_c;
  for (int k = 1; k <= nk; ++k) dz.push_back(double(zf(k + 1)) - double(zf(k)));
  for (int k = 1; k <= f.nz; ++k) dz_c.push_back(zf_c[std::size_t(k)] - zf_c[std::size_t(k) - 1]);
  const FArray1 thick = device_column(dz), thick_c = device_column(dz_c), qv0c = device_column(qv0_c);

  auto field = [&](const std::string& name, const FArray3& a, Stagger stag, bool limit, Real factor, const FArray1* minus) {
    const bool u = stag == Stagger::U, v = stag == Stagger::V, w = stag == Stagger::W;
    const auto x = line(d.myi1, ni + u, st.rx, u), y = line(d.myj1, nj + v, st.ry, v);
    const int ia = x.front().first, ja = y.front().first;
    const FArray3 patch = f.read(name, stag, ia, x.back().first + 3, ja, y.back().first + 3, st.rx, st.ry);
    RefineStats::Field r;
    r.name = name;
    // the coarse points whose first fine point is here
    const int i1 = (d.myi1 - 1 + st.rx - 1)/st.rx - ia + 1, i2 = (d.myi2 - 1)/st.rx - ia + 1, j1 = (d.myj1 - 1 + st.ry - 1)/st.ry - ja + 1, j2 = (d.myj2 - 1)/st.ry - ja + 1;
    mean_and_max(d, patch, i1, i2, j1, j2, thick_c, double(f.nx)*f.ny, r.coarse_mean, r.coarse_max);
    if (minus) {
      const FArray1 base = *minus;
      Kokkos::parallel_for("refine_minus", box3(1, patch.ub(0), 1, patch.ub(1), 1, patch.ub(2)), KOKKOS_LAMBDA(int i, int j, int k) { patch(i, j, k) = patch(i, j, k)-base(k); });
    }
    interpolate(patch, a, Line(x, ia), Line(y, ja), w ? at_zf : at_zh, limit, factor);
    st.fields.push_back(r);
  };
  auto finish = [&](const FArray3& a) {
    auto& r = st.fields.back();
    mean_and_max(d, a, 1, ni, 1, nj, thick, double(d.nx)*d.ny, r.mean, r.max);
  };

  field("ua", s.ua, Stagger::U, false, 1.0_r, nullptr);
  field("va", s.va, Stagger::V, false, 1.0_r, nullptr);
  if (c.bbc == 3) {
    // below the lowest coarse level the wind over the ground follows a logarithmic profile
    const double z0 = c.surface.set_znt == 1 ? std::max(1.0e-5, double(c.surface.cnst_znt)) : 1.0e-4;      // over water, as Surface starts
    std::vector<double> part;
    for (int k = 1; k <= nk; ++k) part.push_back(double(zh(k)) < zh_c[0] && double(zh(k)) > z0 ? std::log(double(zh(k))/z0)/std::log(zh_c[0]/z0) : 1.0);
    const FArray1 p = device_column(part);
    const Real um = c.imove == 1 ? c.umove : 0.0_r, vm = c.imove == 1 ? c.vmove : 0.0_r;
    const auto ua = s.ua, va = s.va;
    Kokkos::parallel_for("refine_log_wind", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
      if (p(k) == 1.0_r) return;
      if (j <= nj) ua(i, j, k) = (ua(i, j, k)+um)*p(k)-um;
      if (i <= ni) va(i, j, k) = (va(i, j, k)+vm)*p(k)-vm;
    });
  }
  finish(s.va);
  mean_and_max(d, s.ua, 1, ni, 1, nj, thick, double(d.nx)*d.ny, st.fields.front().mean, st.fields.front().max);
  field("wa", s.wa, Stagger::W, false, 1.0_r, nullptr); finish(s.wa);
  field("tha", s.tha, Stagger::C, true, 1.0_r, nullptr); finish(s.tha);
  field("ppi", s.ppi, Stagger::C, true, 1.0_r, nullptr); finish(s.ppi);
  for (int n = 1; n <= c.numq; ++n) {
    const std::string name = "qa_" + c.qname[std::size_t(n) - 1];
    const FArray3 q = species(s.qa, n);
    field(name, q, Stagger::C, true, 1.0_r, n == c.nqv ? &qv0c : nullptr);
    if (n == c.nqv) {
      const auto qv0 = g.qv0;
      Kokkos::parallel_for("refine_vapour", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) { q(i, j, k) = Kokkos::fmax(0.0_r, q(i, j, k)+qv0(k)); });
    }
    finish(q);
    // The limits cut hollows and peaks unequally, which adds condensate around small clouds: give each species its old amount
    auto& r = st.fields.back();
    if (n != c.nqv && same_top && r.mean > 0 && r.coarse_mean >= 0) {
      r.scale = r.coarse_mean/r.mean;
      const Real a = Real(r.scale);
      Kokkos::parallel_for("refine_amount", box3(1, ni, 1, nj, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) { q(i, j, k) = a*q(i, j, k); });
      finish(q);
    }
  }
  for (const auto& name : f.names())
    if (name.rfind("qa_", 0) == 0 && std::find(c.qname.begin(), c.qname.end(), name.substr(3)) == c.qname.end()) refuse(path + " holds " + name + ", which this run does not have");
  if (c.use_tke()) {
    // what a filter of the fine width leaves of an inertial range: (fine/coarse)^(2/3), widths as cube roots of the cells
    const double cell = 1.0/st.rx/st.ry*double(c.dz)/f.number("dz");
    field("tkea", s.tkea, Stagger::W, true, Real(std::pow(cell, 2.0/9.0)), nullptr); finish(s.tkea);
  }
  f.close();
  diagnose_density(m.constants(), g, s, c.nqv);
  s.ppx.deep_copy_from(s.ppi);
  m.start();
  Kokkos::fence();
  MPI_Barrier(comm_of(d));
  st.seconds = MPI_Wtime() - t0;
  return st;
}

#endif

} // namespace cm1k
