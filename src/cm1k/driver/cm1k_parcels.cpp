#include "driver/cm1k_parcels.hpp"

#include "driver/cm1k_model.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace cm1k {

namespace {
using Buffer = ParcelHalo::Buffer;

// Sends the first n values of h.out to rank `to` and receives as many in h.in from rank `from`.
void shift([[maybe_unused]] const Decomp& d, int to, [[maybe_unused]] int from, const ParcelHalo& h, std::size_t n) {
  const auto part = Kokkos::pair<std::size_t, std::size_t>(0, n);
  const auto out = Kokkos::subview(h.out, part), in = Kokkos::subview(h.in, part);
  if (to == d.myid) { Kokkos::deep_copy(in, out); return; }
#ifdef CM1K_HAVE_MPI
  const MPI_Datatype real = sizeof(Real) == 4 ? MPI_FLOAT : MPI_DOUBLE;
#ifdef CM1K_GPU_AWARE_MPI
  const auto& s = out;
  const auto& r = in;
#else
  const auto s = Kokkos::subview(h.host_out, part), r = Kokkos::subview(h.host_in, part);
  Kokkos::deep_copy(s, out);
#endif
  Kokkos::fence("parcel_halo");
  MPI_Sendrecv(s.data(), int(s.size()), real, to, 71, r.data(), int(r.size()), real, from, 71, d.comm, MPI_STATUS_IGNORE);
#ifndef CM1K_GPU_AWARE_MPI
  Kokkos::deep_copy(in, r);
#endif
#endif
}

// Largest i in lo..hi with xf(i) <= x (lo if there is none)
KOKKOS_INLINE_FUNCTION int cell(const FArray1& xf, Real x, Real rdx, int lo, int hi) {
  int i = 1+int(Kokkos::floor((x-xf(1))*rdx));
  i = Kokkos::max(lo, Kokkos::min(hi, i));
  while (i < hi && x >= xf(i + 1)) ++i;
  while (i > lo && x < xf(i)) --i;
  return i;
}

struct Weights {
  int i, j, k;
  Real rx, ry, rz;
  KOKKOS_INLINE_FUNCTION Real operator()(const FArray3& s) const {
    const Real w1 = (1.0_r-rx)*(1.0_r-ry)*(1.0_r-rz);
    const Real w2 = rx*(1.0_r-ry)*(1.0_r-rz);
    const Real w3 = (1.0_r-rx)*ry*(1.0_r-rz);
    const Real w4 = (1.0_r-rx)*(1.0_r-ry)*rz;
    const Real w5 = rx*(1.0_r-ry)*rz;
    const Real w6 = (1.0_r-rx)*ry*rz;
    const Real w7 = rx*ry*(1.0_r-rz);
    const Real w8 = rx*ry*rz;
    return s(i, j, k)*w1+s(i + 1, j, k)*w2+s(i, j + 1, k)*w3+s(i, j, k + 1)*w4
          +s(i + 1, j, k + 1)*w5+s(i, j + 1, k + 1)*w6+s(i + 1, j + 1, k)*w7+s(i + 1, j + 1, k + 1)*w8;
  }
  // in the plane of level k
  KOKKOS_INLINE_FUNCTION Real flat(const FArray3& s) const {
    return s(i, j, k)*((1.0_r-rx)*(1.0_r-ry))+s(i + 1, j, k)*(rx*(1.0_r-ry))+s(i, j + 1, k)*((1.0_r-rx)*ry)+s(i + 1, j + 1, k)*(rx*ry);
  }
};

struct Mover {
  FArray3 u, v, w, znt;
  FArray1 xh, xf, yh, yf, zh, zf;
  Real rdx, rdy, umove, vmove;
  int ni, nj, nk;
  bool semi_slip, moving;
  struct Vel { Real u, v, w; };

  // the velocity at (x, y, z), which is in cell (ic, jc)
  KOKKOS_INLINE_FUNCTION Vel operator()(Real x, Real y, Real z, int ic, int jc) const {
    int kc = 1;
    {  // zf(kc) <= z < zf(kc+1); the levels may be stretched
      int hi = nk + 1;
      while (hi - kc > 1) { const int mid = (kc + hi)/2; if (z >= zf(mid)) kc = mid; else hi = mid; }
    }
    const int is = x < xh(ic) ? ic - 1 : ic, js = y < yh(jc) ? jc - 1 : jc, ks = z < zh(kc) ? kc - 1 : kc;
    const Real rxu = (x-xf(ic))/(xf(ic + 1)-xf(ic)), rxs = (x-xh(is))/(xh(is + 1)-xh(is));
    const Real ryv = (y-yf(jc))/(yf(jc + 1)-yf(jc)), rys = (y-yh(js))/(yh(js + 1)-yh(js));
    const Real rzs = (z-zh(ks))/(zh(ks + 1)-zh(ks)), rzw = (z-zf(kc))/(zf(kc + 1)-zf(kc));
    Vel r{0.0_r, 0.0_r, Weights{is, js, kc, rxs, rys, rzw}(w)};
    if (semi_slip && z < zh(1)) {   // neutral log layer below the lowest level
      const Real z0 = Weights{is, js, 1, rxs, rys, 0.0_r}.flat(znt);
      const Real rznt = 1.0_r/z0;
      const Real var = Kokkos::log((z+z0)*rznt)/Kokkos::log((zh(1)+z0)*rznt);
      r.u = Weights{ic, js, 1, rxu, rys, 0.0_r}.flat(u);
      r.v = Weights{is, jc, 1, rxs, ryv, 0.0_r}.flat(v);
      r.u = moving ? (r.u+umove)*var-umove : r.u*var;
      r.v = moving ? (r.v+vmove)*var-vmove : r.v*var;
    } else {
      r.u = Weights{ic, js, ks, rxu, rys, rzs}(u);
      r.v = Weights{is, jc, ks, rxs, ryv, rzs}(v);
    }
    return r;
  }
};
} // namespace

void ParcelHalo::allocate(const Decomp& d, int levels) {
  const std::size_t n = std::size_t(2)*(std::max(d.ni, d.nj)+5)*levels;      // two points deep; along: two halo points on both sides and a staggered one
  out = Buffer("parcel_halo_out", n); in = Buffer("parcel_halo_in", n);
  host_out = Kokkos::create_mirror_view(out); host_in = Kokkos::create_mirror_view(in);
}

void fill_two_halo_points(const Decomp& d, const FArray3& a, Stagger s, int k1, int k2, const ParcelHalo& buffers) {
  constexpr int h = 2;
  if (d.ni < h + 1 || d.nj < h + 1) throw std::runtime_error("cm1k: parcels need at least 3 points per rank in x and y");
  // x first, then y with the new halo points in x: this brings the corners
  for (int dir = 0; dir < 2; ++dir) {
    const bool in_x = dir == 0;
    const int sx = s == Stagger::U, sy = s == Stagger::V;
    const int n = in_x ? d.ni : d.nj, stag = in_x ? sx : sy;
    const int o1 = in_x ? 1 : 1 - h, o2 = in_x ? d.nj + sy : d.ni + sx + h;     // range of the other direction
    const int no = o2 - o1 + 1, nk = k2 - k1 + 1;
    const int before = in_x ? d.neighbour(-1, 0) : d.neighbour(0, -1), behind = in_x ? d.neighbour(1, 0) : d.neighbour(0, 1);
    const std::size_t size = std::size_t(h)*no*nk;
    if (size > buffers.out.size()) throw std::runtime_error("cm1k: the halo buffers of the parcels are too small");
    auto copy = [&](const Buffer& buf, int first, bool pack) {       // points first .. first+h-1
      Kokkos::parallel_for("parcel_halo", box3(0, h - 1, 0, no - 1, 0, nk - 1), KOKKOS_LAMBDA(int m, int o, int k) {
        Real& x = in_x ? a(first + m, o1 + o, k1 + k) : a(o1 + o, first + m, k1 + k);
        Real& y = buf(m + h*(o + no*k));
        if (pack) y = x; else x = y;
      });
    };
    copy(buffers.out, n + 1 - h, true); shift(d, behind, before, buffers, size); copy(buffers.in, 1 - h, false);
    copy(buffers.out, stag + 1, true); shift(d, before, behind, buffers, size); copy(buffers.in, n + stag + 1, false);
  }
}

void Parcels::initialize(Model& m) {
  const auto& c = m.config();
  const auto& p = c.parcels;
  const auto& d = m.decomp();
  auto face = [&](int i, Real dx, int n) { return p.iorigin == 1 ? double(dx)*(i - 1) : double(dx)*(i - 1)-0.5*double(dx)*n; };   // param.F, xfdp
  auto axis = [&](FArray1& h, FArray1& f, Real dx, int n, int first, int owned) {
    h = FArray1("parcel_centres", {-2}, {owned + 3});
    f = FArray1("parcel_faces", {-2}, {owned + 4});
    const auto hh = h.to_host(), hf = f.to_host();
    for (int i = -2; i <= owned + 4; ++i) {
      hf(i) = Real(face(i + first - 1, dx, n));
      if (i <= owned + 3) hh(i) = Real(0.5*(face(i + first - 1, dx, n)+face(i + first, dx, n)));
    }
    h.deep_copy_from(hh); f.deep_copy_from(hf);
  };
  axis(m_xh, m_xf, c.dx, c.nx, d.myi1, d.ni);
  axis(m_yh, m_yf, c.dy, c.ny, d.myj1, d.nj);
  m_halo.allocate(d, m.grid().b.nk + 2);
  m_minx = Real(face(1, c.dx, c.nx)); m_maxx = Real(face(c.nx + 1, c.dx, c.nx));
  m_miny = Real(face(1, c.dy, c.ny)); m_maxy = Real(face(c.ny + 1, c.dy, c.ny));
  if (!m_x.is_allocated()) {
    const double tiny = 1.0e-3;
    const std::int64_t nx = std::int64_t(std::ceil(double(m_maxx-m_minx)/double(p.dxy)-tiny)), ny = std::int64_t(std::ceil(double(m_maxy-m_miny)/double(p.dxy)-tiny));
    const std::int64_t nz = std::int64_t(std::floor(double(p.z2-p.z1)/double(p.dz)+tiny))+1, n = nx*ny*nz;
    if (n > 2000000000) throw std::runtime_error("cm1k: more than 2e9 parcels");
    if (double(p.z2) >= double(m.grid().zf.to_host()(c.nz + 1))) throw std::runtime_error("cm1k: prcl_z2 is above the model top");
    m_n = int(n);
    for (auto [a, name] : {std::pair{&m_x, "parcel_x"}, std::pair{&m_y, "parcel_y"}, std::pair{&m_z, "parcel_z"}}) {
      *a = FArray1(name, {1}, {m_n});
      m.fields().add(name, *a);
    }
  }
  m_active = 0;
  if (m.nstep() == 0 && !(p.start > 0.0_r)) seed(m);
}

// Files without parcels are fine: they start at once if prcl_start has passed.
void Parcels::restart_fields(RestartFields& r) {
  for (const char* n : {"parcel_x", "parcel_y", "parcel_z"}) r.optional_carry(n);
  r.optional_scalar("active", &m_active);
}

void Parcels::seed(const Model& m) {
  const auto& p = m.config().parcels;
  const auto x = m_x.to_host(), y = m_y.to_host(), z = m_z.to_host();
  const int nx = int(std::ceil(double(m_maxx-m_minx)/double(p.dxy)-1.0e-3)), ny = int(std::ceil(double(m_maxy-m_miny)/double(p.dxy)-1.0e-3));
  for (int n = 0; n < m_n; ++n) {
    x(n + 1) = m_minx+p.dxy*Real(n % nx);
    y(n + 1) = m_miny+p.dxy*Real((n/nx) % ny);
    z(n + 1) = p.z1+p.dz*Real(n/nx/ny);
  }
  m_x.deep_copy_from(x); m_y.deep_copy_from(y); m_z.deep_copy_from(z);
  m_active = 1;
}

void Parcels::adjust(Model& m) {
  const double after = m.mtime()+m.time().dbldt();
  if (active()) move(m);
  else if (after >= double(m.config().parcels.start)-0.1*m.time().dbldt()) seed(m);
  if (active() && !directory.empty() && m.time().due(TimeControl::Tape)) write(m, after);
}

void Parcels::move(Model& m) {
  const auto& c = m.config();
  const auto& g = m.grid();
  const auto& d = m.decomp();
  const int ni = g.b.ni, nj = g.b.nj, nk = g.b.nk;
  const auto& mean = m.dyn().mean_velocity();      // no longer needed by the dynamics in this step
  const auto u = mean.u, v = mean.v, w = mean.w;
  const Real cgt1 = g.cgt1, cgt2 = g.cgt2, cgt3 = g.cgt3;
  Kokkos::parallel_for("parcel_bc", box2(1, ni + 1, 1, nj + 1), KOKKOS_LAMBDA(int i, int j) {
    if (j <= nj) u(i, j, nk + 1) = cgt1*u(i, j, nk)+cgt2*u(i, j, nk - 1)+cgt3*u(i, j, nk - 2);
    if (i <= ni) v(i, j, nk + 1) = cgt1*v(i, j, nk)+cgt2*v(i, j, nk - 1)+cgt3*v(i, j, nk - 2);
    if (i <= ni && j <= nj) { w(i, j, 1) = 0.0_r; w(i, j, nk + 1) = 0.0_r; }
  });
  if (c.bbc != 3) {     // free slip: extrapolate to the ground
    const Real cgs1 = g.cgs1, cgs2 = g.cgs2, cgs3 = g.cgs3;
    Kokkos::parallel_for("parcel_bc", box2(1, ni + 1, 1, nj + 1), KOKKOS_LAMBDA(int i, int j) {
      if (j <= nj) u(i, j, 0) = cgs1*u(i, j, 1)+cgs2*u(i, j, 2)+cgs3*u(i, j, 3);
      if (i <= ni) v(i, j, 0) = cgs1*v(i, j, 1)+cgs2*v(i, j, 2)+cgs3*v(i, j, 3);
    });
  }
  fill_two_halo_points(d, u, Stagger::U, 0, nk + 1, m_halo);
  fill_two_halo_points(d, v, Stagger::V, 0, nk + 1, m_halo);
  fill_two_halo_points(d, w, Stagger::W, 1, nk + 1, m_halo);
  Mover vel{u, v, w, FArray3(), m_xh, m_xf, m_yh, m_yf, g.zh, g.zf, g.rdx, g.rdy, c.umove, c.vmove, ni, nj, nk, c.bbc == 3, c.imove == 1};
  if (c.bbc == 3) {
    vel.znt = as_level(m.fields().f2.at("znt"));
    fill_two_halo_points(d, vel.znt, Stagger::C, 1, 1, m_halo);
  }
  const auto px = m_x, py = m_y, pz = m_z, xf = m_xf, yf = m_yf;
  const Real minx = m_minx, maxx = m_maxx, miny = m_miny, maxy = m_maxy, maxz = g.zf.to_host()(nk + 1);
  const Real dt = m.dt(), dt2 = dt/2.0_r;
  const bool last_x = d.myi == d.nodex, last_y = d.myj == d.nodey, alone = d.numprocs == 1;
  Kokkos::parallel_for("parcels", Kokkos::RangePolicy<ExeSpace>(1, m_n + 1), KOKKOS_LAMBDA(int n) {
    const Real x0 = px(n), y0 = py(n), z0 = pz(n);
    const bool mine = x0 >= xf(1) && (x0 < xf(ni + 1) || (last_x && x0 == xf(ni + 1))) &&
                      y0 >= yf(1) && (y0 < yf(nj + 1) || (last_y && y0 == yf(nj + 1)));
    if (!mine) {
      if (!alone) { px(n) = -1.0e30_r; py(n) = -1.0e30_r; pz(n) = -1.0e30_r; }
      return;
    }
    const auto a = vel(x0, y0, z0, cell(xf, x0, vel.rdx, 1, ni), cell(yf, y0, vel.rdy, 1, nj));
    Real x = x0+dt*a.u, y = y0+dt*a.v, z = z0+dt*a.w;
    // (the Fortran does not limit the first guess; w is zero at the ground and the top)
    const auto e = vel(x, y, z, cell(xf, x, vel.rdx, 0, ni + 1), cell(yf, y, vel.rdy, 0, nj + 1));
    x = x0+dt2*(a.u+e.u);
    y = y0+dt2*(a.v+e.v);
    z = z0+dt2*(a.w+e.w);
    if (z < 0.0_r) z = 1.0e-6_r;
    z = Kokkos::fmin(z, maxz);
    if (x < minx) x = x+(maxx-minx);
    if (x > maxx) x = x-(maxx-minx);
    if (y > maxy) y = y-(maxy-miny);
    if (y < miny) y = y+(maxy-miny);
    px(n) = x; py(n) = y; pz(n) = z;
  });
#ifdef CM1K_HAVE_MPI
  if (!alone) {
    const MPI_Datatype real = sizeof(Real) == 4 ? MPI_FLOAT : MPI_DOUBLE;
    for (const auto& a : {m_x, m_y, m_z}) {
#ifdef CM1K_GPU_AWARE_MPI
      Kokkos::fence("parcels");
      MPI_Allreduce(MPI_IN_PLACE, a.view().data(), m_n, real, MPI_MAX, d.comm);
#else
      const auto h = a.to_host();
      MPI_Allreduce(MPI_IN_PLACE, h.view().data(), m_n, real, MPI_MAX, d.comm);
      a.deep_copy_from(h);
#endif
    }
  }
#endif
}

void Parcels::write(const Model& m, double time) const {
  if (m.decomp().myid != 0) return;
  char name[40];
  std::snprintf(name, sizeof name, "/parcels_%08d.bin", m.nstep());
  const std::string path = directory + name;
  std::FILE* f = std::fopen(path.c_str(), "wb");
  if (!f) throw std::runtime_error("cm1k: cannot write " + path);
  const std::int64_t n = m_n;
  const std::int32_t step = m.nstep(), bytes = sizeof(Real);
  bool ok = std::fwrite("cm1kprcl", 1, 8, f) == 8 && std::fwrite(&n, 8, 1, f) == 1 && std::fwrite(&time, 8, 1, f) == 1 &&
            std::fwrite(&step, 4, 1, f) == 1 && std::fwrite(&bytes, 4, 1, f) == 1;
  for (const auto& a : {m_x, m_y, m_z}) {
    const auto h = a.to_host();
    ok = ok && std::fwrite(h.view().data(), sizeof(Real), std::size_t(m_n), f) == std::size_t(m_n);
  }
  if (std::fclose(f) != 0 || !ok) throw std::runtime_error("cm1k: write error in " + path);
}

} // namespace cm1k
