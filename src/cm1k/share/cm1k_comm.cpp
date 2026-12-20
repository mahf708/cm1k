#include "cm1k_comm.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace cm1k {

//---------------------------------------------------------------------------
// Decomposition

Decomp Decomp::serial(int nx, int ny) { return layout(1, 0, nx, ny); }

Decomp Decomp::layout(int numprocs, int myid, int nx, int ny, int nodex) {
  Decomp d;
  d.numprocs = numprocs; d.myid = myid;
  d.nx = nx; d.ny = ny;
  if (nodex < 0 || (nodex > 0 && numprocs % nodex != 0))
    throw std::runtime_error("cm1k: nodex = " + std::to_string(nodex) + " does not divide " + std::to_string(numprocs) + " ranks");
  if (nodex > 0) {
    d.nodex = nodex; d.nodey = numprocs / nodex;
  } else if (numprocs > 1) {
    // cm1.F: the factorization whose subdomains are closest to ni = 2 nj
    if (nx == 1 && ny == 1) throw std::runtime_error("cm1k: cannot use MPI when nx = ny = 1");
    if (nx <= 3) {
      d.nodey = numprocs;
    } else if (ny <= 3) {
      d.nodex = numprocs;
    } else {
      double minval = 1.0e30;
      for (int n = numprocs; n >= 1; --n) {
        if (numprocs % n != 0) continue;
        const double temni = double(nx) / (numprocs / n), temnj = double(ny) / n;
        const double tem0 = std::fabs(temni / temnj - 2.0);
        if (tem0 < minval) { minval = tem0; d.nodex = numprocs / n; d.nodey = n; }
      }
    }
  }
  d.myj = myid / d.nodex + 1;
  d.myi = myid - (d.myj - 1) * d.nodex + 1;
  // round-robin split: the first (n mod nodes) ranks get one more point
  auto split = [](int n, int nodes, int me, int& cnt, int& i1, int& i2) {
    const int q = n / nodes, r = n % nodes;
    cnt = q + (me <= r ? 1 : 0);
    i1 = 1 + (me - 1) * q + std::min(me - 1, r);
    i2 = i1 + cnt - 1;
  };
  split(nx, d.nodex, d.myi, d.ni, d.myi1, d.myi2);
  split(ny, d.nodey, d.myj, d.nj, d.myj1, d.myj2);
  if (d.ni < 4 || d.nj < 4)   // 3 halo points, and the extra staggered one
    throw std::runtime_error("cm1k: each rank needs at least 4 x 4 points (ni = " + std::to_string(d.ni) +
                             ", nj = " + std::to_string(d.nj) + ")");
  return d;
}

#ifdef CM1K_HAVE_MPI
Decomp Decomp::make(MPI_Comm comm, int nx, int ny, int nodex) {
  int np = 1, id = 0;
  MPI_Comm_size(comm, &np);
  MPI_Comm_rank(comm, &id);
  Decomp d = layout(np, id, nx, ny, nodex);
  d.comm = comm;
  return d;
}
#endif

int Decomp::neighbour(int di, int dj) const {
  const int i = (myi - 1 + di + nodex) % nodex, j = (myj - 1 + dj + nodey) % nodey;
  return i + j * nodex;
}

//---------------------------------------------------------------------------
// Halo exchange

namespace {
constexpr int kDi[8] = {-1, 1, 0, 0, -1, 1, -1, 1};
constexpr int kDj[8] = {0, 0, -1, 1, -1, -1, 1, 1};
constexpr int kOpposite[8] = {1, 0, 3, 2, 7, 6, 5, 4};
#ifdef CM1K_HAVE_MPI
const MPI_Datatype kMpiReal = sizeof(Real) == 4 ? MPI_FLOAT : MPI_DOUBLE;
#endif
#ifdef CM1K_GPU_AWARE_MPI
constexpr bool kDeviceMpi = true;
#else
constexpr bool kDeviceMpi = false;
#endif

void pack(const FArray3& a, int i1, int i2, int j1, int j2, int k1, int k2,
          const Kokkos::View<Real*, Device>& buf, int offset) {
  const int n1 = i2 - i1 + 1, n2 = j2 - j1 + 1;
  Kokkos::parallel_for("halo_pack", slab3(i1, i2, j1, j2, k1, k2), KOKKOS_LAMBDA(int i, int j, int k) {
    buf(offset + (i - i1) + n1 * ((j - j1) + n2 * (k - k1))) = a(i, j, k);
  });
}
void unpack(const FArray3& a, int i1, int i2, int j1, int j2, int k1, int k2,
            const Kokkos::View<Real*, Device>& buf, int offset) {
  const int n1 = i2 - i1 + 1, n2 = j2 - j1 + 1;
  Kokkos::parallel_for("halo_unpack", slab3(i1, i2, j1, j2, k1, k2), KOKKOS_LAMBDA(int i, int j, int k) {
    a(i, j, k) = buf(offset + (i - i1) + n1 * ((j - j1) + n2 * (k - k1)));
  });
}
} // namespace

HaloExchange::HaloExchange(const std::string& name, const Decomp& d, std::vector<HaloField> fields)
  : m_name(name), m_d(d)
{
  const int ni = d.ni, nj = d.nj;
  for (std::size_t nf = 0; nf < fields.size(); ++nf) {
    const auto& f = fields[nf];
    const int g = f.width, k1 = f.k1, k2 = f.k2;
    const int ei = f.stag == Stagger::U ? 1 : 0, ej = f.stag == Stagger::V ? 1 : 0;
    if (g > ni - ei || g > nj - ej)
      throw std::runtime_error("cm1k halo '" + name + "': halo wider than the subdomain");
    // the extra staggered point (ni+1 or nj+1) is owned by both neighbours
    const Box send[8] = {
      {1 + ei, g + ei, 1, nj + ej, k1, k2}, {ni - g + 1, ni, 1, nj + ej, k1, k2},
      {1, ni + ei, 1 + ej, g + ej, k1, k2}, {1, ni + ei, nj - g + 1, nj, k1, k2},
      {1 + ei, 1 + ei, 1 + ej, 1 + ej, k1, k2}, {ni, ni, 1 + ej, 1 + ej, k1, k2},
      {1 + ei, 1 + ei, nj, nj, k1, k2}, {ni, ni, nj, nj, k1, k2}};
    const Box recv[8] = {
      {1 - g, 0, 1, nj + ej, k1, k2}, {ni + ei + 1, ni + ei + g, 1, nj + ej, k1, k2},
      {1, ni + ei, 1 - g, 0, k1, k2}, {1, ni + ei, nj + ej + 1, nj + ej + g, k1, k2},
      {0, 0, 0, 0, k1, k2}, {ni + ei + 1, ni + ei + 1, 0, 0, k1, k2},
      {0, 0, nj + ej + 1, nj + ej + 1, k1, k2}, {ni + ei + 1, ni + ei + 1, nj + ej + 1, nj + ej + 1, k1, k2}};
    for (int n = 0; n < 8; ++n) {
      const unsigned need = n < 2 ? kWE : n < 4 ? kSN : kCorners;
      if (!(f.faces & need)) continue;
      auto& D = m_dir[n];
      D.parts.push_back(Part{f.a, send[n], recv[n], D.size, nf});
      D.size += send[n].size();
    }
  }
  for (int n = 0; n < 8; ++n) {
    auto& D = m_dir[n];
    if (D.size == 0) continue;
    D.rank = d.neighbour(kDi[n], kDj[n]);
    D.self = (D.rank == d.myid);
    D.dsend = Kokkos::View<Real*, Device>("halo_send_" + name, D.size);
    if (!D.self) {
      D.drecv = Kokkos::View<Real*, Device>("halo_recv_" + name, D.size);
      if (!kDeviceMpi) {
        D.hsend = Kokkos::create_mirror_view(D.dsend);
        D.hrecv = Kokkos::create_mirror_view(D.drecv);
      }
    }
  }
#ifdef CM1K_HAVE_MPI
  // plans are created in the same order on every rank; messages of different
  // plans and directions between one pair of ranks have different tags
  static int s_next_tag = 0;
  m_tag = s_next_tag;
  s_next_tag = (s_next_tag + 8) % 32000;
#endif
}

void HaloExchange::set_levels(std::size_t n, int k1, int k2) {
  if (m_active) throw std::runtime_error("cm1k halo '" + m_name + "': new levels while messages travel");
  for (auto& D : m_dir) {
    D.size = 0;
    for (auto& p : D.parts) {
      if (p.field == n)
        for (Box* x : {&p.send, &p.recv}) { x->k1 = k1; x->k2 = std::max(k2, k1 - 1); }
      p.offset = D.size;
      D.size += p.send.size();
    }
    if (std::size_t(D.size) > D.dsend.extent(0)) throw std::runtime_error("cm1k halo '" + m_name + "': more levels than allocated");
  }
}

void HaloExchange::start() {
  if (m_active) throw std::runtime_error("cm1k halo '" + m_name + "': started twice");
  m_active = true;
  for (auto& D : m_dir)
    for (auto& p : D.parts)
      if (p.send.size() > 0) pack(p.a, p.send.i1, p.send.i2, p.send.j1, p.send.j2, p.send.k1, p.send.k2, D.dsend, p.offset);
#ifdef CM1K_HAVE_MPI
  m_rreq.clear(); m_sreq.clear();
  bool remote = false;
  for (const auto& D : m_dir) remote = remote || (D.size > 0 && !D.self);
  if (!remote) return;
  for (int n = 0; n < 8; ++n) {
    auto& D = m_dir[n];
    if (D.size == 0 || D.self) continue;
    m_rreq.emplace_back();
    MPI_Irecv(kDeviceMpi ? D.drecv.data() : D.hrecv.data(), D.size, kMpiReal, D.rank, m_tag + n, m_d.comm, &m_rreq.back());
  }
  if (!kDeviceMpi)
    for (auto& D : m_dir)
      if (D.size > 0 && !D.self) {
        const std::pair<int, int> used(0, D.size);
        Kokkos::deep_copy(ExeSpace(), Kokkos::subview(D.hsend, used), Kokkos::subview(D.dsend, used));
      }
  Kokkos::fence("halo_start");
  for (int n = 0; n < 8; ++n) {
    auto& D = m_dir[n];
    if (D.size == 0 || D.self) continue;
    m_sreq.emplace_back();
    MPI_Isend(kDeviceMpi ? D.dsend.data() : D.hsend.data(), D.size, kMpiReal, D.rank, m_tag + kOpposite[n], m_d.comm,
              &m_sreq.back());
  }
#endif
}

void HaloExchange::end() {
  if (!m_active) throw std::runtime_error("cm1k halo '" + m_name + "': end without start");
  m_active = false;
#ifdef CM1K_HAVE_MPI
  if (!m_rreq.empty()) MPI_Waitall(int(m_rreq.size()), m_rreq.data(), MPI_STATUSES_IGNORE);
#endif
  for (int n = 0; n < 8; ++n) {
    auto& D = m_dir[n];
    if (D.size == 0) continue;
    if (!D.self && !kDeviceMpi) {
      const std::pair<int, int> used(0, D.size);
      Kokkos::deep_copy(ExeSpace(), Kokkos::subview(D.drecv, used), Kokkos::subview(D.hrecv, used));
    }
    // a self neighbour's data for our halo n is what we packed for the opposite side
    const auto& buf = D.self ? m_dir[kOpposite[n]].dsend : D.drecv;
    for (auto& p : D.parts)
      if (p.recv.size() > 0) unpack(p.a, p.recv.i1, p.recv.i2, p.recv.j1, p.recv.j2, p.recv.k1, p.recv.k2, buf, p.offset);
  }
#ifdef CM1K_HAVE_MPI
  if (!m_sreq.empty()) {
    MPI_Waitall(int(m_sreq.size()), m_sreq.data(), MPI_STATUSES_IGNORE);
    Kokkos::fence("halo_end");
  }
#endif
}

std::size_t HaloExchange::bytes() const {
  std::size_t b = 0;
  for (const auto& D : m_dir) if (!D.self) b += D.size * sizeof(Real);
  return b;
}

//---------------------------------------------------------------------------
// Reductions

void ExactSum::check_terms(std::int64_t n) {
  if (n > max_terms) throw std::runtime_error("cm1k: ExactSum over more than 2^27 points at once");
}

double ExactSum::value() const {
#ifdef __SIZEOF_INT128__
  __extension__ typedef __int128 i128;
  return std::ldexp(double((((i128(top) << 32) + i128(hi)) << 36) + i128(lo)), -60);
#else
  const std::int64_t carry = lo >> 36;
  return std::ldexp(double(top), 8) + std::ldexp(double(hi + carry), -24) + std::ldexp(double(lo - (carry << 36)), -60);
#endif
}

void allreduce(const Decomp& d, std::vector<ExactSum>& s) {
  // After this no sum over up to 2^27 ranks can overflow: 0 <= lo < 2^36, 0 <= hi < 2^32, |top| < 2^31.
  for (auto& x : s) {
    x.carry();
    const std::int64_t c = x.hi >> 32;
    x.top += c; x.hi -= c << 32;
  }
#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) {
    static_assert(sizeof(ExactSum) == 3 * sizeof(std::int64_t));
    MPI_Allreduce(MPI_IN_PLACE, s.data(), int(3 * s.size()), MPI_INT64_T, MPI_SUM, d.comm);
  }
#else
  (void)d;
#endif
}

double allreduce_max(const Decomp& d, double v) {
#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPI_DOUBLE, MPI_MAX, d.comm);
#else
  (void)d;
#endif
  return v;
}

void allreduce_max(const Decomp& d, std::vector<int>& v) {
#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1 && !v.empty()) MPI_Allreduce(MPI_IN_PLACE, v.data(), int(v.size()), MPI_INT, MPI_MAX, d.comm);
#else
  (void)d; (void)v;
#endif
}

} // namespace cm1k
