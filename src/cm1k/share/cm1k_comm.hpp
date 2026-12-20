#ifndef CM1K_COMM_HPP
#define CM1K_COMM_HPP

// Domain decomposition and periodic halo exchange.
//
// Decomp reproduces CM1's layout (cm1.F: nodex, nodey and the round-robin
// split of nx, ny; comm.F: nabor), so a cm1k rank owns the same points as the
// Fortran rank with the same id.
//
// HaloExchange is one exchange of one or more fields ("plan"): the fields are
// packed into one message per neighbour, buffers are allocated once, and
// start()/end() let the caller compute while messages are in flight. It fills
// the halo points that comm.F fills (west/east halos for owned j, south/north
// halos for owned i, optionally the four corner columns). Directions whose
// neighbour is this rank (always, on one rank) are copied locally, which is
// the periodic boundary condition of bc.F; there is no separate serial path.
//
// Only doubly periodic domains are supported (wbc = ebc = sbc = nbc = 1).

#include "cm1k_farray.hpp"

#ifdef CM1K_HAVE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace cm1k {

struct Decomp {
  int numprocs = 1, myid = 0;
  int nx = 0, ny = 0;
  int nodex = 1, nodey = 1, myi = 1, myj = 1;
  int ni = 0, nj = 0;                            // owned scalar points of this rank
  int myi1 = 1, myi2 = 0, myj1 = 1, myj2 = 0;    // their global index range
#ifdef CM1K_HAVE_MPI
  MPI_Comm comm = MPI_COMM_NULL;
  static Decomp make(MPI_Comm comm, int nx, int ny, int nodex = 0);
#endif
  static Decomp serial(int nx, int ny);

  // The layout of rank `myid` of `numprocs` (no communication). nodex > 0 sets the
  // number of ranks along x; with 0 it is CM1's choice, subdomains near ni = 2 nj.
  static Decomp layout(int numprocs, int myid, int nx, int ny, int nodex = 0);
  // Rank at offset (di,dj) from this one, periodic (comm.F: nabor).
  int neighbour(int di, int dj) const;
};

// Where a field lives on the C grid; u has one more owned point in i, v in j.
enum class Stagger { C, U, V, W };

enum HaloFaces : unsigned { kWE = 1, kSN = 2, kCorners = 4, kFaces = kWE | kSN, kAll = 7 };

struct HaloField {
  FArray3 a;
  Stagger stag = Stagger::C;
  int width = 1;               // number of halo points
  unsigned faces = kFaces;     // corners (one point each) only on request
  int k1 = 1, k2 = 0;          // levels
};

class HaloExchange {
public:
  HaloExchange() = default;
  HaloExchange(const std::string& name, const Decomp& d, std::vector<HaloField> fields);
  HaloExchange(const HaloExchange&) = delete;
  HaloExchange& operator=(const HaloExchange&) = delete;
  HaloExchange(HaloExchange&&) = default;
  HaloExchange& operator=(HaloExchange&&) = default;

  void start();                       // pack and send; do not write the fields' owned points near the edge until end()
  void end();                         // wait and unpack; throws if not started
  void finish() { if (m_active) end(); }
  void exchange() { start(); end(); }
  bool active() const { return m_active; }
  // From now on send only levels k1..k2 (within those given to the constructor; none if k2 < k1)
  // of field number n. All ranks must set the same levels. Not between start() and end().
  void set_levels(std::size_t n, int k1, int k2);
  // bytes sent to other ranks per exchange
  std::size_t bytes() const;

private:
  struct Box { int i1, i2, j1, j2, k1, k2; int size() const { return (i2-i1+1)*(j2-j1+1)*(k2-k1+1); } };
  struct Part { FArray3 a; Box send, recv; int offset; std::size_t field; };
  struct Dir {
    int rank = -1; bool self = true; int size = 0;
    std::vector<Part> parts;
    Kokkos::View<Real*, Device> dsend, drecv;
    Kokkos::View<Real*, Device>::host_mirror_type hsend, hrecv;
  };
  std::string m_name;
  Decomp m_d;
  std::array<Dir, 8> m_dir;           // W E S N SW SE NW NE
  bool m_active = false;
#ifdef CM1K_HAVE_MPI
  std::vector<MPI_Request> m_rreq, m_sreq;
  int m_tag = 0;
#endif
};

// Order-independent sum. Each term v (0 <= v < 2^7) is split exactly into a
// 24-bit and a 36-bit fixed-point part and the parts are summed as integers,
// so the result does not depend on the loop order, the number of ranks or the
// execution space. Resolution 2^-60. The integers cannot overflow with up to
// 2^27 terms between two calls of carry() and a sum of one rank below 2^39 (its
// points times their density or Exner function, about 1). sum_blocks() keeps the
// first limit on ranks with more points. allreduce() sums the upper and lower halves
// of `hi` apart, so the global sum has no such limit (`top` holds what hi cannot).
struct ExactSum {
  std::int64_t hi = 0, lo = 0, top = 0;   // value = (top*2^32 + hi)*2^-24 + lo*2^-60
  static constexpr double hi_scale = 16777216.0;        // 2^24
  static constexpr double lo_scale = 68719476736.0;     // 2^36
  KOKKOS_INLINE_FUNCTION static void add(double v, std::int64_t& hi, std::int64_t& lo) {
    const double s = v * hi_scale;
    const double f = Kokkos::floor(s);
    hi += std::int64_t(f);
    lo += std::int64_t((s - f) * lo_scale);
  }
  void carry() { const std::int64_t c = lo >> 36; hi += c; lo -= c << 36; }
  double value() const;
  static constexpr std::int64_t max_terms = std::int64_t(1) << 27;
  static void check_terms(std::int64_t terms);
};
// Calls sum(k1, k2, part) for blocks of the levels 1..nk with at most
// `max_terms` points each and adds the parts to s. One block if all fit.
template <typename F>
void sum_blocks(std::int64_t points_per_level, int nk, std::vector<ExactSum>& s, const F& sum, std::int64_t max_terms = ExactSum::max_terms) {
  ExactSum::check_terms(points_per_level);
  const int per = int(std::clamp<std::int64_t>(max_terms / std::max<std::int64_t>(points_per_level, 1), 1, std::max(nk, 1)));
  for (int k1 = 1; k1 <= nk; k1 += per) {
    std::vector<ExactSum> part(s.size());
    sum(k1, std::min(nk, k1 + per - 1), part);
    for (std::size_t n = 0; n < s.size(); ++n) { part[n].carry(); s[n].hi += part[n].hi; s[n].lo += part[n].lo; s[n].carry(); }
  }
}
// Combine over ranks.
void allreduce(const Decomp& d, std::vector<ExactSum>& s);
// MPI_MAX over ranks
double allreduce_max(const Decomp& d, double v);
void allreduce_max(const Decomp& d, std::vector<int>& v);

} // namespace cm1k

#endif
