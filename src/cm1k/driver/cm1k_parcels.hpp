#ifndef CM1K_PARCELS_HPP
#define CM1K_PARCELS_HPP

#include "driver/cm1k_process.hpp"
#include "share/cm1k_comm.hpp"

#include <string>
#include <vector>

namespace cm1k {

// Lagrangian parcels, iprcl = 1 (parcel.F, parcel_driver): second-order
// Runge-Kutta steps with the velocities averaged over the acoustic steps,
// interpolated linearly; below the lowest level the horizontal wind is that of
// a neutral log layer. As in CM1 every rank holds all positions.
//
// They start at time prcl_start on a lattice (x fastest, then y, then height).
// Only positions are kept: other quantities follow from the snapshots, which
// are from the same time steps.
class Parcels : public Process {
public:
  std::string name() const override { return "parcels"; }
  void initialize(Model& m) override;
  void adjust(Model& m) override;               // moves them to the end of the step
  void restart_fields(RestartFields& r) override;

  // Where to write positions when a snapshot is due; empty: nowhere. One file per
  // time, DIR/parcels_<step, 8 digits>.bin: "cm1kprcl", then int64 number,
  // float64 time (s), int32 step, int32 bytes per real, and all x, all y, all z (m).
  std::string directory;

  bool active() const { return m_active != 0.0; }
  std::int64_t count() const { return m_n; }
  const FArray1& x() const { return m_x; }
  const FArray1& y() const { return m_y; }
  const FArray1& z() const { return m_z; }

  // public for nvcc (device lambdas)
  void move(Model& m);

private:
  void seed(const Model& m);
  void write(const Model& m, double time) const;
  int m_n = 0;
  double m_active = 0;          // 1 after the start (a double for the restart file)
  FArray1 m_x, m_y, m_z;
  FArray1 m_xh, m_xf, m_yh, m_yf;   // of this rank with three halo points, not wrapped at the domain edge
  Real m_minx = 0, m_maxx = 0, m_miny = 0, m_maxy = 0;
};

// Fills two halo points of `a` in x and y, corners included, from the owned points.
void fill_two_halo_points(const Decomp& d, const FArray3& a, Stagger s, int k1, int k2);

} // namespace cm1k

#endif
