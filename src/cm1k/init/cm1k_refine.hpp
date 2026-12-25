#ifndef CM1K_REFINE_HPP
#define CM1K_REFINE_HPP

// Starts a run from the restart file of a coarser run of the same case: the
// horizontal spacing is a whole number of times smaller, the levels are free.
// Every rank reads only the coarse columns under its own points, so no file of
// the fine grid is ever written. See docs/STATE.md, "Refinement".

#include "init/cm1k_init.hpp"
#include "io/cm1k_ncfile.hpp"

#include <string>
#include <vector>

namespace cm1k {

struct RefineStats {
  struct Field { std::string name; double coarse_mean = 0, mean = 0, coarse_max = 0, max = 0, scale = 1; };   // volume means, largest absolute value; factor that gave condensate its old amount
  int rx = 1, ry = 1, nx = 0, ny = 0, nz = 0;   // ratios, and the size of the coarse grid
  double mtime = 0;                             // of the coarse run, which starts again from 0 here
  double seconds = 0;
  std::vector<Field> fields;
};

// In place of initialize_case(). Collective; throws if the file does not fit.
// The base state, the forcing and the surface are those of a new start on the
// fine grid. Interpolated: wind, perturbations of theta, vapour and the Exner
// function, condensate and sub-grid TKE.
RefineStats refine_case(Model& m, const InitConfig& ic, const std::string& path, const IoHints& hints = {});

namespace refine {
// Four neighbouring points of the coarse grid and their weights: cubic, or
// linear next to the lowest and highest level.
struct Stencil { int first = 0; double w[4] = {0, 0, 0, 0}; };
// Horizontal: 0-based fine point i of a cell centre or a face, ratio r. `first`
// may lie outside of the periodic coarse grid.
Stencil horizontal(int i, int r, bool face);
// Vertical: height z among the ascending heights zc; `first` counts from 0 and
// may be -1 or size-3, where the points outside have no weight. Constant outside of zc.
Stencil vertical(double z, const std::vector<double>& zc);
} // namespace refine

} // namespace cm1k

#endif
