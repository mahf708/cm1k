#ifndef CM1K_PROFILE_FILE_HPP
#define CM1K_PROFILE_FILE_HPP

#include "share/cm1k_types.hpp"

#include <initializer_list>
#include <string>
#include <vector>

namespace cm1k {

// Text files with profiles or one value at a series of times, in the format of lsforce_tv.F
// (CM1_ASR_CPs, &param23). The readers check what the Fortran checks and throw with the file and
// the line, never with what the line holds: the files of a case may be unpublished.

// Times and heights are in double precision, as in the Fortran; the results go to working precision.
struct ProfileFile {
  // line 1: a title; line 2: nz nt; line 3: "z" and the column names; then nt blocks of
  // one line with the time (s since the start of the run) and nz lines with z (m) and the columns.
  std::vector<double> z, t;
  int columns = 0;
  std::vector<double> x;                   // x[k + nz*(m + columns*n)]
  int nz() const { return int(z.size()); }
  int nt() const { return int(t.size()); }
  const double* profile(int m, int n) const { return x.data() + std::size_t(nz())*(std::size_t(m) + std::size_t(columns)*std::size_t(n)); }
  double checksum() const;                 // a whole number below 2^52
  static ProfileFile read(const std::string& path, const std::vector<std::string>& names, int min_times);
};

struct SeriesFile {
  // line 1: a title; line 2: nt; line 3: "t" and the name; then nt lines with the time (s) and the value
  std::vector<double> t, x;
  double checksum() const;
  static SeriesFile read(const std::string& path, const std::string& name) { return read_columns(path, {name})[0]; }
  static std::vector<SeriesFile> read_columns(const std::string& path, const std::vector<std::string>& names);   // one per column, with the same times
  double at(double time, const std::string& what) const;   // linear in time; throws outside the file's times
};

// The checksum of other columns, for the settings in a restart file
double checksum(std::initializer_list<const std::vector<Real>*> columns);

// Linear in height; exactly p[j] at z[j]. The caller has checked that z covers zt: no extrapolation.
double interpolate_height(const std::vector<double>& z, const double* p, double zt);

// times[n] <= time <= times[n + 1] (n from 0) and the weight a of times[n + 1]. At a time of the file the
// interval that starts there, except at the last one. Throws outside the file's times.
struct TimeInterval { int n; double a; };
TimeInterval time_interval(const std::vector<double>& times, double time, const std::string& what);

// Throws unless the file's times cover a run from `start` to `end`
void require_times(const std::vector<double>& times, double start, double end, const std::string& what);

} // namespace cm1k

#endif
