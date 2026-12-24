#ifndef CM1K_NAMELIST_HPP
#define CM1K_NAMELIST_HPP

#include "cm1k_types.hpp"

#include <map>
#include <set>
#include <string>
#include <vector>

namespace cm1k {

// Minimal reader for CM1's Fortran namelist.input files.
//
// Keys are lower-cased and unique across groups (true for CM1), so lookups
// take only the variable name. Values keep their Fortran spelling; the typed
// getters convert them (".true."/"T" -> true, "1.0e5"/"1.0d5" -> 1e5, ...).
// Missing keys fall back to the default passed by the caller, which should be
// the value param.F would use; the getters without a default throw.
class Namelist {
public:
  Namelist() = default;
  // from_file also checks every group and variable against the ones CM1
  // reads (check_cm1_names), as CM1's namelist read would stop on them;
  // from_string parses any namelist text.
  static Namelist from_file(const std::string& path);
  static Namelist from_string(const std::string& text);

  // Throw if a group is not one CM1 reads or a variable is not in its group
  // (cm1k_namelist_groups.inc, generated from src/input.F and param.F).
  void check_cm1_names() const;
  // Is this a variable of CM1, or one of cm1k's own (group &cm1k)?
  static bool known(const std::string& key);

  bool has(const std::string& key) const;
  int geti(const std::string& key, int def) const;
  Real getr(const std::string& key, Real def) const;
  double getd(const std::string& key, double def) const;   // what CM1 declares double precision (the output intervals)
  std::vector<Real> getrs(const std::string& key) const;   // all values; empty if not set. Throws if elements are set by index, "key(2) = ..."
  bool getb(const std::string& key, bool def) const;
  std::string gets(const std::string& key, const std::string& def) const;
  // Without a default: throw when the namelist does not set the variable.
  int geti(const std::string& key) const;
  Real getr(const std::string& key) const;
  bool getb(const std::string& key) const;
  std::vector<std::string> getv(const std::string& key) const;

  // Override or add a value.
  void set(const std::string& key, const std::string& value);

  // group name for a key ("" if unknown)
  std::string group_of(const std::string& key) const;
  const std::map<std::string, std::vector<std::string>>& values() const { return m_values; }

  // Directory of the namelist file (from_file), "" otherwise. CM1 reads its
  // extra input files (input_grid_z, ...) from the run directory; cm1k looks
  // for them next to the namelist, or in the working directory.
  const std::string& dir() const { return m_dir; }
  void set_dir(const std::string& d) { m_dir = d; }
  // Path of an extra input file: input_dir/name if the namelist (&cm1k) or --input-dir sets input_dir,
  // else dir()/name, or name when dir() is empty. Never a second place to look: with input_dir, a
  // file that is missing there is an error, even if there is one next to the namelist.
  std::string input_path(const std::string& name) const;

private:
  std::map<std::string, std::vector<std::string>> m_values;
  std::map<std::string, std::string> m_group;
  std::set<std::string> m_seen_groups;
  std::string m_dir;
};

} // namespace cm1k

#endif
