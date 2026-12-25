#include "cm1k_namelist.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace cm1k {

namespace {

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
  return s;
}

std::string trim(const std::string& s) {
  const auto b = s.find_first_not_of(" \t\r\n");
  if (b == std::string::npos) return "";
  const auto e = s.find_last_not_of(" \t\r\n");
  return s.substr(b, e - b + 1);
}

// Split on commas outside quotes.
std::vector<std::string> split_values(const std::string& s) {
  std::vector<std::string> out;
  std::string cur;
  char q = 0;
  for (char c : s) {
    if (q) { cur += c; if (c == q) q = 0; continue; }
    if (c == '\'' || c == '"') { q = c; cur += c; continue; }
    if (c == ',') { out.push_back(trim(cur)); cur.clear(); continue; }
    cur += c;
  }
  if (!trim(cur).empty()) out.push_back(trim(cur));
  out.erase(std::remove_if(out.begin(), out.end(), [](const std::string& v) { return v.empty(); }), out.end());
  return out;
}

std::string unquote(const std::string& v) {
  if (v.size() >= 2 && (v.front() == '\'' || v.front() == '"') && v.back() == v.front())
    return v.substr(1, v.size() - 2);
  return v;
}

// The whole text must be a number: "5oops" and "1.5" for an integer are errors.
template <class F> auto number(const std::string& s, F parse) {
  std::size_t used = 0;
  const auto v = parse(s, &used);
  if (used != s.size()) throw std::invalid_argument(s);
  return v;
}

} // namespace

Namelist Namelist::from_file(const std::string& path) {
  std::ifstream f(path);
  if (!f) throw std::runtime_error("cm1k: cannot open namelist file '" + path + "'");
  std::stringstream ss;
  ss << f.rdbuf();
  auto nl = from_string(ss.str());
  const auto slash = path.find_last_of('/');
  nl.m_dir = (slash == std::string::npos) ? std::string() : path.substr(0, slash);
  try {
    nl.check_cm1_names();
  } catch (const std::exception& e) {
    throw std::runtime_error(std::string(e.what()) + " (in '" + path + "')");
  }
  return nl;
}

namespace {
// group of every variable CM1 or cm1k reads
const std::map<std::string, std::string>& known_names() {
  static const std::map<std::string, std::string> names = [] {
  const std::pair<const char*, const char*> known[] = {
#include "cm1k_namelist_groups.inc"
    {"param11", "rad_full_sun"},   // cm1-ucla since e640474; stock CM1 stops on it
    // CM1_ASR_CPs 495464c (testcase 17), snd_thl_qt also cm1-ucla since f18f4d5; config.cpp refuses those that are not ported
    {"param2", "snd_thl_qt"}, {"param2", "pert_ztop"}, {"param2", "pert_th_amp"}, {"param2", "pert_qv_amp"},
    {"param11", "rad_fixed_sza"}, {"param11", "rad_sza_deg"}, {"param11", "rad_fixed_solcon"}, {"param11", "rad_clearsky"},
    {"param19", "do_lsforce"}, {"param19", "do_qrfrc"}, {"param19", "qr_cool"}, {"param19", "qr_z1"}, {"param19", "qr_z2"},
    {"param23", "do_lsforce_tv"}, {"param23", "do_lsnudge_tv"}, {"param23", "do_sst_tv"},
    {"param2", "cfl_sum"},   // with adapt_dt = 1; also in a patch for cm1-ucla. Stock CM1 stops on it
    {"param23", "do_sfcflux_tv"},  // cm1k's own; CM1 stops on it
    // cm1k's own; CM1 stops on them
    {"cm1k", "rad_index_seeds"}, {"cm1k", "budgets"}, {"cm1k", "tke_shear"}, {"cm1k", "smag_cs"}, {"cm1k", "smag_wall"}, {"cm1k", "rain_fall"}, {"cm1k", "drop_fall"}, {"cm1k", "drop_law"}, {"cm1k", "auto_fac"}, {"cm1k", "auto_nd"}, {"cm1k", "ft_qt_fac"},
    {"cm1k", "fix_swddni"}, {"cm1k", "fix_wdiff"}, {"cm1k", "fix_free_slip"}, {"cm1k", "fix_calm_znt"}, {"cm1k", "fix_cloud_start"}, {"cm1k", "fix_clip_water"}, {"cm1k", "fix_mp_rounding"}, {"cm1k", "fix_top_subsidence"}, {"cm1k", "fix_water_mass"},
    {"cm1k", "do_sun_tv"}, {"cm1k", "do_rad_tv"}, {"cm1k", "do_ps_tv"}, {"cm1k", "do_radheat_tv"}, {"cm1k", "sfc_albedo"}, {"cm1k", "sfc_emiss"}, {"cm1k", "sfc_qsat_factor"}, {"cm1k", "co2_ppm"}, {"cm1k", "ch4_ppm"}, {"cm1k", "n2o_ppm"},
    {"cm1k", "rad_rcemip_ozone"}, {"cm1k", "rad_no_cfc"}, {"cm1k", "sfc_min_wind"}, {"cm1k", "fix_bomex_cooling"},
    {"cm1k", "homog_vapour"}, {"cm1k", "fix_homog_means"},
    {"cm1k", "nodex"}, {"cm1k", "input_dir"}, {"cm1k", "lsnudge_zmin"}, {"cm1k", "sfc_z0h"},
    {"cm1k", "prcl_start"}, {"cm1k", "prcl_dxy"}, {"cm1k", "prcl_dz"}, {"cm1k", "prcl_z1"}, {"cm1k", "prcl_z2"},
    {"cm1k", "output_maps"}, {"cm1k", "output_qc"}, {"cm1k", "maps_frq"}, {"cm1k", "map_z1"}, {"cm1k", "map_z2"}, {"cm1k", "map_z3"},
  };
  std::map<std::string, std::string> m;
  for (const auto& [g, n] : known) m[n] = g;
  return m;
  }();
  return names;
}
} // namespace

bool Namelist::known(const std::string& key) { return known_names().count(lower(key.substr(0, key.find('(')))) > 0; }

void Namelist::check_cm1_names() const {
  const auto& group_of = known_names();
  std::set<std::string> groups;
  for (const auto& [n, g] : group_of) groups.insert(g);
  for (const auto& g : m_seen_groups)
    if (!groups.count(g)) throw std::runtime_error("cm1k: namelist group &" + g + " is not read by CM1");
  for (const auto& [key, g] : m_group) {
    const std::string base = key.substr(0, key.find('('));
    auto it = group_of.find(base);
    if (it == group_of.end())
      throw std::runtime_error("cm1k: &" + g + ": unknown namelist variable '" + key + "'");
    if (it->second != g)
      throw std::runtime_error("cm1k: &" + g + ": namelist variable '" + key + "' belongs to &" + it->second);
  }
}

std::string Namelist::input_path(const std::string& name) const {
  const std::string own = gets("input_dir", ""), &d = own.empty() ? m_dir : own;
  return d.empty() ? name : d + "/" + name;
}

Namelist Namelist::from_string(const std::string& text) {
  Namelist nl;
  // Strip comments ('!' outside quotes), join everything into a token stream.
  std::string clean;
  {
    std::istringstream is(text);
    std::string line;
    while (std::getline(is, line)) {
      char q = 0;
      std::string l;
      for (char c : line) {
        if (q) { l += c; if (c == q) q = 0; continue; }
        if (c == '\'' || c == '"') { q = c; l += c; continue; }
        if (c == '!') break;
        l += c;
      }
      clean += l + "\n";
    }
  }

  std::string group;
  size_t pos = 0;
  while (pos < clean.size()) {
    const auto amp = clean.find('&', pos);
    if (amp == std::string::npos) break;
    auto eol = clean.find_first_of(" \t\r\n", amp);
    group = lower(clean.substr(amp + 1, eol - amp - 1));
    nl.m_seen_groups.insert(group);
    // group body ends at a '/' outside quotes
    size_t end = eol;
    char q = 0;
    for (; end < clean.size(); ++end) {
      const char c = clean[end];
      if (q) { if (c == q) q = 0; continue; }
      if (c == '\'' || c == '"') { q = c; continue; }
      if (c == '/') break;
    }
    const std::string body = clean.substr(eol, end - eol);
    pos = end + 1;

    // Parse "key = values ..." assignments; a key starts where an identifier
    // is followed by '=' (outside quotes).
    std::vector<std::pair<size_t, size_t>> eqs; // (key_begin, eq_pos)
    q = 0;
    for (size_t i = 0; i < body.size(); ++i) {
      const char c = body[i];
      if (q) { if (c == q) q = 0; continue; }
      if (c == '\'' || c == '"') { q = c; continue; }
      if (c == '=') {
        size_t k = i;
        while (k > 0 && std::isspace((unsigned char)body[k - 1])) --k;
        size_t kb = k;
        while (kb > 0 && (std::isalnum((unsigned char)body[kb - 1]) || body[kb - 1] == '_' ||
                          body[kb - 1] == '(' || body[kb - 1] == ')' || body[kb - 1] == '%'))
          --kb;
        eqs.emplace_back(kb, i);
      }
    }
    for (size_t n = 0; n < eqs.size(); ++n) {
      const auto [kb, eq] = eqs[n];
      const size_t vend = (n + 1 < eqs.size()) ? eqs[n + 1].first : body.size();
      const std::string key = lower(trim(body.substr(kb, eq - kb)));
      const std::string val = body.substr(eq + 1, vend - eq - 1);
      nl.m_values[key] = split_values(val);
      nl.m_group[key] = group;
    }
  }
  return nl;
}

bool Namelist::has(const std::string& key) const { return m_values.count(lower(key)) > 0; }

std::vector<std::string> Namelist::getv(const std::string& key) const {
  auto it = m_values.find(lower(key));
  if (it == m_values.end()) return {};
  return it->second;
}

std::string Namelist::gets(const std::string& key, const std::string& def) const {
  auto v = getv(key);
  return v.empty() ? def : unquote(v[0]);
}

int Namelist::geti(const std::string& key, int def) const {
  auto v = getv(key);
  if (v.empty()) return def;
  try {
    return number(v[0], [](const std::string& t, std::size_t* n) { return std::stoi(t, n); });
  } catch (...) {
    throw std::runtime_error("cm1k: namelist value for '" + key + "' is not an integer: " + v[0]);
  }
}

Real Namelist::getr(const std::string& key, Real def) const {
  auto v = getv(key);
  if (v.empty()) return def;
  std::string s = lower(v[0]);
  std::replace(s.begin(), s.end(), 'd', 'e');
  try {
    // parse at working precision: CM1 reads default reals
    if constexpr (sizeof(Real) == 4) return number(s, [](const std::string& t, std::size_t* n) { return std::stof(t, n); });
    else return number(s, [](const std::string& t, std::size_t* n) { return std::stod(t, n); });
  } catch (...) {
    throw std::runtime_error("cm1k: namelist value for '" + key + "' is not a real: " + v[0]);
  }
}

std::vector<Real> Namelist::getrs(const std::string& key) const {
  const std::string indexed = lower(key) + "(";
  const auto it = m_values.lower_bound(indexed);
  if (it != m_values.end() && it->first.compare(0, indexed.size(), indexed) == 0) throw std::runtime_error("cm1k: write '" + key + "' as one list, not by index");
  std::vector<Real> x;
  for (std::string s : getv(key)) {
    std::replace(s.begin(), s.end(), 'd', 'e');
    std::replace(s.begin(), s.end(), 'D', 'e');
    try { x.push_back(Real(sizeof(Real) == 4 ? number(s, [](const std::string& t, std::size_t* n) { return double(std::stof(t, n)); })
                                             : number(s, [](const std::string& t, std::size_t* n) { return std::stod(t, n); }))); }
    catch (...) { throw std::runtime_error("cm1k: namelist value in '" + key + "' is not a real: " + s); }
  }
  return x;
}

bool Namelist::getb(const std::string& key, bool def) const {
  auto v = getv(key);
  if (v.empty()) return def;
  std::string s = lower(v[0]);
  if (!s.empty() && s[0] == '.') s = s.substr(1);
  if (!s.empty() && s[0] == 't') return true;
  if (!s.empty() && s[0] == 'f') return false;
  throw std::runtime_error("cm1k: namelist value for '" + key + "' is not a logical: " + v[0]);
}

namespace {
void require(const Namelist& nl, const std::string& key) {
  if (nl.getv(key).empty()) throw std::runtime_error("cm1k: the namelist does not set '" + key + "'");
}
} // namespace
int Namelist::geti(const std::string& key) const { require(*this, key); return geti(key, 0); }
double Namelist::getd(const std::string& key, double def) const {
  const auto v = getv(key);
  if (v.empty()) return def;
  std::string s = lower(v[0]);
  std::replace(s.begin(), s.end(), 'd', 'e');
  try { return number(s, [](const std::string& t, std::size_t* n) { return std::stod(t, n); }); }
  catch (...) { throw std::runtime_error("cm1k: namelist value for '" + key + "' is not a real: " + v[0]); }
}
Real Namelist::getr(const std::string& key) const { require(*this, key); return getr(key, Real(0)); }
bool Namelist::getb(const std::string& key) const { require(*this, key); return getb(key, false); }

void Namelist::set(const std::string& key, const std::string& value) {
  m_values[lower(key)] = split_values(value);
}

std::string Namelist::group_of(const std::string& key) const {
  auto it = m_group.find(lower(key));
  return it == m_group.end() ? "" : it->second;
}

} // namespace cm1k
