#ifndef CM1K_MORRISON_REPLAY_HPP
#define CM1K_MORRISON_REPLAY_HPP

// Runs Morrison::mp_graupel on the Fortran's own inputs (<step dir>/in) and
// compares every output on owned points with <step dir>/out.
#include "microphysics/cm1k_morrison.hpp"
#include "routine_dump.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>

namespace cm1k::testing {

struct FieldDiff {
  std::string name;
  size_t n = 0, ndiff = 0, nchanged = 0;     // points, points that differ, points the scheme changed
  double max_abs = 0, max_ref = 0, rms = 0, rms_incr = 0;
  double rel() const { return max_ref > 0 ? max_abs / max_ref : max_abs; }
  // rms error relative to the rms change made by the scheme
  double rel_incr() const { return rms_incr > 0 ? rms / rms_incr : rms; }
};

struct MorrisonCase {
  static constexpr const char* qn[10] = {"qv", "qc", "qr", "qi", "qs", "qg", "nni", "ns", "nr", "ng"};
  static constexpr const char* vt[5] = {"vtc", "vtr", "vti", "vts", "vtg"};
  static constexpr const char* eff[6] = {"effc", "effi", "effs", "effr", "effg", "effis"};

  std::string dir;
  morrison::Options opt;
  int ni, nj, nk;
  Real dt;
  FArray1 dzq;
  FArray3 rho, prs, t;
  FArray4 q;
  morrison::Output out;

  template <int R> static FArray<R> device(const FArray<R, HostSpace>& h) {
    std::array<int, R> lb, ub;
    for (int d = 0; d < R; ++d) { lb[d] = h.lb(d); ub[d] = h.ub(d); }
    FArray<R> a(h.label(), lb, ub);
    a.deep_copy_from(h);
    return a;
  }

  explicit MorrisonCase(const std::string& step_dir) : dir(step_dir) {
    const RoutineDump in(dir + "/in"), ref(dir + "/out");
    ni = in.geti("ni"); nj = in.geti("nj"); nk = in.geti("nk");
    dt = in.getr("dt");
    opt.ihail = in.geti("ihail"); opt.irain = in.geti("irain"); opt.ndcnst = in.getr("ndcnst");
    opt.eqtset = in.geti("eqtset"); opt.tsmall = in.getr("tsmall"); opt.radopt = std::clamp(in.geti("radopt"), 0, 2);
    const auto ddz = in.read<3>("ddz");
    FArray<1, HostSpace> dz("dzq", {ddz.lb(2)}, {ddz.ub(2)});
    for (int k = ddz.lb(2); k <= ddz.ub(2); ++k) dz(k) = ddz(1, 1, k);
    for (int k = 1; k <= nk; ++k)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i)
          if (ddz(i, j, k) != dz(k)) throw std::runtime_error("the layer depth varies in the horizontal");
    dzq = device(dz);
    rho = device(in.read<3>("rho"));
    prs = device(in.read<3>("p"));
    t = device(in.read<3>("t3d"));
    q = FArray4("q3d", {t.lb(0), t.lb(1), t.lb(2), 1}, {t.ub(0), t.ub(1), t.ub(2), 10});
    for (int n = 0; n < 10; ++n)
      Kokkos::deep_copy(Kokkos::subview(q.view(), Kokkos::ALL, Kokkos::ALL, Kokkos::ALL, n), device(in.read<3>(qn[n])).view());
    out.rain = device(in.read<2>("rainnc", true));     // the second total of a moving grid is not ported
    out.prate = device(in.read<2>("prate"));
    auto alloc = [&](const char* name) {
      return FArray3(name, {t.lb(0), t.lb(1), t.lb(2)}, {t.ub(0), t.ub(1), t.ub(2)});
    };
    if (ref.has("vtc")) {
      FArray3* v[5] = {&out.vtc, &out.vtr, &out.vti, &out.vts, &out.vtg};
      for (int n = 0; n < 5; ++n) *v[n] = alloc(vt[n]);
    }
    if (ref.has("effc")) {
      FArray3* v[6] = {&out.effc, &out.effi, &out.effs, &out.effr, &out.effg, &out.effis};
      for (int n = 0; n < (opt.radopt == 1 ? 6 : 3); ++n) *v[n] = alloc(eff[n]);
    }
  }

  void run(int ncol_block = 0) {
    morrison::Morrison(opt, ni, nj, nk, ncol_block).mp_graupel(dt, dzq, rho, prs, t, q, out);
  }

  std::vector<FieldDiff> compare() const {
    const RoutineDump in(dir + "/in"), ref(dir + "/out");
    std::vector<FieldDiff> all;
    auto add = [&](const std::string& name, int k2, auto&& a, auto&& r, auto&& r0) {
      FieldDiff d;
      d.name = name;
      for (int k = 1; k <= k2; ++k)
        for (int j = 1; j <= nj; ++j)
          for (int i = 1; i <= ni; ++i) {
            const Real x = a(i, j, k), y = r(i, j, k), y0 = r0(i, j, k);
            const double e = std::fabs(double(x) - double(y));
            ++d.n;
            if (std::memcmp(&x, &y, sizeof x) != 0) ++d.ndiff;
            if (y != y0) ++d.nchanged;
            d.max_abs = std::isnan(e) ? INFINITY : std::max(d.max_abs, e);
            d.max_ref = std::max(d.max_ref, std::fabs(double(y)));
            d.rms += e * e;
            d.rms_incr += (double(y) - double(y0)) * (double(y) - double(y0));
          }
      d.rms = std::sqrt(d.rms / double(d.n));
      d.rms_incr = std::sqrt(d.rms_incr / double(d.n));
      all.push_back(d);
    };
    auto zero = [](int, int, int) { return Real(0); };
    add("t3d", nk, t.to_host(), ref.read<3>("t3d"), in.read<3>("t3d"));
    const auto qh = q.to_host();
    for (int n = 0; n < 10; ++n)
      add(qn[n], nk, [&](int i, int j, int k) { return qh(i, j, k, n + 1); }, ref.read<3>(qn[n]), in.read<3>(qn[n]));
    const std::pair<FArray2, const char*> surface[] = {{out.rain, "rainnc"}, {out.prate, "prate"}};
    for (const auto& [a, name] : surface) {
      const FArray<2, HostSpace> h = a.to_host(), r = ref.read<2>(name, true), r0 = in.read<2>(name, true);
      add(name, 1, [&](int i, int j, int) { return h(i, j); }, [&](int i, int j, int) { return r(i, j); },
          [&](int i, int j, int) { return r0(i, j); });
    }
    const FArray3* v[11] = {&out.vtc, &out.vtr, &out.vti, &out.vts, &out.vtg, &out.effc, &out.effi, &out.effs, &out.effr,
                            &out.effg, &out.effis};
    for (int n = 0; n < 11; ++n) {
      const char* name = n < 5 ? vt[n] : eff[n - 5];
      if (v[n]->is_allocated()) add(name, nk, v[n]->to_host(), ref.read<3>(name), zero);
    }
    return all;
  }
};

} // namespace cm1k::testing

#endif
