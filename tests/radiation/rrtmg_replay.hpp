#ifndef CM1K_RRTMG_REPLAY_HPP
#define CM1K_RRTMG_REPLAY_HPP

// Runs RRTMG on the Fortran's own inputs (<step dir>/in) and compares every
// output with what RRTMG_LWRAD and RRTMG_SWRAD returned (<step dir>/lw, sw).
#include "radiation/cm1k_rrtmg.hpp"
#include "routine_dump.hpp"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace cm1k::testing {

struct FluxDiff {
  std::string name;
  size_t n = 0, ndiff = 0;                    // values, values with other bits
  double max_abs = 0, max_ref = 0, rms = 0, rms_ref = 0, mean = 0;
  double rel() const { return max_ref > 0 ? max_abs/max_ref : max_abs; }
  double rel_rms() const { return rms_ref > 0 ? rms/rms_ref : rms; }
};

struct RrtmgCase {
  std::string dir;
  int nk = 0;
  Real solcon = 0;
  rrtmg::Rrtmg::Options opt;
  rrtmg::LwOutput lw;
  rrtmg::SwOutput sw;
  std::vector<std::pair<const char*, FArray3>> in3;
  std::vector<std::pair<const char*, FArray2>> in2;
  std::vector<Real> pbg, tbg, qbg;

  template <int R> static FArray<R> device(const FArray<R, HostSpace>& h) {
    std::array<int, R> lb, ub;
    for (int d = 0; d < R; ++d) { lb[d] = h.lb(d); ub[d] = h.ub(d); }
    FArray<R> a(h.label(), lb, ub);
    a.deep_copy_from(h);
    return a;
  }
  FArray3 get3(const std::string& n) const {
    for (const auto& [k, a] : in3) if (n == k) return a;
    throw std::runtime_error("no " + n);
  }
  FArray2 get2(const std::string& n) const {
    for (const auto& [k, a] : in2) if (n == k) return a;
    throw std::runtime_error("no " + n);
  }
  std::vector<std::pair<const char*, FArray3*>> lw3() { return {{"lwten", &lw.lwten}, {"lwtenc", &lw.lwtenc}}; }
  std::vector<std::pair<const char*, FArray3*>> sw3() { return {{"swten", &sw.swten}, {"swtenc", &sw.swtenc}}; }
  std::vector<std::pair<const char*, FArray2*>> lw2() {
    return {{"lwupt", &lw.lwupt}, {"lwuptc", &lw.lwuptc}, {"lwdnt", &lw.lwdnt}, {"lwdntc", &lw.lwdntc}, {"lwupb", &lw.lwupb},
            {"lwupbc", &lw.lwupbc}, {"lwdnb", &lw.lwdnb}, {"lwdnbc", &lw.lwdnbc}, {"glw", &lw.glw}, {"olr", &lw.olr}, {"lwcf", &lw.lwcf}};
  }
  std::vector<std::pair<const char*, FArray2*>> sw2() {
    return {{"swupt", &sw.swupt}, {"swuptc", &sw.swuptc}, {"swdnt", &sw.swdnt}, {"swdntc", &sw.swdntc}, {"swupb", &sw.swupb},
            {"swupbc", &sw.swupbc}, {"swdnb", &sw.swdnb}, {"swdnbc", &sw.swdnbc}, {"gsw", &sw.gsw}, {"swcf", &sw.swcf},
            {"swddir", &sw.swddir}, {"swddni", &sw.swddni}, {"swddif", &sw.swddif}, {"swdownc", &sw.swdownc},
            {"swddnic", &sw.swddnic}, {"swddirc", &sw.swddirc}};
  }

  explicit RrtmgCase(const std::string& step_dir) : dir(step_dir) {
    const RoutineDump in(dir + "/in");
    opt.ni = in.geti("ni"); opt.nj = in.geti("nj"); opt.nk = nk = in.geti("nk");
    opt.g = in.getr("g"); opt.p_top = in.getr("p_top"); opt.year = in.geti("yr");
    solcon = in.getr("solcon");
    for (const char* n : {"has_reqc", "has_reqi", "has_reqs", "icloud"})
      if (in.geti(n) != 1) throw std::runtime_error(std::string(n) + " /= 1");
    for (const char* n : {"p8w", "t8w", "p3d", "t3d", "cldfra", "qv", "qc", "qi", "qs", "effc", "effi", "effs"})
      in3.emplace_back(n, device(in.read<3>(n)));
    for (const char* n : {"tsk", "emiss", "albd", "xland", "coszen"}) in2.emplace_back(n, device(in.read<2>(n)));
    if (in.geti("nbg") > 0) {
      const std::pair<const char*, std::vector<Real>*> bg[] = {{"pbg", &pbg}, {"tbg", &tbg}, {"qbg", &qbg}};
      for (const auto& [n, v] : bg) {
        const auto h = in.read<1>(n);
        for (int k = h.lb(0); k <= h.ub(0); ++k) v->push_back(h(k));
      }
    }
    const FArray3 a = in3[0].second;
    for (auto list : {lw3(), sw3()})
      for (auto& [n, p] : list) *p = FArray3(n, {a.lb(0), a.lb(1), a.lb(2)}, {a.ub(0), a.ub(1), a.ub(2)});
    for (auto list : {lw2(), sw2()})
      for (auto& [n, p] : list) *p = FArray2(n, {a.lb(0), a.lb(1)}, {a.ub(0), a.ub(1)});
  }

  rrtmg::Rrtmg make(const std::string& data_dir, int ncol = 0) {
    opt.data_dir = data_dir;
    opt.ncol = ncol;
    rrtmg::Rrtmg r(opt, Decomp::serial(opt.ni, opt.nj));
    r.set_background(pbg, tbg, qbg);
    return r;
  }

  void run(const rrtmg::Rrtmg& r, const rrtmg::Rrtmg::Loader& done = {}, const rrtmg::Rrtmg::Seeds& seeds = {}) {
    const auto p8w = get3("p8w"), t8w = get3("t8w"), p3d = get3("p3d"), t3d = get3("t3d"), cldfra = get3("cldfra"),
               qv = get3("qv"), qc = get3("qc"), qi = get3("qi"), qs = get3("qs"), effc = get3("effc"), effi = get3("effi"),
               effs = get3("effs");
    const auto tsk = get2("tsk"), emiss = get2("emiss"), albd = get2("albd"), xland = get2("xland"), coszen = get2("coszen");
    r.run(solcon, [=](const rrtmg::Columns& x) {
      Kokkos::parallel_for("load", Kokkos::RangePolicy<ExeSpace>(0, x.n), KOKKOS_LAMBDA(int c) {
        const int i = x.i(c), j = x.j(c);
        for (int k = 1; k <= x.nk + 1; ++k) { x.p8w(c, k) = p8w(i, j, k); x.t8w(c, k) = t8w(i, j, k); }
        for (int k = 1; k <= x.nk; ++k) {
          x.p3d(c, k) = p3d(i, j, k); x.t3d(c, k) = t3d(i, j, k); x.cldfra(c, k) = cldfra(i, j, k);
          x.qv(c, k) = qv(i, j, k); x.qc(c, k) = qc(i, j, k); x.qi(c, k) = qi(i, j, k); x.qs(c, k) = qs(i, j, k);
          x.effc(c, k) = effc(i, j, k); x.effi(c, k) = effi(i, j, k); x.effs(c, k) = effs(i, j, k);
        }
        x.tsk(c) = tsk(i, j); x.emiss(c) = emiss(i, j); x.albd(c) = albd(i, j); x.xland(c) = xland(i, j);
        x.coszen(c) = coszen(i, j);
      });
    }, lw, sw, done, seeds);
    Kokkos::fence();
  }

  std::vector<FluxDiff> compare() {
    std::vector<FluxDiff> all;
    auto add = [&](const std::string& name, int k2, auto&& a, auto&& r) {
      FluxDiff d;
      d.name = name;
      for (int k = 1; k <= k2; ++k)
        for (int j = 1; j <= opt.nj; ++j)
          for (int i = 1; i <= opt.ni; ++i) {
            const Real x = a(i, j, k), y = r(i, j, k);
            const double e = double(x) - double(y);
            ++d.n;
            if (!(x == y)) ++d.ndiff;
            d.max_abs = std::isnan(e) ? INFINITY : std::max(d.max_abs, std::fabs(e));
            d.max_ref = std::max(d.max_ref, std::fabs(double(y)));
            d.rms += e*e;
            d.rms_ref += double(y)*double(y);
            d.mean += e;
          }
      d.rms = std::sqrt(d.rms/double(d.n));
      d.rms_ref = std::sqrt(d.rms_ref/double(d.n));
      d.mean /= double(d.n);
      all.push_back(d);
    };
    auto group = [&](const std::string& which, auto list3, auto list2) {
      const RoutineDump ref(dir + "/" + which);
      for (auto& [n, p] : list3) add(n, nk, p->to_host(), ref.read<3>(n));
      for (auto& [n, p] : list2) {
        const FArray<2, HostSpace> h = p->to_host(), r = ref.read<2>(n);
        add(n, 1, [&](int i, int j, int) { return h(i, j); }, [&](int i, int j, int) { return r(i, j); });
      }
    };
    group("lw", lw3(), lw2());
    group("sw", sw3(), sw2());
    return all;
  }
};

} // namespace cm1k::testing

#endif
