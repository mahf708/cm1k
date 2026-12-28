#include "driver/cm1k_model.hpp"

#include "driver/cm1k_budget.hpp"
#include "driver/cm1k_nudging.hpp"
#include "driver/cm1k_parcels.hpp"
#include "driver/cm1k_swaths.hpp"
#include "driver/cm1k_time_varying.hpp"
#include "dynamics/cm1k_numdiss.hpp"
#include "microphysics/cm1k_morrison_process.hpp"
#include "microphysics/cm1k_satadj.hpp"
#include "radiation/cm1k_radiation.hpp"
#include "radiation/cm1k_simplerad.hpp"
#include "surface/cm1k_surface.hpp"
#include "turbulence/cm1k_sgs.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <set>
#include <stdexcept>

namespace cm1k {

Model::Model(const Config& c, const Decomp& d) : m_c(c), m_k(Constants::make(c.testcase)), m_d(d), m_time(c) {
  const Bounds b = Bounds::make(d, c.nz);
  m_g.allocate(b);
  m_g.set_spacing(c.dx, c.dy, c.dz);
  m_f.allocate(b);
  m_s.allocate(c, b);
  m_t.allocate(c, b);
  m_dyn = std::make_unique<Dyncore>(m_c, m_k, m_d, m_g, m_f, m_s, m_t);
  register_fields();
}

void Model::register_fields() {
  auto& r = m_fields;
  r.add("ua", m_s.ua, Stagger::U); r.add("va", m_s.va, Stagger::V); r.add("wa", m_s.wa, Stagger::W);
  r.add("u3d", m_s.u3d, Stagger::U); r.add("v3d", m_s.v3d, Stagger::V); r.add("w3d", m_s.w3d, Stagger::W);
  r.add("ppi", m_s.ppi); r.add("tha", m_s.tha); r.add("pp3d", m_s.pp3d); r.add("th3d", m_s.th3d);
  r.add("rho", m_s.rho); r.add("prs", m_s.prs); r.add("rr", m_s.rr); r.add("rf", m_s.rf); r.add("ppx", m_s.ppx);
  r.add("uten1", m_t.uten1, Stagger::U); r.add("vten1", m_t.vten1, Stagger::V); r.add("wten1", m_t.wten1, Stagger::W);
  r.add("thten1", m_t.thten1); r.add("ppten", m_t.ppten);
  if (m_c.use_tke()) {
    r.add("tkea", m_s.tkea, Stagger::W); r.add("tke3d", m_s.tke3d, Stagger::W); r.add("tketen", m_t.tketen, Stagger::W);
  }
  if (m_c.ptype >= 1) {
    r.add("qpten", m_s.qpten); r.add("qtten", m_s.qtten); r.add("qvten", m_s.qvten); r.add("qcten", m_s.qcten);
  }
  for (int n = 1; n <= m_c.numq; ++n) {
    const auto& q = m_c.qname[n - 1];
    r.add("qa_" + q, species(m_s.qa, n)); r.add("q3d_" + q, species(m_s.q3d, n)); r.add("qten_" + q, species(m_t.qten, n));
  }
  for (const auto& a : {m_g.zh, m_g.mh, m_g.rmh, m_g.c1, m_g.c2, m_g.zf, m_g.mf, m_g.rmf, m_g.pi0, m_g.th0, m_g.rho0,
                        m_g.prs0, m_g.thv0, m_g.rth0, m_g.qv0, m_g.qc0, m_g.qi0, m_g.rr0, m_g.rf0, m_g.rrf0, m_g.u0,
                        m_g.v0, m_g.tauh, m_g.taus, m_g.tauf, m_f.wprof, m_f.ufrc, m_f.vfrc, m_f.thfrc, m_f.qvfrc,
                        m_f.ug, m_f.vg})
    r.add(a.label(), a);
  m_core = r.names();
}

std::string Model::dump_dir(const std::string& root, int nstep, const std::string& stage) const {
  return DumpReader::step_dir(root, nstep, stage, m_d.myid);
}

void Model::read_field(const DumpReader& r, const std::string& name, const FArray3& a, Stagger) const {
  const auto h = r.read_host<3>(name);
  // A dump with this rank's extents maps one to one; otherwise it is a one-rank
  // dump of the whole domain, or of a smaller periodic domain that tiles it.
  const bool same = h.ub(0) == a.ub(0) && h.ub(1) == a.ub(1);
  const int extra_i = a.extent(0) - m_d.ni, extra_j = a.extent(1) - m_d.nj;   // halo and stagger
  const int nx0 = h.extent(0) - extra_i, ny0 = h.extent(1) - extra_j;
  if (a.lb(0) != h.lb(0) || a.lb(1) != h.lb(1) || (!same && (nx0 < 1 || ny0 < 1 || m_d.nx % nx0 || m_d.ny % ny0)))
    throw std::runtime_error("cm1k: dump of '" + name + "' does not cover this rank");
  auto source = [same](int i, int offset, int n, int n0) {
    if (same) return i;
    i += offset;
    return n == n0 ? i : ((i - 1) % n0 + n0) % n0 + 1;
  };
  auto m = FArray<3, HostSpace>(Kokkos::create_mirror_view(a.view()), {a.lb(0), a.lb(1), a.lb(2)});
  Kokkos::deep_copy(m.view(), a.view());
  for (int k = std::max(a.lb(2), h.lb(2)); k <= std::min(a.ub(2), h.ub(2)); ++k)
    for (int j = a.lb(1); j <= a.ub(1); ++j)
      for (int i = a.lb(0); i <= a.ub(0); ++i)
        m(i, j, k) = h(source(i, m_d.myi1 - 1, m_d.nx, nx0), source(j, m_d.myj1 - 1, m_d.ny, ny0), k);
  Kokkos::deep_copy(a.view(), m.view());
}

// A column: either dumped as one, or a 3-d array that must not vary in i, j.
void Model::load_column(const DumpReader& r, const std::string& name, const FArray1& a) const {
  auto m = a.to_host();
  const int k1 = a.lb(0), k2 = a.ub(0);
  const auto& lb = r.entry(name).lb;
  const auto& ub = r.entry(name).ub;
  if (lb.back() > k1 || ub.back() < k2)
    throw std::runtime_error("cm1k: dump of '" + name + "' does not have all levels of this column");
  const bool three_d = r.entry(name).lb.size() == 3;
  if (three_d) {
    const auto h = r.read_host<3>(name);
    for (int k = k1; k <= k2; ++k) {
      m(k) = h(1, 1, k);
      for (int j = 1; j <= std::min(m_d.nj, h.ub(1)); ++j)
        for (int i = 1; i <= std::min(m_d.ni, h.ub(0)); ++i)
          if (k >= 1 && k <= m_c.nz && h(i, j, k) != h(1, 1, k))
            throw std::runtime_error("cm1k: base-state or grid array '" + name + "' is not horizontally uniform");
    }
  } else {
    const auto h = r.read_host<1>(name);
    for (int k = k1; k <= k2; ++k) m(k) = h(k);
  }
  Kokkos::deep_copy(a.view(), m.view());
}

void Model::load_dump(const std::string& root, int nstep) {
  const DumpReader r(dump_dir(root, nstep));
  // read_field cannot tell part of a larger run from a small periodic domain
  if (DumpReader::multi_rank(root) &&
      r.decomp() != std::vector<int>{m_d.nodex, m_d.nodey, m_d.myi, m_d.myj, m_d.myi1, m_d.myi2, m_d.myj1, m_d.myj2})
    throw std::runtime_error("cm1k: the dump in '" + root + "' is from several ranks; it can only be read with the same decomposition");
  const DumpReader r0(dump_dir(root, r.has("zh") ? nstep : 0));   // the Fortran dumps columns at step 0 only
  for (const auto& a : {m_g.zh, m_g.mh, m_g.rmh, m_g.c1, m_g.c2, m_g.zf, m_g.mf, m_g.rmf, m_g.pi0, m_g.th0, m_g.rho0,
                        m_g.prs0, m_g.thv0, m_g.rth0, m_g.qv0, m_g.qc0, m_g.qi0, m_g.rr0, m_g.rf0, m_g.rrf0, m_g.u0,
                        m_g.v0, m_g.tauh, m_g.taus, m_g.tauf})
    load_column(r0, a.label(), a);
  for (const auto& a : {m_f.wprof, m_f.ufrc, m_f.vfrc, m_f.thfrc, m_f.qvfrc, m_f.ug, m_f.vg})
  {
    // CM1 has no forcing arrays without large-scale forcing
    if (m_c.testcase == 0 && m_c.lspgrad == 0 && !r.has(a.label()) && !r0.has(a.label())) a.fill(0.0_r);
    else load_column(r.has(a.label()) ? r : r0, a.label(), a);
  }
  for (const char* n : {"ua", "va", "wa", "ppi", "tha", "rho", "prs"}) read_field(r, n, m_fields.f3[n].a, m_fields.f3[n].stag);
  for (const auto& q : m_c.qname) read_field(r, "qa_" + q, m_fields.f3["qa_" + q].a, Stagger::C);
  if (m_c.use_tke()) read_field(r, "tkea", m_s.tkea, Stagger::W);
  // What one step hands to the next besides the state: ppx and the history of
  // the microphysics. The Fortran's state dumps may lack them; they are then in
  // the first stage dump of the next step.
  std::unique_ptr<DumpReader> next;
  auto carried = [&](const std::string& n) {
    const DumpReader* from = &r;
    if (!r.has(n)) {
      if (!next && std::ifstream(dump_dir(root, nstep + 1, "s1") + "/index.txt"))
        next = std::make_unique<DumpReader>(dump_dir(root, nstep + 1, "s1"));
      if (!next || !next->has(n))
        throw std::runtime_error("cm1k: cannot start from step " + std::to_string(nstep) + ": the dump has no " + n);
      from = next.get();
    }
    read_field(*from, n, m_fields.f3[n].a, Stagger::C);
  };
  if (nstep > 0 || r.has("ppx")) carried("ppx");
  else m_s.ppx.deep_copy_from(m_s.ppi);
  if (m_c.ptype >= 1)
    for (const char* n : {"qpten", "qtten", "qvten", "qcten"}) {
      if (nstep > 0) carried(n);
      else m_fields.f3[n].a.fill(0.0_r);
    }
  m_restart.reset(nstep > 0 ? new DumpReader(r) : nullptr);
  // a one-rank dump may be tiled over a larger domain (read_field)
  double tiles = 1.0;
  if (!DumpReader::multi_rank(root)) {
    const auto& e = r.entry("rho");
    const int halo = 2*m_g.b.ngxy;
    tiles = double(m_c.nx)*m_c.ny/(double(e.ub[0]-e.lb[0]+1-halo)*(e.ub[1]-e.lb[1]+1-halo));
  }
  m_saved_time = r.time_control();
  start(r.nstep(), r.mtime(), nstep == 0 ? 0.0 : r.mass1()*tiles);
}

void Model::write_dump(const std::string& root) const {
  if (m_c.fix_water_mass) throw std::runtime_error("cm1k: a state dump does not hold the account of fix_water_mass; write a restart file");
  char rank[32];
  std::snprintf(rank, sizeof rank, "/rank_%04d", m_d.myid);
  DumpWriter w(DumpReader::step_dir(m_d.numprocs > 1 ? root + rank : root, m_nstep), m_nstep, m_mtime);
  char mass[96];
  std::snprintf(mass, sizeof mass, "#mass %.17g %.17g", m_dyn->mass1(), m_dyn->mass2());
  w.comment(mass);
  w.comment("#after_diagnose");
  std::string times = "#time_control";
  for (double v : m_time.pack()) { char x[40]; std::snprintf(x, sizeof x, " %.17g", v); times += x; }
  w.comment(times);
  if (m_d.numprocs > 1) {
    std::string line = "#decomp";
    for (int v : {m_d.nodex, m_d.nodey, m_d.myi, m_d.myj, m_d.myi1, m_d.myi2, m_d.myj1, m_d.myj2}) line += " " + std::to_string(v);
    w.comment(line);
  }
  for (const auto& [n, a] : m_fields.f1) w.write<1>(n, a);
  for (const char* n : {"ua", "va", "wa", "ppi", "tha", "rho", "prs", "ppx"}) w.write<3>(n, m_fields.f3.at(n).a);
  for (const auto& q : m_c.qname) w.write<3>("qa_" + q, m_fields.f3.at("qa_" + q).a);
  if (m_c.use_tke()) w.write<3>("tkea", m_s.tkea);
  if (m_c.ptype >= 1) for (const char* n : {"qpten", "qtten", "qvten", "qcten"}) w.write<3>(n, m_fields.f3.at(n).a);
  for (const auto& p : m_proc) {
    RestartFields r;
    p->restart_fields(r);
    if (!r.dumpable()) throw std::runtime_error("cm1k: dumps cannot hold the scalars of process '" + p->name() + "'; use write_restart()");
    for (const auto& x : r.carried()) {
      if (m_fields.f2.count(x.name)) w.write<3>(x.name, as_level(m_fields.f2.at(x.name)));   // as read_field expects
      else if (m_fields.f3.count(x.name)) w.write<3>(x.name, m_fields.f3.at(x.name).a);   // columns: above
    }
  }
  w.close();
}

void Model::start(int nstep, double mtime, double mass1) {
  if (nstep == 0) m_restart.reset();   // a cold start after load_dump
  m_g.set_extrapolation_weights();
  // Grid and Forcing hold views, so the dynamics sees the new columns, but the
  // extrapolation weights are plain values: rebuild it (freeing the old one
  // first; its work arrays are a quarter of the memory).
  m_dyn.reset();
  m_dyn = std::make_unique<Dyncore>(m_c, m_k, m_d, m_g, m_f, m_s, m_t);
  m_dyn->set_numdiss(m_numdiss);
  m_dyn->initialize(!(mass1 > 0.0));
  if (mass1 > 0.0) m_dyn->set_mass1(mass1);
  m_nstep = nstep;
  m_mtime = mtime;
  m_started = true;
  if (nstep == 0) m_time.start(m_c.adapt_dt == 1 ? m_dyn->courant(m_c.dtl) : 0.0);
  else m_time.restart(mtime, m_saved_time);
  m_saved_time.clear();
  m_from_restart = false;
  for (std::size_t n = 0; n < m_proc.size(); ++n) initialize_process(n);
}

void Model::initialize_process(std::size_t n) {
  const auto before = m_fields.names();
  m_proc[n]->initialize(*this);
  for (const auto& name : m_fields.names()) if (!before.count(name)) m_owned[n].push_back(name);
  if (m_reader) restore_process(*m_proc[n], m_owned[n]);
  else if (restoring()) {      // cm1k's own dump, halos included
    RestartFields r;
    m_proc[n]->restart_fields(r);
    for (const auto& x : r.carried()) {
      if (r.optional(x.name) && !m_restart->has(x.name)) continue;
      if (m_fields.f1.count(x.name)) load_column(*m_restart, x.name, m_fields.f1.at(x.name));
      else if (m_fields.f2.count(x.name)) read_field(*m_restart, x.name, as_level(m_fields.f2.at(x.name)), Stagger::C);
      else read_field(*m_restart, x.name, m_fields.f3.at(x.name).a, m_fields.f3.at(x.name).stag);
    }
  }
}

void Model::add(std::unique_ptr<Process> p) {
  if (m_from_restart) throw std::runtime_error("cm1k: add process '" + p->name() + "' before load_restart()");
  m_proc.push_back(std::move(p));
  m_owned.emplace_back();
  if (m_started) initialize_process(m_proc.size() - 1);
  m_complete = false;
}

void Model::add_default_processes(bool keep_sgs_terms, bool cn2) {
  // solve1.F adds radiative heating before the sub-grid terms. Radiation reads
  // the effective radii and the surface temperature, also at the start.
  if (m_c.ptype == 0) add(std::make_unique<PositiveVapor>());
  if (m_c.ptype == 5) add(std::make_unique<MorrisonProcess>());
  if (m_c.ptype == 6) add(std::make_unique<SaturationAdjustment>());
  if (m_c.bbc == 3) add(std::make_unique<Surface>());
  if (m_c.idiss == 1) add(std::make_unique<DissipativeHeating>());
  if (m_c.radopt == 2) add(std::make_unique<Radiation>());
  if (m_c.use_sgs()) add(std::make_unique<Sgs>(keep_sgs_terms || cn2));
  if (m_c.testcase == 4 || m_c.testcase == 5) add(std::make_unique<SimpleRadiation>());
  if (m_c.testcase >= 1 || m_c.lsforce_tv || m_c.radheat_tv) add(std::make_unique<LargeScaleForcing>());
  if (m_c.nudging.on) add(std::make_unique<Nudging>());
  if (m_c.lsforce_tv || m_c.lsnudge_tv || m_c.ps_tv || m_c.radheat_tv) add(std::make_unique<TimeVaryingForcing>());
  if (m_c.parcels.on) add(std::make_unique<Parcels>());
  if (!m_c.swaths.empty()) add(std::make_unique<Swaths>());
  if (cn2) {
    auto n = std::make_unique<NumDiss>();
    m_numdiss = n.get();
    add(std::move(n));
  }
  if (m_c.budgets) {
    auto b = std::make_unique<Budget>();
    m_budget = b.get();
    add(std::move(b));
  }
}

void Model::require_complete() const {
  auto need = [&](const std::string& role, const std::string& why) {
    for (const auto& p : m_proc) if (p->role() == role) return;
    throw std::runtime_error("cm1k: " + why + " needs a '" + role + "' process, and none is registered");
  };
  if (m_c.lsforce_tv || m_c.lsnudge_tv || m_c.ps_tv || m_c.radheat_tv) need("time_varying_forcing", "do_lsforce_tv, do_lsnudge_tv, do_ps_tv or do_radheat_tv");
  if (m_c.lsforce_tv || m_c.radheat_tv) need("large_scale_forcing", "do_lsforce_tv or do_radheat_tv");
  if (m_c.use_sgs()) need("sgs", "sgsmodel = " + std::to_string(m_c.sgsmodel));
  if (m_c.bbc == 3) need("surface", "bbc = 3");
  if (m_c.radopt >= 1) need("radiation", "radopt = " + std::to_string(m_c.radopt));
  if (m_c.testcase == 4 || m_c.testcase == 5) need("radiation", "testcase = " + std::to_string(m_c.testcase));
  if (m_c.ptype >= 1) need("microphysics", "ptype = " + std::to_string(m_c.ptype));
}

namespace {
// a named part of the step for profilers (Kokkos Tools, nsys)
struct Region {
  explicit Region(const std::string& name) { Kokkos::Profiling::pushRegion(name); }
  ~Region() { Kokkos::Profiling::popRegion(); }
  Region(const Region&) = delete;
  Region& operator=(const Region&) = delete;
};
} // namespace

void Model::step() {
  if (!m_started) throw std::runtime_error("cm1k: step() before start() or load_dump()");
  if (!m_complete) { require_complete(); m_complete = true; }
  Region step("step");
  m_nstep += 1;
  const Real dt = m_time.dt();
  m_time.begin_step(m_mtime);
  if (m_budget) m_budget->begin(*this);
  for (auto& p : m_proc) p->prepare(*this);
  { Region r("begin_tendencies");
    m_dyn->begin_tendencies();
    if (m_c.use_tke()) m_t.tketen.fill(0.0_r); }
  if (m_budget) m_budget->tendencies(*this, "");
  for (auto& p : m_proc) {
    { Region r(p->name() + ":tendencies"); p->add_tendencies(*this); }
    if (m_budget && p->role() != "microphysics" && p->role() != "surface" && p->role() != "output") m_budget->tendencies(*this, p->name());
  }
  { Region r("dynamics"); m_dyn->end_tendencies(dt); m_dyn->advance(dt, m_time.nsound()); }
  if (m_budget) m_budget->state(*this, Budget::Dyn);
  for (auto& p : m_proc) { Region r(p->name() + ":adjust"); p->adjust(*this); }
  if (m_budget) { m_budget->state(*this, Budget::Mp); m_budget->end(*this); }
  { Region r("finish"); m_dyn->finish(dt); }
  m_mtime += m_time.dbldt();
  for (auto& p : m_proc) { Region r(p->name() + ":diagnose"); p->diagnose(*this); }
  if (m_time.adaptive()) m_time.end_step(m_mtime, m_dyn->courant(dt), diffusion_number(dt));
  else m_time.end_step(m_mtime, 0.0, 0.0);
}

double Model::diffusion_number(Real dt) const {
  if (!m_fields.f3.count("kmh")) {   // no sub-grid scheme: CM1 keeps its initial values
    const double k = std::max(m_c.viscosity, m_c.viscosity/m_c.pr_num), a = k*dt*m_g.rdx*m_g.rdx, b = k*dt*m_g.rdy*m_g.rdy;
    return std::sqrt(a*a+b*b);
  }
  const int ni = m_g.b.ni, nj = m_g.b.nj, nk = m_g.b.nk;
  const auto kmh = m_fields.f3.at("kmh").a, khh = m_fields.f3.at("khh").a, kmv = m_fields.f3.at("kmv").a;
  const Real dtdx = dt*m_g.rdx*m_g.rdx, dtdy = dt*m_g.rdy*m_g.rdy;
  double ks = 0;
  Kokkos::parallel_reduce("diffusion_number", box3(1, ni, 1, nj, 2, nk), KOKKOS_LAMBDA(int i, int j, int k, double& m) {
    const Real x = Kokkos::fmax(Kokkos::fmax(kmh(i, j, k), khh(i, j, k)), kmv(i, j, k));
    const Real a = x*dtdx, b = x*dtdy;
    double s = Kokkos::sqrt( a*a+b*b );
    const Real all = kmh(i, j, k)+khh(i, j, k)+kmv(i, j, k);
    if (all != all) s = Kokkos::Experimental::infinity_v<double>;   // fmax drops a NaN
    if (s > m) m = s;
  }, Kokkos::Max<double>(ks));
  return allreduce_max(m_d, ks);
}

std::string Model::nonfinite() const {
  std::vector<std::string> names{"ua", "va", "wa", "ppi", "tha", "rho", "prs"};
  for (const auto& q : m_c.qname) names.push_back("qa_" + q);
  if (m_c.use_tke()) names.push_back("tkea");
  const auto& b = m_g.b;
  std::vector<double> bad;
  for (const auto& n : names) {
    const auto a = m_fields.f3.at(n).a;
    double count = 0;
    Kokkos::parallel_reduce("nonfinite", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k, double& c) {
      const Real x = a(i, j, k);
      if (!(x-x == 0.0_r)) c += 1;
    }, count);
    bad.push_back(count);
  }
#ifdef CM1K_HAVE_MPI
  if (m_d.numprocs > 1) MPI_Allreduce(MPI_IN_PLACE, bad.data(), int(bad.size()), MPI_DOUBLE, MPI_SUM, m_d.comm);
#endif
  std::string out;
  for (std::size_t n = 0; n < names.size(); ++n)
    if (bad[n] > 0) out += (out.empty() ? "" : ", ") + names[n] + " (" + std::to_string((long long)bad[n]) + " points)";
  return out;
}

std::uint64_t Model::checksum() const {
  std::vector<std::string> names{"ua", "va", "wa", "ppi", "tha", "rho", "prs"};
  for (const auto& q : m_c.qname) names.push_back("qa_" + q);
  if (m_c.use_tke()) names.push_back("tkea");
  const auto& b = m_g.b;
  std::uint64_t total = 0, seed = 0;
  for (const auto& n : names) {
    const auto a = m_fields.f3.at(n).a;
    const int i0 = m_d.myi1 - 1, j0 = m_d.myj1 - 1;
    const std::uint64_t nx = m_d.nx, ny = m_d.ny, s0 = ++seed << 40;
    std::uint64_t h = 0;
    Kokkos::parallel_reduce("checksum", box3(1, b.ni, 1, b.nj, 1, b.nk), KOKKOS_LAMBDA(int i, int j, int k, std::uint64_t& sum) {
      std::uint64_t x = Kokkos::bit_cast<std::uint64_t>(double(a(i, j, k)));
      x ^= (s0 + std::uint64_t(i0 + i) + nx * (std::uint64_t(j0 + j) + ny * std::uint64_t(k))) * 0x9E3779B97F4A7C15ull;
      x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;   // splitmix64
      x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
      sum += x ^ (x >> 31);
    }, h);
    total += h;
  }
#ifdef CM1K_HAVE_MPI
  if (m_d.numprocs > 1) MPI_Allreduce(MPI_IN_PLACE, &total, 1, MPI_UINT64_T, MPI_SUM, m_d.comm);
#endif
  return total;
}

//---------------------------------------------------------------------------

void subsidence_at(Model& m, double mtime) {
  if (m.config().testcase != 16 || !(mtime > 0.0)) return;
  const auto& gr = m.grid();
  const int nk = gr.b.nk;
  const auto wprof = m.forcing().wprof, prs0 = gr.prs0, rf0 = gr.rf0, zh = gr.zh, zf = gr.zf;
  const Real g = m.constants().g, cgs1 = gr.cgs1, cgs2 = gr.cgs2, cgs3 = gr.cgs3;
  const Real rate = 1.84e-6_r*(1.0_r-Real(mtime)/518400.0_r);
  Kokkos::parallel_for("subsidence", Kokkos::RangePolicy<ExeSpace>(1, nk + 2), KOKKOS_LAMBDA(int k) {
    if (k == 1 || k == nk + 1) { wprof(k) = 0.0_r; return; }
    const Real prs_sfc = cgs1*prs0(1)+cgs2*prs0(2)+cgs3*prs0(3);
    const Real c2 = (zf(k)-zh(k - 1))/(zh(k)-zh(k - 1));
    const Real p = (1.0_r-c2)*prs0(k - 1)+c2*prs0(k);
    const Real omega = Kokkos::min(rate*(prs_sfc-p), 0.0180_r);     // Pa/s
    wprof(k) = omega/(-rf0(k)*g);
  });
}

void LargeScaleForcing::add_tendencies(Model& m) {
  subsidence_at(m, m.mtime());
  const auto& b = m.grid().b;
  const int ni = b.ni, nj = b.nj, nk = b.nk, nqv = m.config().nqv;
  const auto uten1 = m.ten().uten1, vten1 = m.ten().vten1, thten1 = m.ten().thten1;
  const auto qten = m.ten().qten;
  const auto ufrc = m.forcing().ufrc, vfrc = m.forcing().vfrc, thfrc = m.forcing().thfrc, qvfrc = m.forcing().qvfrc;
  Kokkos::parallel_for("ls_forcing", box3(1, ni + 1, 1, nj + 1, 1, nk), KOKKOS_LAMBDA(int i, int j, int k) {
    if (j <= nj) uten1(i, j, k) = uten1(i, j, k)+ufrc(k);
    if (i <= ni) vten1(i, j, k) = vten1(i, j, k)+vfrc(k);
    if (i <= ni && j <= nj) {
      thten1(i, j, k) = thten1(i, j, k)+thfrc(k);
      qten(i, j, k, nqv) = qten(i, j, k, nqv)+qvfrc(k);
    }
  });
}

void PositiveVapor::adjust(Model& m) { clip_column_mass(m, m.config().nqv, 0.0_r); }

void clip_column_mass(Model& m, int n, Real qmin) {
  const auto& b = m.grid().b;
  const int nk = b.nk;
  const auto rho = m.state().rho, q = species(m.state().q3d, n);
  Kokkos::parallel_for("pdefq", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) {
    double t1 = 0.0, t2 = 0.0;
    for (int k = 1; k <= nk; ++k) {
      t1 = t1+double(rho(i, j, k)*q(i, j, k));
      if (q(i, j, k) < qmin) q(i, j, k) = 0.0_r;
      t2 = t2+double(rho(i, j, k)*q(i, j, k));
    }
    double t3 = (t1+1.0e-20)/(t2+1.0e-20);
    if (t3 < 0.0) t3 = 1.0;
    for (int k = 1; k <= nk; ++k) q(i, j, k) = Real(t3*double(q(i, j, k)));
  });
}

} // namespace cm1k
