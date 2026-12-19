#include "driver/cm1k_model.hpp"

#include "microphysics/cm1k_morrison_process.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cm1k {

Model::Model(const Config& c, const Decomp& d) : m_c(c), m_k(Constants::make(c.testcase)), m_d(d) {
  const Bounds b = Bounds::make(d, c.nz);
  m_g.allocate(b);
  m_g.set_spacing(c.dx, c.dy, c.dz);
  m_f.allocate(b);
  m_s.allocate(c, b);
  m_t.allocate(c, b);
  m_dyn = std::make_unique<Dyncore>(m_c, m_k, m_d, m_g, m_f, m_s, m_t);
  m_dt = c.dtl;
  m_nsound = acoustic_steps(c.dx, c.dy, double(c.dtl));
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
  const DumpReader r0(dump_dir(root, 0));        // columns are dumped at step 0 only
  for (const auto& a : {m_g.zh, m_g.mh, m_g.rmh, m_g.c1, m_g.c2, m_g.zf, m_g.mf, m_g.rmf, m_g.pi0, m_g.th0, m_g.rho0,
                        m_g.prs0, m_g.thv0, m_g.rth0, m_g.qv0, m_g.qc0, m_g.qi0, m_g.rr0, m_g.rf0, m_g.rrf0, m_g.u0,
                        m_g.v0, m_g.tauh, m_g.taus, m_g.tauf})
    load_column(r0, a.label(), a);
  for (const auto& a : {m_f.wprof, m_f.ufrc, m_f.vfrc, m_f.thfrc, m_f.qvfrc, m_f.ug, m_f.vg})
    load_column(r.has(a.label()) ? r : r0, a.label(), a);
  for (const char* n : {"ua", "va", "wa", "ppi", "tha", "rho", "prs"}) read_field(r, n, m_fields.f3[n].a, m_fields.f3[n].stag);
  for (const auto& q : m_c.qname) read_field(r, "qa_" + q, m_fields.f3["qa_" + q].a, Stagger::C);
  if (m_c.use_tke()) read_field(r, "tkea", m_s.tkea, Stagger::W);
  if (r.has("ppx")) read_field(r, "ppx", m_s.ppx, Stagger::C);
  else if (nstep == 0) m_s.ppx.deep_copy_from(m_s.ppi);
  else throw std::runtime_error("cm1k: cannot start from step " + std::to_string(nstep) + ": the dump has no ppx");
  if (m_c.ptype >= 1)   // history of the microphysics, used by the next step
    for (const char* n : {"qpten", "qtten", "qvten", "qcten"}) {
      if (nstep > 0) read_field(r, n, m_fields.f3[n].a, Stagger::C);
      else m_fields.f3[n].a.fill(0.0_r);
    }
  start(r.nstep(), r.mtime(), nstep == 0 ? 0.0 : r.mass1());
}

void Model::start(int nstep, double mtime, double mass1) {
  m_g.set_extrapolation_weights();
  // Grid and Forcing hold views, so the dynamics sees the new columns, but the
  // extrapolation weights are plain values: rebuild it (freeing the old one
  // first; its work arrays are a quarter of the memory).
  m_dyn.reset();
  m_dyn = std::make_unique<Dyncore>(m_c, m_k, m_d, m_g, m_f, m_s, m_t);
  m_dyn->initialize(!(mass1 > 0.0));
  if (mass1 > 0.0) m_dyn->set_mass1(mass1);
  m_nstep = nstep;
  m_mtime = mtime;
  m_started = true;
  for (auto& p : m_proc) p->initialize(*this);
}

void Model::add(std::unique_ptr<Process> p) {
  if (m_started) p->initialize(*this);
  m_proc.push_back(std::move(p));
  m_complete = false;
}

void Model::add_default_processes() {
  if (m_c.testcase >= 1) add(std::make_unique<LargeScaleForcing>());
  if (m_c.ptype == 0) add(std::make_unique<PositiveVapor>());
  if (m_c.ptype == 5) add(std::make_unique<MorrisonProcess>());
}

void Model::require_complete() const {
  auto need = [&](const std::string& role, const std::string& why) {
    for (const auto& p : m_proc) if (p->role() == role) return;
    throw std::runtime_error("cm1k: " + why + " needs a '" + role + "' process, and none is registered");
  };
  if (m_c.use_tke()) need("sgs", "sgsmodel = " + std::to_string(m_c.sgsmodel));
  if (m_c.bbc == 3) need("surface", "bbc = 3");
  if (m_c.radopt >= 1) need("radiation", "radopt = " + std::to_string(m_c.radopt));
  if (m_c.ptype >= 1) need("microphysics", "ptype = " + std::to_string(m_c.ptype));
}

void Model::step() {
  if (!m_started) throw std::runtime_error("cm1k: step() before start() or load_dump()");
  if (!m_complete) { require_complete(); m_complete = true; }
  m_nstep += 1;
  m_dyn->begin_tendencies();
  if (m_c.use_tke()) m_t.tketen.fill(0.0_r);
  for (auto& p : m_proc) p->add_tendencies(*this);
  m_dyn->end_tendencies(m_dt);
  m_dyn->advance(m_dt, m_nsound);
  for (auto& p : m_proc) p->adjust(*this);
  m_dyn->finish(m_dt);
  m_mtime += double(m_dt);
  for (auto& p : m_proc) p->diagnose(*this);
}

//---------------------------------------------------------------------------

void LargeScaleForcing::add_tendencies(Model& m) {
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

void PositiveVapor::adjust(Model& m) {
  const auto& b = m.grid().b;
  const int nk = b.nk;
  const auto rho = m.state().rho, q = species(m.state().q3d, m.config().nqv);
  Kokkos::parallel_for("pdefq", box2(1, b.ni, 1, b.nj), KOKKOS_LAMBDA(int i, int j) {
    double t1 = 0.0, t2 = 0.0;
    for (int k = 1; k <= nk; ++k) {
      t1 = t1+double(rho(i, j, k)*q(i, j, k));
      if (q(i, j, k) < 0.0_r) q(i, j, k) = 0.0_r;
      t2 = t2+double(rho(i, j, k)*q(i, j, k));
    }
    double t3 = (t1+1.0e-20)/(t2+1.0e-20);
    if (t3 < 0.0) t3 = 1.0;
    for (int k = 1; k <= nk; ++k) q(i, j, k) = Real(t3*double(q(i, j, k)));
  });
}

} // namespace cm1k
