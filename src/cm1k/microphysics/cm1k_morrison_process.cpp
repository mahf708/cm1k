#include "microphysics/cm1k_morrison_process.hpp"

#include "driver/cm1k_model.hpp"

namespace cm1k {

void MorrisonProcess::initialize(Model& m) {
  const auto& c = m.config();
  const auto& g = m.grid();
  const auto& b = g.b;
  if (!m_dzq.is_allocated()) m_dzq = FArray1("morrison_dzq", {b.kb}, {b.ke});
  const auto dzq = m_dzq, rmh = g.rmh;
  const Real dz = g.dz;
  Kokkos::parallel_for("morrison_dzq", Kokkos::RangePolicy<ExeSpace>(1, b.nk + 1),
                       KOKKOS_LAMBDA(int k) { dzq(k) = dz*rmh(k); });
  // cm1.F; the radiation reads the radii before the first step
  const Real radius = c.radopt == 2 ? 25.0e-6_r : 25.0_r;
  if (m_scheme) {   // start() again
    if (m.nstep() == 0) {
      m_out.rain.fill(0.0_r);
      m_out.prate.fill(0.0_r);
      if (m_out.rain2.is_allocated()) m_out.rain2.fill(0.0_r);
      for (const auto* a : {&m_out.effc, &m_out.effi, &m_out.effs, &m_out.effr, &m_out.effg, &m_out.effis})
        if (a->is_allocated()) a->fill(radius);
    }
    return;
  }
  morrison::Options o;
  o.ihail = c.ihail;
  o.irain = c.irain;
  o.rain_fall = c.rain_fall;
  o.rain_vent = c.rain_vent;
  o.ndcnst = c.ndcnst;
  o.radopt = c.radopt;
  o.fix_clip_water = c.fix_clip_water;
  o.fix_rounding = c.fix_mp_rounding;
  o.rd = m.constants().rd;
  o.cp = m.constants().cp;
  o.lognormal_droplets = c.testcase == 5 || c.drop_law == 1;
  o.drop_fall = c.drop_fall;
  o.auto_fac = c.auto_fac;
  o.auto_nd = c.auto_nd;
  m_scheme = std::make_unique<morrison::Morrison>(o, b.ni, b.nj, b.nk);

  m_out.rain = FArray2("rain", {b.ib, b.jb}, {b.ie, b.je});
  m_out.prate = FArray2("prate", {b.ib, b.jb}, {b.ie, b.je});
  m.fields().add("rain", m_out.rain);
  m.fields().add("prate", m_out.prate);
  if (c.imove == 1 && c.output_rain >= 1) {
    m_out.rain2 = FArray2("rain2", {b.ib, b.jb}, {b.ie, b.je});
    m.fields().add("rain2", m_out.rain2);
    m_mover = SurfaceMover(m, {10.0_r});
  }
  if (c.fallvel) {
    const std::vector<std::pair<const char*, FArray3*>> speeds{{"vtc", &m_out.vtc}, {"vtr", &m_out.vtr}, {"vti", &m_out.vti}, {"vts", &m_out.vts}, {"vtg", &m_out.vtg}};
    for (const auto& [n, a] : speeds) {
      *a = FArray3(n, {b.ib, b.jb, b.kb}, {b.ie, b.je, b.ke});
      m.fields().add(n, *a);
    }
  }
  if (c.radopt >= 1) {
    const std::pair<const char*, FArray3*> eff[] = {{"effc", &m_out.effc}, {"effi", &m_out.effi}, {"effs", &m_out.effs},
                                                    {"effr", &m_out.effr}, {"effg", &m_out.effg}, {"effis", &m_out.effis}};
    for (const auto& [n, a] : eff) {
      if (c.radopt != 1 && (a == &m_out.effr || a == &m_out.effg || a == &m_out.effis)) continue;
      *a = FArray3(n, {b.ib, b.jb, b.kb}, {b.ie, b.je, b.ke});
      a->fill(radius);
      m.fields().add(n, *a);
    }
  }
}

// prate and the effective radii are set anew in every step, but output and
// radiation may read them before that.
void MorrisonProcess::restart_fields(RestartFields& r) {
  r.carry("rain");
  r.carry("prate");
  if (m_out.rain2.is_allocated()) r.carry("rain2");
  for (const auto* a : {&m_out.effc, &m_out.effi, &m_out.effs, &m_out.effr, &m_out.effg, &m_out.effis})
    if (a->is_allocated()) r.carry(a->label());
  for (const auto* a : {&m_out.vtc, &m_out.vtr, &m_out.vti, &m_out.vts, &m_out.vtg})      // for output only
    if (a->is_allocated()) r.optional_carry(a->label());
}

void MorrisonProcess::adjust(Model& m) {
  const auto& s = m.state();
  const morrison::SubcloudHomog homog{&m.decomp(), m.grid().zh, m.config().homog_vapour, m.config().fix_homog_means};
  m_scheme->driver(m.dt(), m.grid().pi0, m.grid().th0, m_dzq, s.rho, s.prs, s.pp3d, s.th3d, s.q3d, m_out,
                   m.config().subcloud_homog ? &homog : nullptr);
  if (m_mover.active()) m_mover.move(m, {m_out.rain2});   // solve3.F
}

} // namespace cm1k
