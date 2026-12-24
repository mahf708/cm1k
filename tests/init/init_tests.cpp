#include "cm1k_testing.hpp"

#include "driver/cm1k_diag.hpp"
#include "driver/cm1k_time_control.hpp"
#include "init/cm1k_init.hpp"
#include "init/cm1k_random.hpp"

#include <limits>
#include <catch2/catch.hpp>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

using namespace cm1k;

namespace {
// BOMEX sounding and forcing, dynamics only, warm bubble and random numbers.
Namelist bomex(int nx, int ny, int nz) {
  Namelist nl = testing::dry_case(nx, ny, nz);
  for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"testcase", "3"}, {"isnd", "19"}, {"iwnd", "9"}, {"iinit", "1"},
                             {"irandp", "1"}, {"iorigin", "2"}, {"ibalance", "0"}, {"stretch_z", "0"}, {"icor", "1"}, {"lspgrad", "2"}, {"fcor", "0.376e-4"}})
    nl.set(k, v);
  return nl;
}
} // namespace

TEST_CASE("Random numbers are gfortran's", "[init]") {
  // bits printed by gfortran 14.3: real(4) random_number after init3d.F's seed
  // (the first draw, 3F1EEAFE, is made by init3d.F itself)
#ifndef CM1K_DOUBLE_PRECISION
  FortranRandom r;
  for (std::uint32_t bits : {0x3F3585EDu, 0x3F28FBEFu, 0x3CE494E0u, 0x3E44B9DCu})
    REQUIRE(Kokkos::bit_cast<std::uint32_t>(r.next()) == bits);
#endif
  // skipping is the same as drawing
  FortranRandom a, b;
  const FortranRandom::Jump j(1237);
  for (int n = 0; n < 2 * 1237; ++n) a.next_bits();
  b.skip(j);
  b.skip(1237);
  REQUIRE(a.position() == b.position());
  REQUIRE(a.next_bits() == b.next_bits());
}

TEST_CASE("Stretched grid reaches its top and checks its options", "[init]") {
  Namelist nl = bomex(8, 8, 56);
  for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"stretch_z", "1"}, {"ztop", "2980.0"}, {"str_bot", "1000.0"}, {"str_top", "2500.0"},
                             {"dz_bot", "40.0"}, {"dz_top", "80.0"}})
    nl.set(k, v);
  const Config c = Config::from_namelist(nl);
  Grid g;
  g.allocate(Bounds::make(Decomp::serial(8, 8), c.nz));
  g.set_spacing(c.dx, c.dy, c.dz);
  init_vertical_grid(InitConfig::from_namelist(nl, c), g);
  const auto zf = g.zf.to_host();
  REQUIRE(zf(1) == 0.0_r);
  REQUIRE(double(zf(2)) == Approx(40.0));
  REQUIRE(double(zf(57)) == Approx(2980.0));
  nl.set("str_top", "2400.0");
  REQUIRE_THROWS(init_vertical_grid(InitConfig::from_namelist(nl, c), g));
  nl.set("isnd", "17");
  REQUIRE_THROWS(InitConfig::from_namelist(nl, c));
  nl.set("isnd", "7");          // read from a file, and only with testcase = 0 or 17
  REQUIRE_THROWS(Config::from_namelist(nl));
}

TEST_CASE("BOMEX dynamics: initial state and run do not depend on ranks; restart is exact", "[init]") {
  const Namelist nl = bomex(18, 16, 60);
  const Config c = Config::from_namelist(nl);
  const InitConfig ic = InitConfig::from_namelist(nl, c);
  const Decomp d = testing::decomp(c.nx, c.ny);
  Model m(c, d), one(c, Decomp::serial(c.nx, c.ny));
  for (Model* x : {&m, &one}) { initialize_case(*x, ic); x->add_default_processes(); }
  REQUIRE(m.checksum() == one.checksum());
  const Stats s0 = domain_stats(m);
  REQUIRE(s0.thpmax > 1.0);
  REQUIRE(s0.thpmax < 1.1);
  REQUIRE(s0.umin == Approx(-8.75));

  const std::string dir = "init_tests_dump_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs);
  for (int n = 1; n <= 6; ++n) {
    m.step(); one.step();
    if (n == 3) m.write_dump(dir);
  }
  REQUIRE(m.checksum() == one.checksum());
  const Profiles p = horizontal_profiles(m), q = horizontal_profiles(one);
  for (int k = 0; k < c.nz; ++k) {
    REQUIRE(p.th[k] == Approx(q.th[k]).epsilon(1.0e-12));
    REQUIRE(p.wpwp_zf[k] == Approx(q.wpwp_zf[k]).epsilon(1.0e-6).margin(1.0e-12));
  }
  REQUIRE(p.th[0] == Approx(298.7).margin(0.5));

#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) MPI_Barrier(d.comm);
#endif
  Model again(c, d);
  again.add_default_processes();
  again.load_dump(dir, 3);
  REQUIRE(again.mtime() == Approx(9.0));
  REQUIRE(again.dyn().mass1() == m.dyn().mass1());
  if (d.numprocs > 1) REQUIRE_THROWS(one.load_dump(dir, 3));   // another decomposition
  for (int n = 4; n <= 6; ++n) again.step();
  REQUIRE(again.checksum() == m.checksum());
#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) MPI_Barrier(d.comm);
#endif
  if (d.myid == 0) std::filesystem::remove_all(dir);
}

TEST_CASE("BOMEX cooling: to zero at 2100 m as in CM1, or at 3000 m as published", "[init]") {
  struct Out { std::vector<double> z, cooling, subsidence, drying; };
  auto forcing = [](const char* fix) {
    Namelist nl = bomex(18, 16, 60);
    nl.set("dz", "50.0"); nl.set("ztop", "3000.0"); nl.set("fix_bomex_cooling", fix);
    const Config c = Config::from_namelist(nl);
    Model m(c, testing::decomp(c.nx, c.ny));
    initialize_case(m, InitConfig::from_namelist(nl, c));
    const auto z = m.grid().zh.to_host(), th = m.forcing().thfrc.to_host(), w = m.forcing().wprof.to_host(), qv = m.forcing().qvfrc.to_host();
    Out o;
    for (int k = 1; k <= c.nz; ++k) { o.z.push_back(z(k)); o.cooling.push_back(86400.0*th(k)); o.subsidence.push_back(w(k)); o.drying.push_back(qv(k)); }
    return o;
  };
  const Out cm1 = forcing("0"), paper = forcing("1");
  REQUIRE(paper.z.back() > 2900.0);        // the sounding of BOMEX ends at 3000 m
  for (std::size_t k = 0; k < cm1.z.size(); ++k) {
    INFO(cm1.z[k]);
    auto ramp = [&](double top) { return cm1.z[k] <= 1500.0 ? -2.0 : cm1.z[k] <= top ? -2.0*(top-cm1.z[k])/(top-1500.0) : 0.0; };
    REQUIRE(cm1.cooling[k] == Approx(ramp(2100.0)).margin(1.0e-5));
    REQUIRE(paper.cooling[k] == Approx(ramp(3000.0)).margin(1.0e-5));
  }
  REQUIRE(paper.subsidence == cm1.subsidence);
  REQUIRE(paper.drying == cm1.drying);
  Namelist other = testing::rico_case(8, 8);
  other.set("fix_bomex_cooling", "1");
  REQUIRE_THROWS(Config::from_namelist(other));
}

TEST_CASE("Adaptive time step: grows by 10%, lands on output times, restart is exact", "[init]") {
  Namelist nl = bomex(18, 16, 60);
  for (const auto& [k, v] : std::vector<std::pair<const char*, const char*>>{{"adapt_dt", "1"}, {"statfrq", "10.0"}, {"tapfrq", "25.0"}, {"rstfrq", "0.0"},
                             {"hifrqfrq", "7.0"}, {"timax", "50.0"}, {"viscosity", "25.0"}, {"pr_num", "0.72"}})
    nl.set(k, v);
  const Config c = Config::from_namelist(nl);
  {
    TimeControl t(c);
    t.start(0.1);
    REQUIRE(t.dt() == Approx(3.3));
    REQUIRE(t.due(TimeControl::Stat));
    REQUIRE(!t.due(TimeControl::Restart));
    double time = 0;
    int stats = 0, tapes = 0, slices = 0;
    while (time < 50.0 - 1.0e-6) {
      const double dt = t.dbldt();
      t.begin_step(time);
      time += dt;
      REQUIRE(dt <= 6.0);
      t.end_step(time, 0.1, 0.0);
      REQUIRE(t.dbldt() <= 1.1001 * dt);
      if (t.due(TimeControl::Stat)) REQUIRE(time == Approx(10.0 * ++stats));
      if (t.due(TimeControl::Tape)) REQUIRE(time == Approx(25.0 * ++tapes));
      if (t.due(TimeControl::Hifrq)) REQUIRE(time == Approx(7.0 * ++slices));
    }
    REQUIRE(stats == 5);
    REQUIRE(tapes == 2);
    REQUIRE(slices == 7);
    const double dt = t.dbldt();
    t.begin_step(time);
    t.end_step(time + dt, 2.0, 0.0);              // twice the Courant limit
    REQUIRE(t.dbldt() <= 0.5001 * dt);
    REQUIRE_THROWS(TimeControl(c).restart(50.0, {}));
  }
  const Decomp d = testing::decomp(c.nx, c.ny);
  const InitConfig ic = InitConfig::from_namelist(nl, c);
  Model m(c, d), one(c, Decomp::serial(c.nx, c.ny));
  for (Model* x : {&m, &one}) { x->add_default_processes(); initialize_case(*x, ic); }
  const std::string dir = "init_tests_adapt_real" + std::to_string(sizeof(Real)) + "_np" + std::to_string(d.numprocs);
  for (int n = 1; n <= 8; ++n) {
    m.step(); one.step();
    if (n == 4) m.write_dump(dir);
  }
  REQUIRE(m.dt() == one.dt());
  REQUIRE(m.mtime() == one.mtime());
  REQUIRE(m.checksum() == one.checksum());
#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) MPI_Barrier(d.comm);
#endif
  Model again(c, d);
  again.add_default_processes();
  again.load_dump(dir, 4);
  for (int n = 5; n <= 8; ++n) again.step();
  REQUIRE(again.mtime() == m.mtime());
  REQUIRE(again.checksum() == m.checksum());

  InitConfig other = ic;
  other.member = 1;
  Model second(c, d);
  initialize_case(second, other);
  Model first(c, d);
  initialize_case(first, ic);
  REQUIRE(first.checksum() != second.checksum());
#ifdef CM1K_HAVE_MPI
  if (d.numprocs > 1) MPI_Barrier(d.comm);
#endif
  if (d.myid == 0) std::filesystem::remove_all(dir);
}

TEST_CASE("Time control: long first step, acoustic cap, restart at the cap, NaN", "[time]") {
  Config c;
  c.adapt_dt = 1; c.dx = c.dy = 125; c.dtl = 60; c.cm1setup = 0;
  TimeControl t(c);          // too long for the acoustic steps: shortened, not refused
  t.start(0.1);
  REQUIRE(t.nsound() == 192);
  REQUIRE(std::fabs(t.dbldt() - 40.0) < 1.0e-4);
  TimeControl r(c);          // the cap may round up; a restart must take it as it is
  r.restart(100.0, t.pack());
  REQUIRE(r.nsound() == t.nsound());
  REQUIRE(r.dbldt() == t.dbldt());

  // the file number follows from the step that has just ended, not the next one
  c.dx = c.dy = 1000; c.dtl = 1; c.tapfrq = 1.2; c.statfrq = 1.22;
  TimeControl a(c);
  a.start(0.01);
  double time = 0;
  a.begin_step(time); time += a.dbldt(); a.end_step(time, 0.01, 0.0);
  REQUIRE(a.due(TimeControl::Tape));
  REQUIRE(a.dbldt() < 0.5*a.last_dt());
  REQUIRE(time + 0.1*a.last_dt() >= 1.2);

  c.dtl = 10; c.tapfrq = 0; c.statfrq = 4;   // a step longer than the interval
  TimeControl s(c);
  s.start(0.01);
  time = 0;
  int landed = 0;
  for (int n = 0; n < 40; ++n) {
    s.begin_step(time); time += s.dbldt(); s.end_step(time, 0.01, 0.0);
    REQUIRE(s.dbldt() > 0);
    if (n > 0 && s.due(TimeControl::Stat)) { ++landed; REQUIRE(std::fabs(time/4 - std::round(time/4)) < 1.0e-9); }
  }
  REQUIRE(landed > 3);

  c.cm1setup = 1; c.tapfrq = c.statfrq = 0;
  TimeControl n(c);
  n.start(0.01);
  n.begin_step(0.0);
  REQUIRE_THROWS(n.end_step(1.0, 0.01, std::numeric_limits<double>::infinity()));
}

TEST_CASE("input_sounding is read as base.F does, and bad files are refused", "[init][sounding]") {
  const InputSounding s = InputSounding::read(CM1K_TEST_SHARE_DIR "/ss11/input_sounding");
  REQUIRE(s.levels() == 20);
  REQUIRE(s.p_sfc == 101600.0_r);
  REQUIRE(s.z[0] == 0.0_r);
  REQUIRE(s.z.back() == 14000.0_r);
  REQUIRE(double(s.qt[1]) == Approx(0.0105));
  REQUIRE(double(s.v[0]) == Approx(-5.5));       // from the two levels above
  REQUIRE(s.checksum() > 0.0);
  REQUIRE(InputSounding().checksum() == 0.0);

  const std::string path = "init_tests_sounding_real" + std::to_string(sizeof(Real)) + "_" + std::to_string(testing::decomp(16, 16).myid);
  auto read = [&](const std::string& text) { std::ofstream(path) << text; return InputSounding::read(path); };
  const std::string top = "1000.0 290.0 10.0\n", l1 = "100.0 290.0 10.0 1.0 2.0\n", l2 = "300.0 291.0 9.0 2.0 2.0\n";
  REQUIRE(read(top+l1+l2).levels() == 3);
  REQUIRE(read(top+l1+l2).checksum() != read(top+l1+"300.0 291.0 9.0 2.0 2.1\n").checksum());
  REQUIRE(read("\n"+top+l1+"\n"+l2+"\n").levels() == 3);
  for (const std::string& bad : {top+l1, top+l2+l1, top+l1+l1, top+l1+"300.0 291.0 9.0 2.0\n", top+l1+"300.0 29x.0 9.0 2.0 2.0\n", top+l1+"300.0 nan 9.0 2.0 2.0\n", std::string()}) {
    INFO(bad);
    REQUIRE_THROWS(read(bad));
  }
  std::filesystem::remove(path);
  REQUIRE_THROWS(InputSounding::read(path));
}

TEST_CASE("The sounding of the transition case: saturated layer, wind, subsidence", "[init][ss11]") {
  Namelist nl = testing::ss11_case(18, 16);
  nl.set("radopt", "0");
  const Config c = Config::from_namelist(nl);
  Model m(c, testing::decomp(c.nx, c.ny));
  initialize_case(m, InitConfig::from_namelist(nl, c));
  const auto& g = m.grid();
  const auto zh = g.zh.to_host(), qv0 = g.qv0.to_host(), qc0 = g.qc0.to_host(), th0 = g.th0.to_host(), u0 = g.u0.to_host(), ug = m.forcing().ug.to_host();
  const auto w0 = m.forcing().wprof.to_host();
  for (int k = 1; k <= c.nz; ++k) {
    INFO(k);
    REQUIRE((qc0(k) > 0.0_r) == (zh(k) > 560.0_r && zh(k) < 950.0_r));
    if (zh(k) < 940.0_r) REQUIRE(double(qv0(k)+qc0(k)) == Approx(0.0105));
    if (qc0(k) > 0.0_r) REQUIRE(th0(k) > 291.0_r);
    REQUIRE(double(u0(k)) == Approx(-2.0-0.0001*double(zh(k))+2.25).margin(1e-5));
    REQUIRE(ug(k) == u0(k));
  }
  const auto qc = m.fields().f3.at("qa_qc").a.to_host();   // the run starts with the cloud of the sounding
  for (int k = 1; k <= c.nz; ++k) REQUIRE(qc(1, 1, k) == qc0(k));
  {
    Namelist old = nl;   // cm1-ucla before f18f4d5
    old.set("fix_cloud_start", "0");
    const Config f = Config::from_namelist(old);
    Model x(f, testing::decomp(f.nx, f.ny));
    initialize_case(x, InitConfig::from_namelist(old, f));
    const auto cloud = x.fields().f3.at("qa_qc").a.to_host();
    for (int k = 1; k <= c.nz; ++k) REQUIRE(cloud(1, 1, k) == 0.0_r);
  }
  REQUIRE(w0(1) == 0.0_r);
  REQUIRE(w0(c.nz + 1) == 0.0_r);
  const Real start = w0(10), capped = w0(20);   // (w0 may share the memory of wprof)
  REQUIRE(start < 0.0_r);
  subsidence_at(m, 0.0);
  REQUIRE(m.forcing().wprof.to_host()(10) == start);
  subsidence_at(m, 259200.0);                   // half of it is left after 3 days
  REQUIRE(double(m.forcing().wprof.to_host()(10)/start) == Approx(0.5).epsilon(1e-3));
  REQUIRE(m.forcing().wprof.to_host()(20) < 0.6_r*capped);   // there it started at the largest value, 0.018 Pa/s
  subsidence_at(m, 518400.0);
  REQUIRE(m.forcing().wprof.to_host()(10) == 0.0_r);

  // the case needs its sounding, and nothing else may use it
  const std::pair<const char*, const char*> others[] = {{"isnd", "20"}, {"testcase", "7"}, {"ptype", "0"}, {"snd_thl_qt", "2"}};
  for (const auto& [k, v] : others) { Namelist bad = nl; bad.set(k, v); REQUIRE_THROWS(Config::from_namelist(bad)); }
  { Namelist same = nl; same.set("snd_thl_qt", "1"); REQUIRE_NOTHROW(Config::from_namelist(same)); }
  nl.set("dz", "300.0");
  const Config high = Config::from_namelist(nl);
  Model h(high, testing::decomp(c.nx, c.ny));
  REQUIRE_THROWS(initialize_case(h, InitConfig::from_namelist(nl, high)));
}
