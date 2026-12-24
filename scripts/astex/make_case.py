#!/usr/bin/env python3
"""Run directory for the ASTEX transition of the GASS/EUCLIPSE intercomparison (van der Dussen et al. 2013, doi 10.1002/jame.20033).

  make_case.py astex_input_v5.nc DIR [--nx 128] [--hours 40] [name=value ...]

40 h from 13 June 1992, 00 UTC, 34 N 25 W, along the path of the air: drizzling stratocumulus over a sea that warms by 4.3 K.
astex_input_v5.nc is the input file of the intercomparison. It is in raw_case_input.tar.gz of NCAR's public CCPP single column model:
  https://github.com/NCAR/ccpp-scm/releases/download/v7.0.0/raw_case_input.tar.gz
Writes, in the format of docs/MAGPIE.md:

  input_grid_z       the 427 half levels of the file, those of the LES (15 m, 5 m from 645 to 2400 m, then stretched to 3016 m)
  input_sounding     theta_l, total water and wind at the start, up to 49 km (the radiation uses what is above the model)
  lsforce_tv.dat     subsidence -D min(z, 1600 m), with D from 5e-6 to 1e-6 1/s; geostrophic wind, the same at all heights. No advection.
                     The geostrophic wind of an hour of the file holds until the next one (in steps of 1 s, since cm1k interpolates): so held, and not
                     interpolated, it turns the wind of the free air (ufa, vfa) by the Coriolis force as in the file, within 0.04 m/s over 40 h
  lsnudge_tv.dat, lsnudge_tv_rate.dat   the wind of the free air, only in the damping layer above 2400 m
  sst_tv.dat, namelist.input
  ps_tv.dat          the surface pressure, constant. Without it (do_ps_tv=.false.) the closed top keeps the mass and the pressure drifts

name=value replaces a value of the namelist below. One roughness length for wind, heat and moisture, as in the paper (sfc_z0h).
The total water of the file is a specific humidity; cm1k gets q/(1 - q).
What the paper leaves open and is chosen here: start noise (0.1 K below 600 m), 1/600 s as the largest nudging rate of the wind in the damping layer.
"""
import argparse, math, pathlib, re, sys
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent/"iop"))
from iop2cm1k import OMEGA, File, fail, in_time, times_for, write_profiles, write_series      # noqa: E402

DAMP, RATE, ZDIV = 2400.0, 1.0/600.0, 1600.0

NAMELIST = """! {title}
 &param0
 nx = {nx}, ny = {nx}, nz = {nz}, ppnode = 1, terrain_flag = .false.,
 /
 &param1
 dx = 35.0, dy = 35.0, dz = 5.0, dtl = 1.0, timax = {timax:.1f}, run_time = -999.9,
 tapfrq = 7200.0, rstfrq = 7200.0, statfrq = 60.0,
 /
 &param2
 cm1setup = 1, testcase = 17, adapt_dt = 1, irst = 0, iconly = 0,
 hadvordrs = 5, vadvordrs = 5, hadvordrv = 5, vadvordrv = 5, advwenos = 2, advwenov = 2, weno_order = 5,
 apmasscon = 1, idiff = 0, imoist = 1, ipbl = 0, sgsmodel = 1, tconfig = 2, bcturbs = 1, horizturb = 0, doimpl = 1,
 irdamp = 2, hrdamp = 0, psolver = 3, ptype = 5, ihail = 0, irain = 0, icor = 1, betaplane = 0, lspgrad = 2,
 eqtset = 2, idiss = 0, efall = 0, rterm = 0, wbc = 1, ebc = 1, sbc = 1, nbc = 1, bbc = 3, tbc = 1,
 isnd = 7, snd_thl_qt = 1, iwnd = 0, itern = 0, iinit = 0, irandp = 1, ibalance = 0, iorigin = 1, axisymm = 0, imove = 1, iptra = 0, iprcl = 0,
 pert_ztop = 600.0, pert_th_amp = 0.1, pert_qv_amp = 0.0,
 /
 &param3
 fcor = {fcor:.6e}, kdiv = 0.10, alph = 0.60, rdalpha = 3.3333333333e-3, zd = {damp:.1f}, umove = -2.0, vmove = -7.0, ndcnst = 100.0,
 /
 &param11
 radopt = 2, dtrad = 60.0, ctrlat = {lat:.4f}, ctrlon = {lon:.4f}, year = 1992, month = 6, day = 13, hour = 0, minute = 0, second = 0,
 /
 &param12
 isfcflx = 1, sfcmodel = 3, oceanmodel = 1, initsfc = 1, tsk0 = {sst:.4f}, xland0 = 2.0, lu0 = 16, cecd = 3, pertflx = 0,
 cnstce = 0.001, cnstcd = 0.001, isftcflx = 0, iz0tlnd = 0, set_flx = 0, cnst_shflx = 0.0, cnst_lhflx = 0.0, set_znt = 1, cnst_znt = 0.0002,
 set_ust = 0, cnst_ust = 0.0, ramp_sgs = 1, ramp_time = 1800.0,
 /
 &param4
 stretch_x = 0,
 /
 &param5
 stretch_y = 0,
 /
 &param6
 stretch_z = 4,
 /
 &param7
 viscosity = 25.0, pr_num = 0.72,
 /
 &param9
 output_format = 2, output_filetype = 2, output_rain = 2, output_sfcflx = 1, output_sfcdiags = 1, output_wpaths = 1, output_psfc = 1, output_dbz = 1,
 output_radten = 1, output_u = 1, output_v = 1, output_w = 1, output_th = 1, output_qv = 1, output_prs = 1, output_q = 1, output_tke = 1,
 /
 &param14
 dodomaindiag = .true., diagfrq = 300.0,
 /
 &param23
 do_lsforce_tv = .true., do_lsnudge_tv = .true., do_sst_tv = .true.,
 /
 &cm1k
 sfc_z0h = 0.0002, do_ps_tv = .true., fix_top_subsidence = 1, output_maps = 1, map_z1 = 200.0, map_z2 = 600.0, map_z3 = 1500.0,
 /
"""


def set_values(text, sets):
    for item in sets:
        name, sep, value = item.partition("=")
        text, n = re.subn(rf"(?<!\w){re.escape(name)} = [^,\n]*,", f"{name} = {value},", text)
        if not sep or n != 1: fail(f"'{item}': not a name=value of this script's namelist; give it to cm1k_run with --set")
    return text


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input")
    ap.add_argument("out", type=pathlib.Path)
    ap.add_argument("--nx", type=int, default=128, help="columns in x and in y, 35 m apart")
    ap.add_argument("--hours", type=float, default=40.0)
    ap.add_argument("sets", nargs="*", metavar="name=value")
    a = ap.parse_intermixed_args(argv)

    f = File(a.input)
    for n in ("time", "height", "zh", "thetal", "qt", "u", "v", "w", "div", "ug", "vg", "ufa", "vfa", "Tg", "Ps", "lat", "lon"):
        if n not in f: fail(f"{a.input} has no {n}: is it astex_input_v5.nc?")
    x = lambda n: f.get(n)[1]
    if "13 June 1992, 0 UTC" not in f.text("time", "long_name"): fail("the time does not count from 13 June 1992, 0 UTC")
    tf, z, end = x("time").ravel(), x("height").ravel(), a.hours*3600.0
    t = times_for(tf, end, False)
    series = lambda n: in_time(tf, x(n).ravel(), t, False)
    # the file's w is -D min(z, 1600 m) but for its lowest and highest level, where it is 0
    if not np.allclose(x("w")[1:-1], -np.minimum(z[1:-1, None], ZDIV)*x("div").ravel(), rtol=0, atol=1e-7): fail("w of the file is not -div*min(z, 1600 m)")
    if np.ptp(x("Ps")) != 0: fail("the surface pressure changes in time")
    title = "ASTEX (GASS/EUCLIPSE), 13 June 1992 00 UTC, from astex_input_v5.nc by scripts/astex/make_case.py"
    a.out.mkdir(parents=True, exist_ok=True)

    faces = x("zh").ravel()
    (a.out/"input_grid_z").write_text("".join(f"{h:.4f}\n" for h in faces))
    thl, qt, u, v = (x(n).ravel() for n in ("thetal", "qt", "u", "v"))
    r = qt/(1 - qt)
    with open(a.out/"input_sounding", "w") as s:
        s.write(f"{x('Ps').ravel()[0]/100:.3f} {thl[0]:.4f} {1000*r[0]:.6g}\n")
        for row in zip(z, thl, 1000*r, u, v): s.write("{:.2f} {:.4f} {:.6g} {:.4f} {:.4f}\n".format(*row))

    top = 1.05*faces[-1]
    zl = np.array([0.0, ZDIV, DAMP, DAMP + 400.0, top])
    wide = lambda c: np.repeat(c[:, None], len(zl), 1)
    th = np.union1d(t, t[1:] - 1.0)                                              # each hour ends 1 s before the next
    zero = np.zeros((len(th), len(zl)))
    held = lambda n: wide(x(n).ravel()[np.searchsorted(tf, th, side="right") - 1])
    write_profiles(a.out/"lsforce_tv.dat", title, ("wls", "thl_adv", "qt_adv", "u_adv", "v_adv", "ug", "vg"), th, zl,
                   (-in_time(tf, x("div").ravel(), th, False)[:, None]*np.minimum(zl, ZDIV), zero, zero, zero, zero, held("ug"), held("vg")))
    # theta and vapour are not nudged: their rate is 0, their targets are the start
    start = lambda c: np.repeat(np.interp(zl, z, c)[None, :], len(t), 0)
    write_profiles(a.out/"lsnudge_tv.dat", title, ("th", "qv", "u", "v"), t, zl, (start(thl), start(r), wide(series("ufa")), wide(series("vfa"))))
    rate = RATE*np.clip((zl - DAMP)/400.0, 0, 1)[None, :]
    write_profiles(a.out/"lsnudge_tv_rate.dat", title, ("rate_th", "rate_qv", "rate_u", "rate_v"), np.array([0.0]), zl, (0*rate, 0*rate, rate, rate))
    sst, lat, lon = series("Tg"), float(x("lat").ravel()[0]), float(x("lon").ravel()[0])
    write_series(a.out/"sst_tv.dat", title, ("tsk",), t, (sst,))
    write_series(a.out/"ps_tv.dat", title, ("ps",), t, (series("Ps"),))
    text = NAMELIST.format(title=title, nx=a.nx, nz=len(faces) - 1, timax=end, fcor=2*OMEGA*math.sin(math.radians(lat)), damp=DAMP, lat=lat, lon=lon, sst=sst[0])
    (a.out/"namelist.input").write_text(set_values(text, a.sets))
    print(f"{a.out}: {a.nx} x {a.nx} x {len(faces) - 1}, top {faces[-1]:.0f} m, {a.hours:g} h, SST {sst[0]:.2f} to {sst[-1]:.2f} K, r_t {1000*r[0]:.2f} g/kg")


if __name__ == "__main__":
    main()
