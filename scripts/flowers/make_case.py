#!/usr/bin/env python3
"""Run directory for the EUREC4A flowers of 2 February 2020 (Raghunathan et al. 2025, doi 10.1029/2024MS004864).

  make_case.py DIR --forcing eurec4a_20200202_narenpitak_extended.kpt_inversion.nc [--dx 150] [--width 153600]
               [--no-nudging] [--tadv exner|microhh] [name=value ...]

The forcing file is in the authors' archive, https://doi.org/10.5281/zenodo.14218605 (CC-BY-4.0): hourly ERA5 means over
2 x 2 degrees along the air's path at 500 m, made with lagtraj. This script writes, in the format of docs/MAGPIE.md:

  input_grid_z       the 151 scalar levels of SAM and MicroHH, up to 8126 m
  input_sounding     theta, vapour and wind at 31 Jan 2020, 00 UTC, up to 60 km
  lsforce_tv.dat     subsidence, advection of theta, vapour and wind (relative to the path), geostrophic wind
  lsnudge_tv.dat, lsnudge_tv_rate.dat   ERA5 as the target above 5 km, 1 h, as in SAM and DALES (MicroHH and MONC: --no-nudging,
                     rates of 0); also the air that subsidence brings in at the top (fix_top_subsidence = 2)
  rad_tv.dat         ERA5's pressure, temperature, vapour and ozone up to 70 km, for the radiation: above the model top, ozone everywhere
  sst_tv.dat, sun_tv.dat, ps_tv.dat, namelist.input

Conversions: theta = T (1000 hPa/p)^(R/cp) and its tendency with the file's pressure; w = -omega/(rho g) with moist air; specific
humidity q to mixing ratio q/(1 - q), its tendency divided by (1 - q)^2. ERA5's own cloud water is left out.
--tadv microhh leaves out the division of the advection of T by the Exner function, as the MicroHH runs of the archive did.

The archive ends at hour 83, one hour before the 84 h of the paper, and so does this case. What the paper does not give and
is chosen here: start noise of 0.1 K and 0.025 g/kg below 500 m, Charnock roughness, f of MicroHH (3.9926e-5 1/s, from its output),
a damping layer above 7 km that pulls to the domain mean, radiation every 60 s.
"""
import argparse
import pathlib

import numpy as np

RD, RV, CP, G, P00 = 287.04, 461.5, 1005.7, 9.81, 1.0e5          # as in cm1k
FIRST, HOURS = 24, 83                                              # index of 31 Jan 00 UTC
LEVELS = [10, 30, 52, 76, 102, 131, 163, 200] + list(range(240, 5041, 40)) + \
         [5084, 5132, 5185, 5243, 5307, 5377, 5454, 5539, 5632, 5734, 5846, 5969, 6104, 6253, 6417, 6597, 6795, 7013, 7253, 7517, 7807, 8126]
NUDGE_FROM, NUDGE_TIME = 5000.0, 3600.0

NAMELIST = """ &param0
 nx = {nx}, ny = {nx}, nz = {nz}, ppnode = 1, terrain_flag = .false.,
 /
 &param1
 dx = {dx}, dy = {dx}, dz = 40.0, dtl = 4.0, timax = {timax}, run_time = -999.9,
 tapfrq = 1800.0, rstfrq = 21600.0, statfrq = 300.0,
 /
 &param2
 cm1setup = 1, testcase = 0, adapt_dt = 1, irst = 0, iconly = 0,
 hadvordrs = 5, vadvordrs = 5, hadvordrv = 5, vadvordrv = 5, advwenos = 2, advwenov = 2, weno_order = 5,
 apmasscon = 1, idiff = 0, imoist = 1, ipbl = 0, sgsmodel = 1, tconfig = 2, bcturbs = 1, horizturb = 0, doimpl = 1,
 irdamp = 2, hrdamp = 0, psolver = 3, ptype = 5, ihail = 0, irain = 0, icor = 1, betaplane = 0, lspgrad = 2,
 eqtset = 2, idiss = 0, efall = 0, rterm = 0, wbc = 1, ebc = 1, sbc = 1, nbc = 1, bbc = 3, tbc = 1,
 isnd = 7, snd_thl_qt = 0, iwnd = 0, itern = 0, iinit = 0, irandp = 1, ibalance = 0, iorigin = 1, axisymm = 0, imove = 1, iptra = 0, iprcl = 0,
 pert_ztop = 500.0, pert_th_amp = 0.1, pert_qv_amp = 0.025,
 /
 &param3
 fcor = 3.9926e-5, kdiv = 0.10, alph = 0.60, rdalpha = 3.3333333333e-3, zd = 7000.0, umove = -6.0, vmove = -1.0, ndcnst = 400.0,
 /
 &param11
 radopt = 2, dtrad = 60.0, ctrlat = {lat:.4f}, ctrlon = {lon:.4f}, year = 2020, month = 1, day = 31, hour = 0, minute = 0, second = 0,
 /
 &param12
 isfcflx = 1, sfcmodel = 3, oceanmodel = 1, initsfc = 1, tsk0 = {sst:.4f}, xland0 = 2.0, lu0 = 16, cecd = 3, pertflx = 0,
 cnstce = 0.001, cnstcd = 0.001, isftcflx = 0, iz0tlnd = 0, set_flx = 0, cnst_shflx = 0.0, cnst_lhflx = 0.0, set_znt = 0, cnst_znt = 0.0,
 set_ust = 0, cnst_ust = 0.0, ramp_sgs = 1, ramp_time = 1800.0,
 /
 &param4
 stretch_x = 0,
 /
 &param5
 stretch_y = 0,
 /
 &param6
 stretch_z = 3,
 /
 &param7
 viscosity = 25.0, pr_num = 0.72,
 /
 &param9
 output_format = 2, output_filetype = 2, output_rain = 2, output_sfcflx = 1, output_sfcdiags = 1, output_wpaths = 1, output_psfc = 1, output_dbz = 1,
 /
 &param14
 dodomaindiag = .true., diagfrq = 1800.0,
 /
 &param23
 do_lsforce_tv = .true., do_lsnudge_tv = .true., do_sst_tv = .true.,
 /
 &cm1k
 do_ps_tv = .true., do_sun_tv = .true., do_rad_tv = .true., sfc_albedo = 0.06, sfc_emiss = 0.95, sfc_qsat_factor = 0.98, co2_ppm = 414.0, ch4_ppm = 1.879, n2o_ppm = 0.3328,
 fix_top_subsidence = 2, output_maps = 1, map_z1 = 200.0, map_z2 = 600.0, map_z3 = 1500.0,
 /
"""


def read(path):
    """The forcing file from 31 Jan 00 UTC on, bottom first: {name: (time)} and {name: (time, level)}."""
    import netCDF4
    with netCDF4.Dataset(path) as f:
        cut = slice(FIRST, FIRST + HOURS + 1)
        full = {n: np.ma.filled(f[n][cut].astype(float), np.nan)[:, ::-1]
                for n in ("height_f", "pressure_f", "t", "q", "u", "v", "omega", "tadv", "qadv", "uadv", "vadv", "ug", "vg", "o3")}
        flat = {n: np.ma.filled(f[n][cut].astype(float), np.nan) for n in ("ps", "open_sst", "lat_traj", "lon_traj")}
        start = netCDF4.num2date(f["time"][FIRST], f["time"].units)
        seconds = np.asarray(f["time"][cut], float)
    seconds -= seconds[0]
    if (start.year, start.month, start.day, start.hour) != (2020, 1, 31, 0):
        raise SystemExit(f"the start is {start}, not 31 Jan 2020 00 UTC")
    if len(seconds) != HOURS + 1 or not np.array_equal(seconds, 3600.0*np.arange(HOURS + 1)):
        raise SystemExit("the times are not hourly from the start to hour 83")
    if not (np.diff(full["height_f"], axis=1) > 0).all():
        raise SystemExit("the heights do not increase upwards")
    return seconds, full, flat


def convert(f, tadv="exner"):
    """cm1k's quantities on the file's levels."""
    q, p, t = f["q"], f["pressure_f"], f["t"]
    exner = (p/P00)**(RD/CP)
    rho = p/(RD*t*(1.0 + (RV/RD - 1.0)*q))
    return {"wls": -f["omega"]/(rho*G), "thl_adv": f["tadv"]/(exner if tadv == "exner" else 1.0), "qt_adv": f["qadv"]/(1.0 - q)**2,
            "u_adv": f["uadv"], "v_adv": f["vadv"], "ug": f["ug"], "vg": f["vg"],
            "p": p, "t": t, "o3": f["o3"], "th": t/exner, "qv": q/(1.0 - q), "u": f["u"], "v": f["v"]}


def on_levels(z, heights, x):
    """(time, level of the file) to (time, z), linear; constant below the lowest level of the file."""
    return np.array([np.interp(z, h, a) for h, a in zip(heights, x)])


def write_profiles(path, title, z, times, columns):
    with open(path, "w") as out:
        out.write(f"{title}\n{len(z)} {len(times)}\nz {' '.join(columns)}\n")
        for n, t in enumerate(times):
            out.write(f"{t:.1f}\n")
            for k in range(len(z)):
                out.write(f"{z[k]:.2f} " + " ".join(f"{c[n, k]:.7g}" for c in columns.values()) + "\n")


def write_series(path, title, times, columns):
    with open(path, "w") as out:
        out.write(f"{title}\n{len(times)}\nt {' '.join(columns)}\n")
        for n, t in enumerate(times):
            out.write(f"{t:.1f} " + " ".join(f"{c[n]:.6f}" for c in columns.values()) + "\n")


def set_values(text, sets):
    """Replace values of the namelist; names that it does not have go into &cm1k only if cm1k_run knows them, so use --set for those."""
    import re
    for item in sets:
        name, value = item.split("=", 1)
        text, n = re.subn(rf"(?<![\w]){re.escape(name)} = [^,]*,", f"{name} = {value},", text)
        if n != 1:
            raise SystemExit(f"'{name}' is not in the namelist of this script: give it to cm1k_run with --set")
    return text


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dir", type=pathlib.Path)
    ap.add_argument("--forcing", type=pathlib.Path, required=True)
    ap.add_argument("--dx", type=float, default=150.0)
    ap.add_argument("--width", type=float, default=153600.0, help="of the domain, m")
    ap.add_argument("--no-nudging", action="store_true")
    ap.add_argument("--tadv", choices=("exner", "microhh"), default="exner")
    ap.add_argument("sets", nargs="*", metavar="name=value")
    a = ap.parse_intermixed_args()
    nx = round(a.width/a.dx)
    if abs(nx*a.dx - a.width) > 1.0e-6*a.width:
        raise SystemExit("the width is not a multiple of dx")
    times, f, flat = read(a.forcing)
    x, h = convert(f, a.tadv), f["height_f"]
    note = "EUREC4A flowers, 31 Jan 2020 00 UTC + 83 h, from zenodo 14218605"
    a.dir.mkdir(parents=True, exist_ok=True)
    (a.dir/"input_grid_z").write_text("".join(f"{z:.1f}\n" for z in LEVELS))

    top = h[0] <= 60000.0
    s = {n: x[n][0][top] for n in ("th", "qv", "u", "v")}
    rows = [f"{flat['ps'][0]/100:.3f} {s['th'][0]:.4f} {1000*s['qv'][0]:.6f}"]
    rows += [f"{z:.2f} {th:.4f} {1000*qv:.7g} {u:.4f} {v:.4f}" for z, th, qv, u, v in zip(h[0][top], s["th"], s["qv"], s["u"], s["v"])]
    (a.dir/"input_sounding").write_text("\n".join(rows) + "\n")

    # every 10 m to 300 m, 20 m to 5 km, 25 m above: finer than the file and the model
    z = np.concatenate([np.arange(0, 300, 10), np.arange(300, 5000, 20), np.arange(5000, 9001, 25)]).astype(float)
    force = {n: on_levels(z, h, x[n]) for n in ("wls", "thl_adv", "qt_adv", "u_adv", "v_adv", "ug", "vg")}
    # no flow through the sea: linear to 0 below the lowest level of the file
    low = z < h[:, :1]
    force["wls"] = np.where(low, force["wls"]*z/h[:, :1], force["wls"])
    write_profiles(a.dir/"lsforce_tv.dat", note, z, times, force)
    write_profiles(a.dir/"lsnudge_tv.dat", note, z, times, {n: on_levels(z, h, x[n]) for n in ("th", "qv", "u", "v")})
    rate = np.where(z > NUDGE_FROM, 0.0 if a.no_nudging else 1.0/NUDGE_TIME, 0.0)[None, :]
    write_profiles(a.dir/"lsnudge_tv_rate.dat", note, z, [0.0], {f"rate_{n}": rate for n in ("th", "qv", "u", "v")})
    # the radiation needs a pressure that falls with height: from the lowest level of the file up, log(p) linear in height
    zr = np.concatenate([[np.ceil(h[:, 0].max())], np.arange(250, 10000, 250), np.arange(10000, 30000, 500), np.arange(30000, 70001, 2000)]).astype(float)
    if h[:, -1].min() < zr[-1]:
        raise SystemExit("the file ends below 70 km")
    above = {n: on_levels(zr, h, x[n]) for n in ("t", "qv", "o3")}
    write_profiles(a.dir/"rad_tv.dat", note, zr, times, {"p": np.exp(on_levels(zr, h, np.log(x["p"]))), **above})
    write_series(a.dir/"sst_tv.dat", note, times, {"tsk": flat["open_sst"]})
    write_series(a.dir/"ps_tv.dat", note, times, {"ps": flat["ps"]})
    write_series(a.dir/"sun_tv.dat", note, times, {"lat": flat["lat_traj"], "lon": flat["lon_traj"]})
    text = NAMELIST.format(nx=nx, nz=len(LEVELS), dx=a.dx, timax=times[-1], sst=flat["open_sst"][0], lat=flat["lat_traj"][0], lon=flat["lon_traj"][0])
    (a.dir/"namelist.input").write_text(set_values(text, a.sets))
    for n, c in {**force, **{k: x[k] for k in ("p", "t", "th", "qv", "o3")}}.items():
        if not np.isfinite(c).all():
            raise SystemExit(f"{n} has missing values")
    print(f"{a.dir}: {nx} x {nx} x {len(LEVELS)}, {a.dx:g} m, SST {flat['open_sst'].min():.2f} to {flat['open_sst'].max():.2f} K, "
          f"path {flat['lat_traj'][0]:.2f}N {flat['lon_traj'][0]:.2f}E to {flat['lat_traj'][-1]:.2f}N {flat['lon_traj'][-1]:.2f}E")


if __name__ == "__main__":
    main()
