#!/usr/bin/env python3
"""Run directories for two cases of deep convection over a warm sea.

  make_case.py gate DIR [--dx 100] [--length 204800] [--hours 24] [--levels 256|64] [--cap-rh 0.99] [name=value ...]
  make_case.py rce  DIR [--sst 300] [--dx 1000] [--length 96000] [--days 100] [name=value ...]

gate: the giga-LES of Khairoutdinov et al. (2009, doi 10.3894/JAMES.2009.1.15): steady cooling and moistening, no radiation
      scheme, winds pulled to their profile in 2 h, sea at 299.88 K, 24 h.
  - The cooling of the E3SM file already holds the radiative part (see gateideal.txt): radopt must stay 0.
  - The file ends at 17.3 km, the model at about 27 km. Above: temperature towards the tropical standard atmosphere
    (reached at 19 km), its last vapour and wind, no forcing. A choice of ours; the paper gives nothing above 18 km.
  - Vapour above --cap-rh of saturation over water is taken out: the file has 105% at 959 hPa, a cloud sheet at the start.
    --cap-rh 0 leaves it.
  - Levels as the paper describes them: 50 m to 1200 m, 100 m from 5 to 18 km, 300 m at the top. --levels 64: 75 m at the
    ground growing to 500 m at 3 km.
rce:  RCE_small of RCEMIP (Wing et al. 2018, doi 10.5194/gmd-11-793-2018): no rotation, no forcing, RRTMG with a sun that
      stands still (409.6 W/m2) and their ozone, 74 levels to 33 km.
  - The first noise is 0.1 K up to 400 m, the five lowest levels; theirs falls from 0.1 to 0.02 K over these levels.

Any variable of the namelist can be given as name=value. Then: cm1k_run DIR/namelist.input --out DIR/out
"""
import argparse
import math
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
BASE = HERE/"../../externals/cm1-ucla/cm1r21.0/run/config_files/les_ShallowCuPrecip/namelist.input"
G, RD, CP = 9.81, 287.04, 1005.7
KAPPA = RD/CP
# tropical standard atmosphere (Anderson et al. 1986, AFGL-TR-86-0110): km, K
TROPICAL = [(19, 202.7), (20, 206.7), (21, 210.7), (22, 214.6), (23, 217.0), (24, 219.2), (25, 221.4), (27.5, 227.0), (30, 232.3), (32.5, 237.7)]


def interp(x, xs, ys):
    if x <= xs[0]:
        return ys[0]
    for a, b, ya, yb in zip(xs, xs[1:], ys, ys[1:]):
        if x <= b:
            return ya+(yb-ya)*(x-a)/(b-a)
    return ys[-1]


def saturation(p, t):
    """Mixing ratio over water (Bolton 1980), as rslf of cm1k within about 0.5% where it matters here."""
    e = 611.2*math.exp(17.67*(t-273.15)/(t-29.65))
    return 0.622*e/(p-e)


def linear_grid(n, dz0, z1, dz1, z2, z3, dz3):
    """n+1 interfaces: spacing dz0 below z1, linear in height to dz1 at z2, constant to z3, linear to dz3 at the top."""
    def build(slope):
        z = [0.0]
        while len(z) <= n:
            here = z[-1]
            dz = dz0 if here < z1 else dz0+(dz1-dz0)*(here-z1)/(z2-z1) if here < z2 else dz1 if here < z3 else dz1+slope*(here-z3)
            z.append(here+dz)
        return z
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = 0.5*(lo+hi)
        z = build(mid)
        lo, hi = (mid, hi) if z[-1]-z[-2] < dz3 else (lo, mid)
    return [round(x, 3) for x in build(lo)]


def gate_profiles(cap):
    rows = [[float(x) for x in l.split()] for l in (HERE/"gateideal.txt").read_text().splitlines() if l and l[0] != "#"]
    rows.sort(reverse=True)                              # from the ground up
    ps, z, above = 101200.0, 0.0, None
    out, removed = [], 0.0                               # z, p, T, q, u, theta tendency, q tendency
    for p, t, q, u, dt, dq in rows:
        tv = t*(1+0.608*q)
        z += RD*0.5*(tv+(above[1] if above else tv+0.5))/G*math.log((above[0] if above else ps)/p)
        above = (p, tv)
        if cap > 0 and q > cap*saturation(p, t):
            removed = max(removed, q-cap*saturation(p, t))
            q = cap*saturation(p, t)
        out.append([z, p, t, q, u, dt, dq])
    if removed:
        print(f"gate: up to {1000*removed:.2f} g/kg of vapour above {100*cap:g}% relative humidity taken out")
    zs, ts = [out[-1][0]]+[1000.0*k for k, _ in TROPICAL], [out[-1][2]]+[t for _, t in TROPICAL]
    z, p, t, q, u = out[-1][:5]
    while z < 31000.0:
        zn = z+250.0
        tn = interp(zn, zs, ts)
        p *= math.exp(-G*250.0/(RD*0.5*(t+tn)*(1+0.608*q)))
        z, t = zn, tn
        out.append([z, p, t, q, u, 0.0, 0.0])
    return ps, out


def profile_file(path, title, names, z, columns, times):
    lines = [title, f"{len(z)} {len(times)}", "z "+" ".join(names)]
    for t in times:
        lines.append(f"{t:.1f}")
        lines += [f"{h:.3f} "+" ".join(f"{c[k]:.8e}" for c in columns) for k, h in enumerate(z)]
    path.write_text("\n".join(lines)+"\n")


def sounding_file(path, ps, th0, q0, rows):
    path.write_text(f"{ps/100:.3f} {th0:.4f} {1000*q0:.6f}\n"+"".join(f"{z:.3f} {th:.5f} {1000*q:.8e} {u:.4f} 0.0\n" for z, th, q, u in rows))


COMMON = dict(
    testcase=0, isnd=7, iwnd=0, stretch_z=4, imove=0, sfcmodel=3, cecd=1, ptype=5, ihail=0, tconfig=2, irandp=1, adapt_dt=1,
    icor=1, fcor=0.0, ndcnst=100.0, irdamp=2, zd=19000.0, output_filetype=2, output_format=2,
    # snapshots: what a picture and a spectrum need
    output_km=0, output_kh=0, output_nm=0, output_def=0, output_u=0, output_v=0, output_tke=0, output_diag_sh=0)


def gate(a):
    ps, prof = gate_profiles(a.cap_rh)
    if a.levels == 256:
        zf = linear_grid(256, 50.0, 1200.0, 100.0, 5000.0, 18000.0, 300.0)
    else:
        zf = linear_grid(64, 75.0, 75.0, 500.0, 3000.0, 1.0e9, 500.0)
    end = 3600.0*a.hours
    z = [0.0]+[r[0] for r in prof]
    col = lambda f: [f(prof[0])]+[f(r) for r in prof]      # below the lowest level: its value
    zero = [0.0]*len(z)
    exner = lambda r: (r[1]/1.0e5)**KAPPA
    u, times = col(lambda r: r[4]), (0.0, end+86400.0)
    d = a.dir
    sounding_file(d/"input_sounding", ps, prof[0][2]/exner(prof[0]), prof[0][3], [(r[0], r[2]/exner(r), r[3], r[4]) for r in prof])
    profile_file(d/"lsforce_tv.dat", "GATE, idealized: advection plus radiation", ("wls", "thl_adv", "qt_adv", "u_adv", "v_adv", "ug", "vg"),
                 z, (zero, col(lambda r: r[5]/exner(r)), col(lambda r: r[6]), zero, zero, u, zero), times)
    profile_file(d/"lsnudge_tv.dat", "GATE, idealized: the wind (theta and vapour have rate 0)", ("th", "qv", "u", "v"),
                 z, (col(lambda r: r[2]/exner(r)), col(lambda r: r[3]), u, zero), times)
    rate = [1/7200.0]*len(z)
    profile_file(d/"lsnudge_tv_rate.dat", "2 h for the wind", ("rate_th", "rate_qv", "rate_u", "rate_v"), z, (zero, zero, rate, rate), (0.0,))
    return zf, dict(COMMON, radopt=0, lspgrad=2, tsk0=299.88, timax=end, rdalpha=1/120.0, pert_ztop=300.0, pert_th_amp=0.1,
                    dtl=2.0 if a.dx <= 200 else min(6.0, a.dx/100.0), statfrq=300.0, diagfrq=300.0, tapfrq=3600.0, rstfrq=10800.0,
                    do_lsforce_tv=".true.", do_lsnudge_tv=".true.")


RCE_Z = [37, 112, 194, 288, 395, 520, 667, 843, 1062, 1331, 1664, 2055, 2505]+list(range(3000, 33001, 500))
RCE_Q0 = {295: 12.0e-3, 300: 18.65e-3, 305: 24.0e-3}


def rce(a):
    g, zt, zq1, zq2, qt, p0, gam = 9.79764, 15000.0, 4000.0, 7500.0, 1.0e-14, 101480.0, 0.0067
    q0 = RCE_Q0[a.sst]
    tv0 = a.sst*(1+0.608*q0)
    tvt = tv0-gam*zt
    pt = p0*(tvt/tv0)**(g/(RD*gam))
    rows = []
    for z in list(range(0, 1000, 50))+list(range(1000, 41000, 250)):
        sh = q0*math.exp(-z/zq1)*math.exp(-(z/zq2)**2) if z <= zt else qt
        tv = tv0-gam*z if z <= zt else tvt
        p = p0*(tv/tv0)**(g/(RD*gam)) if z <= zt else pt*math.exp(-g*(z-zt)/(RD*tvt))
        rows.append((float(z), tv/(1+0.608*sh)*(1.0e5/p)**KAPPA, sh/(1-sh), 0.0))   # the paper's q is specific humidity
    sounding_file(a.dir/"input_sounding", p0, rows[0][1], rows[0][2], rows[1:])
    zf = [0.0]+[0.5*(x+y) for x, y in zip(RCE_Z, RCE_Z[1:])]+[33250.0]
    return zf, dict(COMMON, icor=0, lspgrad=0, radopt=2, dtrad=300.0, year=2000, month=1, day=1, hour=0, minute=0, second=0, tsk0=float(a.sst),
                    timax=86400.0*a.days, rdalpha=1/3600.0, zd=25000.0, pert_ztop=400.0, pert_th_amp=0.1, dtl=min(6.0, 6.0*a.dx/1000.0), statfrq=3600.0, diagfrq=3600.0,
                    tapfrq=86400.0, rstfrq=432000.0, rad_fixed_sza=".true.", rad_sza_deg=42.05, rad_fixed_solcon=551.58, rad_rcemip_ozone=1,
                    sfc_albedo=0.07, co2_ppm=348.0, ch4_ppm=1.65, n2o_ppm=0.306, rad_no_cfc=1, sfc_min_wind=1.0)


NEW = {"pert_ztop": "param2", "pert_th_amp": "param2", "rad_fixed_sza": "param11", "rad_sza_deg": "param11", "rad_fixed_solcon": "param11",
       "do_lsforce_tv": "param23", "do_lsnudge_tv": "param23", "rad_rcemip_ozone": "cm1k"}      # not in the namelist we start from


def write_namelist(path, new):
    text, groups = BASE.read_text(), {}
    for k, v in new.items():
        text, found = re.subn(rf"(?mi)^(\s*{re.escape(k)}\s*=)[^,\n]*,", rf"\g<1> {v},", text)
        if found == 0:
            groups.setdefault(NEW.get(k, "cm1k"), []).append(f" {k} = {v},")
        elif found > 1:
            raise SystemExit(f"{k} is in the namelist {found} times")
    for name, lines in groups.items():
        block = "\n".join(lines)
        text, found = re.subn(rf"(?m)^(\s*&{name}\s*)$", lambda m: m.group(1)+"\n"+block, text, count=1)
        if not found:
            text += f"\n &{name}\n{block}\n /\n"
    path.write_text(text)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", choices=("gate", "rce")); ap.add_argument("dir", type=pathlib.Path)
    ap.add_argument("--dx", type=float); ap.add_argument("--length", type=float)
    ap.add_argument("--hours", type=float, default=24.0); ap.add_argument("--levels", type=int, choices=(256, 64), default=256)
    ap.add_argument("--cap-rh", type=float, default=0.99)
    ap.add_argument("--sst", type=int, choices=sorted(RCE_Q0), default=300); ap.add_argument("--days", type=float, default=100.0)
    ap.add_argument("sets", nargs="*", metavar="name=value")
    a = ap.parse_intermixed_args()
    a.dx = a.dx or (100.0 if a.case == "gate" else 1000.0)
    a.length = a.length or (204800.0 if a.case == "gate" else 96000.0)
    n = round(a.length/a.dx)
    if abs(n*a.dx-a.length) > 0.01:
        raise SystemExit("the length is not a multiple of dx")
    a.dir.mkdir(parents=True, exist_ok=True)
    zf, new = (gate if a.case == "gate" else rce)(a)
    (a.dir/"input_grid_z").write_text("".join(f"{z:.3f}\n" for z in zf))
    new.update(nx=n, ny=n, nz=len(zf)-1, ppnode=1, dx=a.dx, dy=a.dx, dz=round(zf[-1]/(len(zf)-1), 3))
    new.update(s.split("=", 1) for s in a.sets)
    write_namelist(a.dir/"namelist.input", new)
    print(f"{a.dir}: {n} x {n} x {len(zf)-1}, top {zf[-1]:.0f} m, spacing {zf[1]-zf[0]:.0f} to {zf[-1]-zf[-2]:.0f} m")


if __name__ == "__main__":
    main()
