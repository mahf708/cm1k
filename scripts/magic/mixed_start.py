#!/usr/bin/env python3
"""A well-mixed start with a cloud for the MAGIC case.

    mixed_start.py <case dir of make_case.sh> <new case dir> [--base 550] [--smeared-to 1150] [--jump 10]

The sounding in the IOP file comes from a coarse analysis: no cloud, and an inversion spread over about 600 to 1150 m. The model then
needs 2 to 3 h to form the cloud. This script writes a sounding with constant theta_l and total water below an inversion of --jump metres. The inversion
height and the two values follow from three conditions: the mass integrals of theta and vapour from 0 to 1500 m are those of the file, and the cloud base
is at --base. Between the inversion and --smeared-to the profile is the line through the file's values there and 200 m higher; from there up, and
for the wind and the surface pressure everywhere, it is the file's. The latent heat of the cloud is not counted in the integral of theta.
"""
import argparse, pathlib, shutil
import numpy as np

RD, RV, CP, G, LV, P00 = 287.04, 461.5, 1005.7, 9.81, 2.501e6, 1.0e5
DEPTH = 1500.0      # m, of the integrals


def integral(y, x):
    return float(np.sum(0.5*(y[1:] + y[:-1])*np.diff(x)))


def pressure(z, thv, ps):
    """pressure (Pa) and Exner function in hydrostatic balance"""
    exner = (ps/P00)**(RD/CP) - np.r_[0.0, np.cumsum(G/CP/(0.5*(thv[1:] + thv[:-1]))*np.diff(z))]
    return P00*exner**(CP/RD), exner


def saturation(T, p):
    e = 611.2*np.exp(17.67*(T - 273.15)/(T - 29.65))
    return 0.622*e/(p - e)


def cloud(z, thl, qt, ps):
    """liquid water (kg/kg) of air with theta_l and total water in saturation adjustment"""
    p, exner = pressure(z, thl*(1 + 0.608*qt), ps)
    ql = np.zeros_like(z)
    for _ in range(60):
        T = thl*exner + LV/CP*ql
        qs = saturation(T, p)
        ql = np.maximum(0.0, ql + (qt - ql - qs)/(1 + LV**2*qs/(CP*RV*T*T)))
    return ql


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("case", type=pathlib.Path); a.add_argument("out", type=pathlib.Path)
    a.add_argument("--base", type=float, default=550.0, help="cloud base (m)")
    a.add_argument("--smeared-to", type=float, default=1150.0, help="top of the file's smeared inversion (m)")
    a.add_argument("--jump", type=float, default=10.0, help="thickness of the new inversion (m)")
    a = a.parse_args()
    rows = [list(map(float, r.split())) for r in (a.case/"input_sounding").read_text().splitlines() if r.strip()]
    ps, snd = 100.0*rows[0][0], np.array(rows[1:])                                # z, theta, vapour (g/kg), u, v

    z = np.arange(0.0, DEPTH + 1, 2.5)
    at = lambda h, c: np.interp(h, snd[:, 0], snd[:, c])
    th, q = at(z, 1), at(z, 2)/1000
    p, exner = pressure(z, th*(1 + 0.608*q), ps)
    rho = p/(RD*th*exner*(1 + 0.608*q))
    mass = lambda x: integral(rho*x, z)
    def above(c):                                                                 # the file's profile without the smeared inversion
        lo, hi = at(a.smeared_to, c), at(a.smeared_to + 200, c)
        return np.where(z < a.smeared_to, lo + (z - a.smeared_to)/200*(hi - lo), at(z, c))
    th_up, q_up = above(1), above(2)/1000

    def profile(h):
        w = np.clip((z - h)/a.jump, 0, 1)                                         # 0 in the layer, 1 above
        thl, qt = ((mass(x) - mass(w*up))/mass(1 - w) for x, up in ((th, th_up), (q, q_up)))
        return thl, qt, (1 - w)*thl + w*th_up, (1 - w)*qt + w*q_up
    def base(h):
        wet = np.flatnonzero(cloud(z, *profile(h)[2:], ps) > 1e-6)
        return z[wet[0]] if len(wet) else np.inf
    heights = np.arange(700.0, 1100.0, 5.0)
    off = [abs(base(h) - a.base) for h in heights]
    if min(off) > 25: raise SystemExit(f"mixed_start: no inversion between 700 and 1100 m gives a cloud base near {a.base:.0f} m")
    h = float(heights[int(np.argmin(off))])
    thl, qt, thl_z, qt_z = profile(h)
    ql = cloud(z, thl_z, qt_z, ps)
    wet = z[ql > 1e-6]
    print(f"inversion {h:.0f} m, theta_l {thl:.2f} K, total water {1000*qt:.2f} g/kg, cloud {wet[0]:.0f} to {wet[-1]:.0f} m, liquid water path {1000*mass(ql):.0f} g/m2")
    print(f"integrals 0 to {DEPTH:.0f} m, file and new: theta {mass(th):.5g} {mass(thl_z):.5g} K kg/m2, water {mass(q):.5g} {mass(qt_z):.5g} kg/m2")

    shutil.copytree(a.case, a.out, dirs_exist_ok=True)
    levels = sorted({snd[0, 0], *np.arange(100.0, 900.0, 100.0)[np.arange(100.0, 900.0, 100.0) < h], h, h + a.jump, a.smeared_to,
                     *(x for x in np.arange(900.0, a.smeared_to, 50.0) if x > h + a.jump + 5), *(x for x in snd[:, 0] if x > a.smeared_to + 1)})
    with open(a.out/"input_sounding", "w") as f:
        f.write(f"{ps/100:.3f} {thl:.4f} {1000*qt:.5f}\n")
        for x in levels:
            t, r = (np.interp(x, z, thl_z), 1000*np.interp(x, z, qt_z)) if x < a.smeared_to else (at(x, 1), at(x, 2))
            f.write(f"{x:.2f} {t:.4f} {r:.6g} {at(x, 3):.4f} {at(x, 4):.4f}\n")
    for n in ("namelist.input", "iop.nml"):
        text = (a.out/n).read_text()
        if text.count("snd_thl_qt = 0") != 1: raise SystemExit(f"mixed_start: {n} does not have snd_thl_qt = 0 once")
        (a.out/n).write_text(text.replace("snd_thl_qt = 0", "snd_thl_qt = 1"))


if __name__ == "__main__":
    main()
