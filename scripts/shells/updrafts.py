#!/usr/bin/env python3
"""Air around strong deep updrafts of one snapshot: what pushes the neighbouring air down?

  updrafts.py SNAPSHOT.nc FIRST.nc OUT.npz [--wmin 10] [--zlo 4000 --zhi 12000] [--workers N]

Finds the strongest w in cloud, takes the strongest first and drops any other within 4 km horizontally of one already
taken. Updrafts strongest at the lowest or highest level searched are left out: their maximum is elsewhere. Around each,
within 3 km of the vertical through the maximum and at heights relative to it, the air is sorted by its horizontal
distance to the nearest cloud edge at its level: 0 and less in cloud (0: the outermost cloudy cell), positive outside.
Circles would smear shells one or two cells wide over the irregular outline of the cloud. The mean and the standard
deviation are over updrafts, each with the same weight; `n` is the number of updrafts that have such air.
One vertical slice through the strongest updraft is kept as it is.

Fields, with upward positive: w, cloud (share with qc+qi >= 1e-5), pd: dynamic pressure perturbation (Pa), ad: its acceleration
-cp th_rho dpi_D/dz, be: effective buoyancy B - cp th_rho dpi_B/dz, b: buoyancy less its mean over the level (m/s2).
pi_B is solved as in sample.py; the dynamic part is everything else in pi' (linear and nonlinear together).
"""
import argparse
import sys
import time

import netCDF4
import numpy as np
from scipy.ndimage import distance_transform_edt

from sample import CP, G, P00, RD, RV, Poisson, coordinate, level

FIELDS = ("w", "cloud", "pd", "ad", "be", "b")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("snapshot"); ap.add_argument("first"); ap.add_argument("out")
    ap.add_argument("--wmin", type=float, default=10.0); ap.add_argument("--zlo", type=float, default=4000.0); ap.add_argument("--zhi", type=float, default=12000.0)
    ap.add_argument("--radius", type=float, default=3000.0); ap.add_argument("--height", type=float, default=3000.0)
    ap.add_argument("--workers", type=int, default=-1)
    a = ap.parse_args()
    clock = time.time()

    def log(s):
        print(f"{time.time()-clock:7.1f} s  {s}", flush=True)

    ds, d0 = netCDF4.Dataset(a.snapshot), netCDF4.Dataset(a.first)
    for d in (ds, d0):
        d.set_auto_mask(False)
    zh, xh = coordinate(ds, "zh", "lev", "z"), coordinate(ds, "xh", "lon", "x")
    nz, nx = zh.size, xh.size
    dz, dx = zh[1]-zh[0], xh[1]-xh[0]
    th0, qv0, prs0 = (np.array([level(d0, n, k).astype(float).mean() for k in range(nz)]) for n in ("th", "qv", "prs"))
    pi0 = (prs0/P00)**(RD/CP)
    thv0 = th0*(1+RV/RD*qv0)/(1+qv0)
    rho0 = prs0/(RD*thv0*pi0)

    B, thr = np.empty((nz, nx, nx), np.float32), np.empty((nz, nx, nx), np.float32)
    cloud = np.empty((nz, nx, nx), bool)
    dbm = np.empty(nz)
    for k in range(nz):
        q = {n: level(ds, n, k) for n in ("qv", "qc", "qr", "qi", "qs", "qg")}
        thr[k] = level(ds, "th", k)*(1+RV/RD*q["qv"])/(1+sum(q.values()))
        B[k] = G*(thr[k].astype(float)/thv0[k]-1)
        dbm[k] = B[k].astype(float).mean()
        cloud[k] = q["qc"]+q["qi"] >= 1e-5
    log("buoyancy and cloud")
    rho_face = 0.5*(rho0[1:]+rho0[:-1])

    def force(k):
        up = rho_face[k]*0.5*(B[k].astype(float)+B[k+1]) if k < nz-1 else 0.0
        dn = rho_face[k-1]*0.5*(B[k].astype(float)+B[k-1]) if k > 0 else 0.0
        return (up-dn)/(dz*thv0[k]*rho0[k]*CP)

    pb, pbm = Poisson(thv0*rho0, dx, dz, nx, nx, a.workers).solve(force)
    pd = np.empty((nz, nx, nx), np.float32)
    pdm = np.empty(nz)
    for k in range(nz):
        x = (level(ds, "prs", k).astype(float)/P00)**(RD/CP)-pi0[k]
        m = x.mean()
        pd[k] = (x-m)-pb[k]
        pdm[k] = m-pbm[k]
    log("pressure")

    # strongest first; w is on the levels k*dz, one below each scalar level
    k0, k1 = int(np.ceil(a.zlo/dz)), int(a.zhi/dz)
    found = []
    for k in range(k0, k1+1):
        w = level(ds, "w", k)
        j, i = np.nonzero((w >= a.wmin) & cloud[k])
        found.append(np.column_stack([w[j, i], np.full(j.size, k), j, i]))
    found = np.concatenate(found)
    found = found[np.argsort(-found[:, 0])]
    taken = []
    while len(found):
        c = found[0]
        taken.append(c)
        d = np.abs(found[:, 2:]-c[2:])*dx
        d = np.minimum(d, nx*dx-d)
        found = found[(d**2).sum(1) > 4000.0**2]
    taken = np.array(taken).reshape(-1, 4)
    edge = (taken[:, 1] == k0) | (taken[:, 1] == k1)
    log(f"{len(taken)} updrafts of {a.wmin:.0f} m/s or more, 4 km apart; {edge.sum()} left out at the first or last level")
    taken = taken[~edge]
    if not len(taken):
        raise SystemExit("none found")

    nr, nh = int(round(a.radius/dx)), int(round(a.height/dz))
    # 1.5 km more on each side, so that the nearest cloud edge is known
    pad = int(round(1500.0/dx))
    off = np.arange(-nr-pad, nr+pad+1)
    near = np.hypot(*np.meshgrid(off, off)) <= nr
    inside, outside = int(round(1000.0/dx)), int(round(1500.0/dx))
    nbin = inside+1+outside
    comp = {f: np.full((len(taken), 2*nh+1, nbin), np.nan, np.float32) for f in FIELDS}

    def around(k, jj, ii):
        """all fields on the w level k (1 .. nz-1) at the points"""
        lo, hi = (k-1,)+np.ix_(jj, ii), (k,)+np.ix_(jj, ii)
        t = 0.5*(thr[lo]+thr[hi])
        b = 0.5*(B[lo]+B[hi])-0.5*(dbm[k-1]+dbm[k])
        ab = -CP*(t*((pb[hi]-pb[lo])+(pbm[k]-pbm[k-1])))/dz+0.5*(dbm[k-1]+dbm[k])
        rho, thv = rho_face[k-1], 0.5*(thv0[k-1]+thv0[k])
        return {"cloud": 0.5*(cloud[lo].astype(np.float32)+cloud[hi]), "b": b, "be": b+ab,
                "pd": rho*CP*thv*0.5*(pd[lo]+pd[hi]), "ad": -CP*t*((pd[hi]-pd[lo])+(pdm[k]-pdm[k-1]))/dz}

    levels = {}
    for n, (_, k, j, i) in enumerate(taken.astype(int)):
        for h in range(-nh, nh+1):
            if 1 <= k+h <= nz-1:
                levels.setdefault(k+h, []).append((n, h+nh, (j+off) % nx, (i+off) % nx))
    for k in sorted(levels):
        w = level(ds, "w", k)
        for n, h, jj, ii in levels[k]:
            f = around(k, jj, ii)
            f["w"] = w[np.ix_(jj, ii)]
            c = cloud[k-1][np.ix_(jj, ii)] | cloud[k][np.ix_(jj, ii)]
            if not c.any():
                continue
            d = np.where(c, 1-distance_transform_edt(c), distance_transform_edt(~c))
            b = np.rint(d).astype(int)+inside
            ok = near & (b >= 0) & (b < nbin)
            m = np.bincount(b[ok], minlength=nbin)
            for name in FIELDS:
                v = np.bincount(b[ok], f[name][ok].astype(float), nbin)
                comp[name][n, h, m > 0] = (v/np.maximum(m, 1))[m > 0]
    log("means by distance to the cloud edge")

    # slice in x through the strongest
    _, k, j, i = taken[0].astype(int)
    ii = (i+np.arange(-2*nr, 2*nr+1)) % nx
    cut = {f: np.zeros((nz-1, ii.size), np.float32) for f in FIELDS}
    for m in range(1, nz):
        f = around(m, np.array([j]), ii)
        f["w"] = level(ds, "w", m)[j, ii]
        for name in FIELDS:
            cut[name][m-1] = np.asarray(f[name]).ravel()
    np.savez_compressed(a.out, time=float(ds["time"][0]), dx=dx, dz=dz, distance=np.arange(-inside, outside+1)*dx, n=np.isfinite(comp["w"]).sum(0), h=np.arange(-nh, nh+1)*dz,
                        updrafts=taken, slice_x=np.arange(-2*nr, 2*nr+1)*dx, slice_z=np.arange(1, nz)*dz,
                        **{"mean_"+f: np.nanmean(v, 0) for f, v in comp.items()}, **{"sd_"+f: np.nanstd(v, 0) for f, v in comp.items()},
                        **{"slice_"+f: v for f, v in cut.items()})
    log("written")


if __name__ == "__main__":
    sys.exit(main())
