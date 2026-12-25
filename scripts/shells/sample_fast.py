#!/usr/bin/env python3
"""sample.py with all levels in parallel (forked processes, arrays in shared memory).

  sample_fast.py SNAPSHOT.nc PARCELS.bin FIRST.nc OUT.npz [--workers N]

Same method and output: it takes the functions of sample.py and does the sums in the same order, so the results have
the same bits (checked on Frontier for one snapshot at 50 m and one at 100 m). A 50 m snapshot of 4000 x 4000 x 400 points takes
4 to 7 minutes on a node with 56 workers, sample.py 48; it needs about 200 GB. No --swap-yz and no --closure. Set OMP_NUM_THREADS=1.
Write to a temporary name and rename it afterwards, so that a job cut short leaves no broken sample behind.
"""
import argparse, mmap, os, sys, time
import multiprocessing as mp
import netCDF4
import numpy as np
from scipy import fft
import sample as S
from sample import RD, RV, CP, G, P00, level, ddx, ddy

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for n in ("snapshot", "parcels", "first", "out"): ap.add_argument(n)
ap.add_argument("--workers", type=int, default=os.cpu_count())
a = ap.parse_args()
clock = time.time()


def log(s): print(f"{time.time()-clock:7.1f} s  {s}", flush=True)


def shared(shape, dtype):
    n = int(np.prod(shape))*np.dtype(dtype).itemsize
    return np.frombuffer(mmap.mmap(-1, max(n, 1)), dtype=dtype, count=int(np.prod(shape))).reshape(shape)


def run(f, items):
    """f(i) for all items in forked processes; everything they give back is in shared arrays"""
    items = list(items); ctx = mp.get_context("fork"); nxt = ctx.Value("i", 0)

    def work():
        global DS
        DS = netCDF4.Dataset(a.snapshot); DS.set_auto_mask(False)
        while True:
            with nxt.get_lock():
                i = nxt.value; nxt.value += 1
            if i >= len(items): break
            f(items[i])
        sys.stdout.flush(); os._exit(0)
    ps = [ctx.Process(target=work) for _ in range(min(a.workers, len(items)))]
    for p in ps: p.start()
    for p in ps: p.join()
    if any(p.exitcode for p in ps): raise SystemExit(f"a worker failed in {f.__name__}: {[p.exitcode for p in ps]}")


ds, d0 = netCDF4.Dataset(a.snapshot), netCDF4.Dataset(a.first)
for d in (ds, d0): d.set_auto_mask(False)
zh, xh = S.coordinate(ds, "zh", "lev", "z"), S.coordinate(ds, "xh", "lon", "x")
nz, nx = zh.size, xh.size; ny = ds["th"].shape[2]
if nx != ny: raise SystemExit("made for nx = ny")
dz, dx = zh[1]-zh[0], xh[1]-xh[0]
if np.abs(np.diff(zh)-dz).max() > 1e-3*dz: raise SystemExit("made for equal layers")
t, pos = S.read_parcels(a.parcels); ts = float(ds["time"][0])
if abs(t-ts) > 0.51: raise SystemExit(f"snapshot at {ts} s, parcels at {t} s")
base = shared((5, nz), float); names0 = ("th", "qv", "prs", "u", "v")
ds.close(); d0.close()


def first(ik):
    with netCDF4.Dataset(a.first) as f0:
        f0.set_auto_mask(False); base[ik] = level(f0, names0[ik[0]], ik[1]).astype(float).mean()


run(first, [(i, k) for i in range(5) for k in range(nz)])
th0, qv0, prs0, u0, v0 = base
pi0 = (prs0/P00)**(RD/CP); thv0 = th0*(1+RV/RD*qv0)/(1+qv0); rho0 = prs0/(RD*thv0*pi0); thrho = thv0*rho0
dudz, dvdz = (np.gradient(x, dz) for x in (u0, v0))
P = S.Sampler(pos[0].astype(float), pos[1].astype(float), pos[2].astype(float), xh[0]-0.5*dx, dx, nx, dz, nz)
P.group(True); P.group(False)
kn = np.clip((P.z/P.dz).astype(np.int32), 0, nz-1); P.nz_order = np.argsort(kn, kind="stable"); P.nz_edges = np.searchsorted(kn[P.nz_order], np.arange(nz+1))
log(f"base state and parcels: {nz} levels of {nx} x {ny}, {P.n} parcels")

B, thr = shared((nz, ny, nx), np.float32), shared((nz, ny, nx), np.float32)
cloud, clear = shared((nz, ny, nx), bool), shared((nz, ny, nx), bool)
dB, dBm = shared(nz, float), shared(nz, float)
shell = shared(P.n, np.uint8)
# contributions of the level below and of the level above; sample.py adds them in that order to 0
part = {n: (shared(P.n, np.float32), shared(P.n, np.float32)) for n in ("w", "b", "vb", "vl", "vt", "db", "dbm")}


def add(name, f, k, stag):
    rz, order, edges = P.group(stag)
    for kk, upper in ((k, False), (k-1, True)):
        if kk < 0 or kk+1 >= edges.size: continue
        p = order[edges[kk]:edges[kk+1]]
        if p.size == 0: continue
        i, j, rx, ry, up = P.i[p], P.j[p], P.rx[p], P.ry[p], rz[p]
        i1, j1 = (i+1) % nx, (j+1) % nx
        v = (f[j, i]*(1-rx)+f[j, i1]*rx)*(1-ry)+(f[j1, i]*(1-rx)+f[j1, i1]*rx)*ry
        part[name][int(upper)][p] = v*(up if upper else 1-up)


def middle(k): return 0.5*(level(DS, "w", k)+level(DS, "w", k+1))


def thermo(k):
    th, qv = level(DS, "th", k), level(DS, "qv", k)
    q = {n: level(DS, n, k) for n in ("qc", "qr", "qi", "qs", "qg")}
    load = sum(q.values())
    thr[k] = th*(1+RV/RD*qv)/(1+qv+load)
    B[k] = G*(thr[k].astype(float)/thv0[k]-1)
    dB[k] = G*(th.astype(float).mean()-th0[k])/th0[k]
    dBm[k] = B[k].astype(float).mean()
    wet = q["qc"]+q["qi"]
    clear[k] = (wet < 1e-5) & (q["qr"] < 3e-5); cloud[k] = wet >= 1e-5
    add("b", B[k], k, False)
    add("db", np.full((ny, nx), dB[k], np.float32), k, False)
    add("dbm", np.full((ny, nx), dBm[k], np.float32), k, False)


def shells(k):
    P.nearest(shell, S.masks([cloud[k-1] if k else None, cloud[k], cloud[k+1] if k < nz-1 else None], clear[k], middle(k), dx), k)


def velocity(k): add("w", level(DS, "w", k), k, True)


run(thermo, range(nz)); log("buoyancy")
run(shells, range(nz)); log("masks")
run(velocity, range(nz+1)); log("w")

A = S.Poisson(thrho, dx, dz, nx, ny, 1)
c, d = shared((nz,)+A.lap.shape, float), shared((nz,)+A.lap.shape, complex)
field, mean, tm = shared((nz, ny, nx), np.float32), shared(nz, float), shared(nz, float)
rows = np.array_split(np.arange(ny), 4*a.workers)
rho_face = 0.5*(rho0[1:]+rho0[:-1])


def force_b(k):
    up = rho_face[k]*0.5*(B[k].astype(float)+B[k+1]) if k < nz-1 else 0.0
    dn = rho_face[k-1]*0.5*(B[k].astype(float)+B[k-1]) if k > 0 else 0.0
    return (up-dn)/(dz*thrho[k]*CP)


def force_l(k):
    w = middle(k)
    return -2*rho0[k]*(dudz[k]*ddx(w, dx)+dvdz[k]*ddy(w, dx))/(thrho[k]*CP)


def solve(forcing):
    def forward(k):
        d[k] = fft.rfft2(np.asarray(forcing(k), dtype=float), workers=1)
        mean[k] = d[k][0, 0].real/(nx*ny)

    def sweep(r):
        s = slice(r[0], r[-1]+1); lap = A.lap[s]
        for k in range(nz):
            m = lap-A.up[k]-A.dn[k]
            if k: m = m+A.dn[k]*c[k-1, s]
            if r[0] == 0: m[0, 0] = -1.0
            c[k, s] = -A.up[k]/m
            d[k, s] = (d[k, s]-A.dn[k]*d[k-1, s])/m if k else d[k, s]/m
        for k in range(nz-2, -1, -1): d[k, s] += c[k, s]*d[k+1, s]

    def back(k):
        x = d[k].copy(); x[0, 0] = 0.0
        field[k] = fft.irfft2(x, s=(ny, nx), workers=1)
    run(forward, range(nz)); run(sweep, [r for r in rows if r.size]); run(back, range(nz))
    return np.concatenate([[0.0], np.cumsum(np.cumsum(thrho*mean)[:-1]*dz**2/A.face)])


def accelerate(name, pm):
    def one(k):
        if 0 < k < nz: g = -CP*(0.5*(thr[k]+thr[k-1]))*((field[k]-field[k-1])+(pm[k]-pm[k-1]))/dz
        elif name == "vb": g = -B[0 if k == 0 else nz-1]
        else: g = np.zeros((ny, nx), np.float32)
        add(name, np.asarray(g, dtype=np.float32), k, True)
    run(one, range(nz+1))


pbm = solve(force_b); accelerate("vb", pbm)
vbm = max(abs((pbm[k]-pbm[k-1])/dz*CP*0.5*(thv0[k]+thv0[k-1])-(dBm[k]+dBm[k-1])/2) for k in range(1, nz))
log(f"buoyant pressure; |mean VPG_B + mean B| <= {vbm:.1e} m/s2")
accelerate("vl", solve(force_l)); log("linear dynamic pressure")


def pressure(k):
    x = (level(DS, "prs", k).astype(float)/P00)**(RD/CP)-pi0[k]
    tm[k] = x.mean(); field[k] = x-tm[k]


run(pressure, range(nz)); accelerate("vt", tm)
res = {n: (np.zeros(P.n, np.float32)+lo)+up for n, (lo, up) in part.items()}
res["shell"] = shell; res["vn"] = res.pop("vt")-res["vb"]-res["vl"]
log("all accelerations at the parcels")
np.savez(a.out, time=t, x=pos[0], y=pos[1], z=pos[2], **res)
log("written")
