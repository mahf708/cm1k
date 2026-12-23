#!/usr/bin/env python3
"""Vertical accelerations and shell masks of one snapshot, sampled at the parcels.

  sample.py SNAPSHOT.nc PARCELS.bin FIRST.nc OUT.npz [--workers N] [--swap-yz]

After Mulhern et al. (2026, ACP 26, 13959) and their scripts (figshare 30179989 and
30032422), with the periodic domain and flat ground of their runs. The pressure
perturbation pi' = pi - pi0 is split into the parts due to buoyancy (B), to the shear of the
first profile (DL), and the rest (DN):

  div(rho0 cp thv0 grad pi_B)  =  d(rho0 B)/dz            no flux of rho0 B - rho0 cp thv0 dpi/dz at the ground and top
  div(rho0 cp thv0 grad pi_DL) = -2 rho0 (dU/dz dw/dx + dV/dz dw/dy)
  pi_DN = pi' - pi_B - pi_DL

and each gives an acceleration -cp th_rho dpi/dz on w levels. FFT in x and y (with the
eigenvalues of the second differences), tridiagonal in z, double precision.

Differences from the authors' code: the factor 2 in DL is there (they leave it out; halve DL and
add that half to DN to get their split), differences across the periodic edge use the right points,
the top level has its forcing, and the horizontal mean is solved exactly instead of through a singular matrix.

The mean of B over a level, which budget.py moves from B to the pressure: `dbm` is the mean of all of B, as the paper
says; `db` has the potential temperature only, as in their ShellAnalysis.ipynb. Their TrajectoryInterpolation.ipynb
exchanges y and z within the grid cell when it takes the pressure terms to the parcels (np.meshgrid without
indexing="ij"); --swap-yz also writes the terms taken that way (vb_yz, vl_yz, vn_yz), to see what it does.

Shell masks (levels of the scalars): w < 0, qc+qi < 1e-5, qr < 3e-5, and within a given distance of cloud
(qc+qi >= 1e-5): `authors`: next to it (six neighbours), or beside such a point in the horizontal; `m200`,
`m400`: horizontal distance to cloud at the same level of at most 200 and 400 m (so not tied to the grid spacing).
"""
import argparse
import sys
import time

import netCDF4
import numpy as np
from scipy import fft
from scipy.ndimage import binary_dilation

RD, RV, CP, G, P00 = 287.04, 461.5, 1005.7, 9.81, 1.0e5     # CM1's


def level(ds, name, k):
    return np.asarray(ds[name][0, k], dtype=np.float32)


def coordinate(ds, *names):
    for n in names:
        if n in ds.variables:
            x = np.asarray(ds[n][:], dtype=float)
            return x*1000.0 if getattr(ds[n], "units", "m") == "km" else x
    raise SystemExit(f"none of {names} in the file")


class Poisson:
    """a(k) (p(k+1)-p(k)) - b(k) (p(k)-p(k-1)) + L p(k) = f(k), zero flux at both ends."""

    def __init__(self, thrho, dx, dz, nx, ny, workers):
        nz = thrho.size
        self.nx, self.ny, self.nz, self.w = nx, ny, nz, workers
        face = 0.5*(thrho[1:]+thrho[:-1])
        self.up = np.append(face, 0.0)/(thrho*dz*dz)
        self.dn = np.insert(face, 0, 0.0)/(thrho*dz*dz)
        self.face, self.thrho, self.dz = face, thrho, dz
        lx = (2*np.cos(2*np.pi*np.arange(nx//2+1)/nx)-2)/dx**2
        ly = (2*np.cos(2*np.pi*np.arange(ny)/ny)-2)/dx**2
        self.lap = lx[None, :]+ly[:, None]

    def solve(self, forcing):
        """forcing(k) gives a level (ny, nx); returns pi as float32 (nz, ny, nx)."""
        nz, w = self.nz, self.w
        shape = (nz,)+self.lap.shape
        c = np.empty(shape)
        d = np.empty(shape, dtype=complex)
        mean = np.empty(nz)
        for k in range(nz):
            f = fft.rfft2(np.asarray(forcing(k), dtype=float), workers=w)
            mean[k] = f[0, 0].real/(self.nx*self.ny)
            b = self.lap-self.up[k]-self.dn[k]
            b[0, 0] = -1.0         # the mean is done below
            if k == 0:
                c[k] = -self.up[k]/b
                d[k] = f/b
            else:
                m = b+self.dn[k]*c[k-1]
                m[0, 0] = -1.0
                c[k] = -self.up[k]/m
                d[k] = (f-self.dn[k]*d[k-1])/m
        out = np.empty((nz, self.ny, self.nx), dtype=np.float32)
        # the mean: face(k) (p(k+1)-p(k)) / dz^2 = sum of thrho f up to k
        pm = np.concatenate([[0.0], np.cumsum(np.cumsum(self.thrho*mean)[:-1]*self.dz**2/self.face)])
        for k in range(nz-1, -1, -1):
            if k < nz-1:
                d[k] += c[k]*d[k+1]
            x = d[k].copy()
            x[0, 0] = pm[k]*self.nx*self.ny
            # differences in z are taken later: keep double precision in the mean, which is much larger
            x[0, 0] = 0.0
            out[k] = fft.irfft2(x, s=(self.ny, self.nx), workers=w)
        return out, pm


def ddx(a, dx):
    return (np.roll(a, -1, 1)-np.roll(a, 1, 1))/(2*dx)


def ddy(a, dx):
    return (np.roll(a, -1, 0)-np.roll(a, 1, 0))/(2*dx)


def disc(r):
    n = int(r+1e-6)
    y, x = np.mgrid[-n:n+1, -n:n+1]
    return x*x+y*y <= r*r+1e-6


def dilate(a, s):
    n = s.shape[0]//2
    if n == 0:
        return a.copy()
    return binary_dilation(np.pad(a, n, mode="wrap"), s)[n:-n, n:-n]


def masks(cloud, clear, w, dx):
    """level-by-level generator input: lists of three levels of `cloud`; clear and w of the middle one"""
    lo, mid, up = cloud
    ok = clear & (w < 0)
    cross = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], bool)
    border = dilate(mid, cross)
    if lo is not None:
        border |= lo
    if up is not None:
        border |= up
    first = ok & border
    m = (dilate(first, cross) | first) & ok
    bits = m.astype(np.uint8)
    for n, width in enumerate((200.0, 400.0)):
        bits |= ((dilate(mid, disc(width/dx)) & ok).astype(np.uint8) << (n+1))
    return bits


class Sampler:
    """Trilinear weights (periodic in x and y) for the parcels, level by level."""

    def __init__(self, x, y, z, x0, dx, nx, dz, nz):
        fx, fy = (x-x0)/dx-0.5, (y-x0)/dx-0.5
        i, j = np.floor(fx).astype(np.int32), np.floor(fy).astype(np.int32)
        self.rx, self.ry = (fx-i).astype(np.float32), (fy-j).astype(np.float32)
        self.i, self.j, self.nx = i % nx, j % nx, nx
        self.near_i, self.near_j = np.rint(fx).astype(np.int32) % nx, np.rint(fy).astype(np.int32) % nx
        self.z, self.dz, self.nz, self.n = z, dz, nz, x.size
        self.groups = {}

    def group(self, stag):
        if stag not in self.groups:
            fz = self.z/self.dz-(0.0 if stag else 0.5)
            k = np.clip(np.floor(fz).astype(np.int32), 0, (self.nz if stag else self.nz-1)-1)
            order = np.argsort(k, kind="stable")
            edges = np.searchsorted(k[order], np.arange(self.nz+2))
            self.groups[stag] = (np.clip(fz-k, 0, 1).astype(np.float32), order, edges)
        return self.groups[stag]

    def add(self, out, a, k, stag, swap=False):
        """adds the contribution of level k (0-based) of a field to out; swap: with y and z exchanged in the cell"""
        rz, order, edges = self.group(stag)
        for kk, upper in ((k, False), (k-1, True)):
            if kk < 0 or kk+1 >= edges.size:
                continue
            p = order[edges[kk]:edges[kk+1]]
            if p.size == 0:
                continue
            i, j, rx, ry, up = self.i[p], self.j[p], self.rx[p], self.ry[p], rz[p]
            if swap:
                ry, up = up, ry
            i1, j1 = (i+1) % self.nx, (j+1) % self.nx
            v = (a[j, i]*(1-rx)+a[j, i1]*rx)*(1-ry)+(a[j1, i]*(1-rx)+a[j1, i1]*rx)*ry
            out[p] += v*(up if upper else 1-up)

    def nearest(self, out, a, k):
        if not hasattr(self, "nz_order"):
            kn = np.clip((self.z/self.dz).astype(np.int32), 0, self.nz-1)
            self.nz_order = np.argsort(kn, kind="stable")
            self.nz_edges = np.searchsorted(kn[self.nz_order], np.arange(self.nz+1))
        p = self.nz_order[self.nz_edges[k]:self.nz_edges[k+1]]
        out[p] = a[self.near_j[p], self.near_i[p]]


def read_parcels(path):
    with open(path, "rb") as f:
        if f.read(8) != b"cm1kprcl":
            raise SystemExit(f"{path} is not a parcel file")
        n, = np.frombuffer(f.read(8), "<i8")
        t, = np.frombuffer(f.read(8), "<f8")
        _, size = np.frombuffer(f.read(8), "<i4")
        p = np.frombuffer(f.read(), f"<f{size}")
    if p.size != 3*n:
        raise SystemExit(f"{path} is cut short")
    return t, p.reshape(3, n)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("snapshot"); ap.add_argument("parcels"); ap.add_argument("first"); ap.add_argument("out")
    ap.add_argument("--workers", type=int, default=-1)
    ap.add_argument("--swap-yz", action="store_true", help="also the pressure terms with y and z exchanged in the cell")
    ap.add_argument("--closure", action="store_true", help="small domains: also solve for the dynamic pressure from the winds, and print how it compares with pi' - pi_B")
    a = ap.parse_args()
    clock = time.time()

    def log(s):
        print(f"{time.time()-clock:7.1f} s  {s}", flush=True)

    ds, d0 = netCDF4.Dataset(a.snapshot), netCDF4.Dataset(a.first)
    for d in (ds, d0):
        d.set_auto_mask(False)
    zh, xh = coordinate(ds, "zh", "lev", "z"), coordinate(ds, "xh", "lon", "x")
    nz, nx = zh.size, xh.size
    ny = ds["th"].shape[2]
    if nx != ny:
        raise SystemExit("made for nx = ny")
    dz, dx = zh[1]-zh[0], xh[1]-xh[0]
    if np.abs(np.diff(zh)-dz).max() > 1e-3*dz:
        raise SystemExit("made for equal layers")
    t, pos = read_parcels(a.parcels)
    ts = float(ds["time"][0])
    if abs(t-ts) > 0.51:
        raise SystemExit(f"snapshot at {ts} s, parcels at {t} s")

    # base state: the first output, as the authors
    th0, qv0, prs0, u0, v0 = (np.array([level(d0, n, k).astype(float).mean() for k in range(nz)]) for n in ("th", "qv", "prs", "u", "v"))
    pi0 = (prs0/P00)**(RD/CP)
    thv0 = th0*(1+RV/RD*qv0)/(1+qv0)
    rho0 = prs0/(RD*thv0*pi0)
    thrho = thv0*rho0
    dudz, dvdz = (np.gradient(x, dz) for x in (u0, v0))

    B, thr = np.empty((nz, ny, nx), np.float32), np.empty((nz, ny, nx), np.float32)
    dB, dBm = np.empty(nz), np.empty(nz)
    P = Sampler(pos[0].astype(float), pos[1].astype(float), pos[2].astype(float), xh[0]-0.5*dx, dx, nx, dz, nz)
    res = {n: np.zeros(P.n, np.float32) for n in ("w", "b", "vb", "vl", "vt", "db", "dbm")}
    if a.swap_yz:
        res.update({n+"_yz": np.zeros(P.n, np.float32) for n in ("vb", "vl", "vt")})
    res["shell"] = np.zeros(P.n, np.uint8)
    cl = [None, None, None]
    keep = {}

    def middle(k):       # w of the staggered levels k and k+1 at the scalar level
        return 0.5*(wf(k)+wf(k+1))

    memo = {}

    def wf(k):
        if k not in memo:
            for old in [o for o in memo if o < k-2]:
                del memo[old]
            memo[k] = level(ds, "w", k)
        return memo[k]

    def finish_masks(k):
        res_bits = masks(cl, keep.pop(k), middle(k), dx)
        P.nearest(res["shell"], res_bits, k)

    for k in range(nz):
        th, qv = level(ds, "th", k), level(ds, "qv", k)
        q = {n: level(ds, n, k) for n in ("qc", "qr", "qi", "qs", "qg")}
        load = sum(q.values())
        thr[k] = th*(1+RV/RD*qv)/(1+qv+load)
        B[k] = G*(thr[k].astype(float)/thv0[k]-1)
        dB[k] = G*(th.astype(float).mean()-th0[k])/th0[k]
        dBm[k] = B[k].astype(float).mean()
        wet = q["qc"]+q["qi"]
        keep[k] = (wet < 1e-5) & (q["qr"] < 3e-5)
        cl = [cl[1], cl[2], wet >= 1e-5]
        if k > 0:
            finish_masks(k-1)
        P.add(res["b"], B[k], k, False)
        P.add(res["db"], np.full((ny, nx), dB[k], np.float32), k, False)
        P.add(res["dbm"], np.full((ny, nx), dBm[k], np.float32), k, False)
    cl = [cl[1], cl[2], None]
    finish_masks(nz-1)
    memo.clear()
    for k in range(nz+1):
        P.add(res["w"], level(ds, "w", k), k, True)
    log("buoyancy, masks and w")

    solver = Poisson(thrho, dx, dz, nx, ny, a.workers)
    rho_face = 0.5*(rho0[1:]+rho0[:-1])

    def force_b(k):
        up = rho_face[k]*0.5*(B[k].astype(float)+B[k+1]) if k < nz-1 else 0.0
        dn = rho_face[k-1]*0.5*(B[k].astype(float)+B[k-1]) if k > 0 else 0.0
        return (up-dn)/(dz*thrho[k]*CP)

    def force_l(k):
        w = middle(k)
        return -2*rho0[k]*(dudz[k]*ddx(w, dx)+dvdz[k]*ddy(w, dx))/(thrho[k]*CP)

    face_thr = lambda k: 0.5*(thr[k]+thr[k-1])       # at w level k = 1 .. nz-1

    def accelerate(name, p, pm):
        """-cp th_rho dp/dz at the w levels, to the parcels; 0 (or -B for the buoyant part) at the ground"""
        for k in range(nz+1):
            if 0 < k < nz:
                g = -CP*face_thr(k)*((p[k]-p[k-1])+(pm[k]-pm[k-1]))/dz
            elif name == "vb":
                g = -B[0 if k == 0 else nz-1]
            else:
                g = np.zeros((ny, nx), np.float32)
            g = np.asarray(g, dtype=np.float32)
            P.add(res[name], g, k, True)
            if a.swap_yz:
                P.add(res[name+"_yz"], g, k, True, swap=True)

    pb, pbm = solver.solve(force_b)
    accelerate("vb", pb, pbm)
    vbm = max(abs((pbm[k]-pbm[k-1])/dz*CP*0.5*(thv0[k]+thv0[k-1])-(dBm[k]+dBm[k-1])/2) for k in range(1, nz))
    log(f"buoyant pressure; |mean VPG_B + mean B| <= {vbm:.1e} m/s2")
    pl, plm = solver.solve(force_l)
    accelerate("vl", pl, plm)
    log("linear dynamic pressure")

    # total: pi' of the model
    total = np.empty((nz, ny, nx), np.float32)
    tm = np.empty(nz)
    for k in range(nz):
        x = (level(ds, "prs", k).astype(float)/P00)**(RD/CP)-pi0[k]
        tm[k] = x.mean()
        total[k] = x-tm[k]
    accelerate("vt", total, tm)
    for e in ("", "_yz") if a.swap_yz else ("",):
        res["vn"+e] = res.pop("vt"+e)-res["vb"+e]-res["vl"+e]
    # B at the ground from the lowest level: the sum B + VPG is 0 there
    log("all accelerations at the parcels")

    if a.closure:      # all levels in memory in double precision: for small domains
        U, V, W = (np.asarray(ds[n][0], dtype=float) for n in ("u", "v", "w"))
        U, V = U[:, :, :nx], V[:, :ny]
        R, F = rho0[:, None, None], np.concatenate([[rho0[0]], rho_face, [rho0[-1]]])[:, None, None]
        xm, xp, ym, yp = (lambda q: np.roll(q, 1, 2)), (lambda q: np.roll(q, -1, 2)), (lambda q: np.roll(q, 1, 1)), (lambda q: np.roll(q, -1, 1))
        wall = np.zeros((1, ny, nx))

        def ddz(flux):                    # flux at the inner w levels, none through the ground and top
            f = np.concatenate([wall, flux, wall])
            return (f[1:]-f[:-1])/dz

        # -div(rho0 u u) with second-order fluxes on the model's staggered grid
        uu, vv = R*(0.5*(U+xp(U)))**2, R*(0.5*(V+yp(V)))**2
        uv = R*0.25*(U+ym(U))*(V+xm(V))
        uw = F*0.5*(W+xm(W)); vw = F*0.5*(W+ym(W))
        uw, vw = uw[1:-1]*0.5*(U[1:]+U[:-1]), vw[1:-1]*0.5*(V[1:]+V[:-1])
        au = -((uu-xm(uu))/dx+(yp(uv)-uv)/dx+ddz(uw))
        av = -((xp(uv)-uv)/dx+(vv-ym(vv))/dx+ddz(vw))
        ww = R*(0.5*(W[1:]+W[:-1]))**2
        aw = -((xp(uw)-uw)/dx+(yp(vw)-vw)/dx+(ww[1:]-ww[:-1])/dz)
        force = ((xp(au)-au)/dx+(yp(av)-av)/dx+ddz(aw))/(thrho[:, None, None]*CP)
        pd, _ = solver.solve(lambda k: force[k])
        rest = total-pb
        for k in range(0, nz, max(1, nz//12)):
            r, s, q = rest[k]-rest[k].mean(), pd[k]-pd[k].mean(), total[k]-total[k].mean()
            print(f"  z {zh[k]:7.0f}  rms pi' {q.std():.2e}  pi'-pi_B {r.std():.2e}  dynamic, from the winds {s.std():.2e}  correlation {np.corrcoef(r.ravel(), s.ravel())[0, 1]:.3f}  slope {np.vdot(s, r)/max(np.vdot(s, s), 1e-30):.3f}")
        log("closure")

    np.savez(a.out, time=t, x=pos[0], y=pos[1], z=pos[2], **res)
    log("written")


if __name__ == "__main__":
    sys.exit(main())
