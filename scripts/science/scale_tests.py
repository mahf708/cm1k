#!/usr/bin/env python3
"""Offline scale tests on saved 3-D cm1k states. Post-processing only: the flow does not respond.

scale_tests.py FILE [FILE ...] --dx M --dz M --nd CM3 --irain-run 0|1 --out PREFIX [--blocks 1 2 4 8] [--ztop M] [--zcloud Z1 Z2]

FILE: a cm1k restart file (qa_qc, qa_qr, qa_qv, tha, prs, rho, ua, wa ...) or a snapshot (qc, qr, qv, th, prs, rho, uinterp/winterp or w).
Names are looked up; the script stops if one is missing. Uniform dz is needed for the path integrals (give --dz), top 5 levels are left out.

Test A, closure on filtered fields. qc, qr and rho are averaged over n x n columns (levels untouched), then KK2000 and SB2001 autoconversion and
  accretion, coded as in src/cm1k/microphysics/cm1k_morrison.cpp, are applied. E_n = <rate(filtered)> / <rate(native)>, domain and column integral.
  E_n < 1 is the rain production that a grid n times coarser loses with THE SAME flow and the same scheme. nd = droplets per cm3, in every cell.
Test B, apparent mixing. Cloud cells hold a fixed number nd by construction. A 1-D sample along x of length L averages number and mass over cloudy and
  clear cells, as a 1 Hz probe does (moments first, then Dv = (6 <q> / (pi rhow <N>))^(1/3)). For samples with 0.01 < LWC: number fraction
  a_N = <N>/nd, a_D = Dv^3 / Dv^3 (of the 98th percentile of the native LWC at that level). Homogeneous mixing with fixed number: a_N = 1 and a_D falls.
  Extreme inhomogeneous: a_D stays and a_N falls. Slope: d ln a_N / d ln (a_N a_D) by least squares; 0 = all dilution in size, 1 = all in number.
Test C, virtual flights. Every row along x at the levels in --zcloud: cloudy fraction and chord lengths at the native spacing and after averaging over
  100 m (1 Hz at 100 m/s), detection LWC 0.01 and 0.05 g/m3; the flight-to-flight spread of the cloud fraction for 60 km of track.
Test D, sizes. Cloud water path > 10 g/m2, 4-connected periodic objects, native and averaged to 100 and 200 m: number per km2, cover, area-weighted and median D.
"""
import argparse, json, sys
import numpy as np
from scipy import ndimage as nd
import netCDF4 as nc

RHOW = 997.0
DNU = np.array([0.0, -0.557, -0.557, -0.430, -0.307, -0.186, -0.067, 0.050, 0.167, 0.282, 0.397, 0.512, 0.626, 0.739, 0.853, 0.966, 0.966])


def get(f, names):
    for n in names:
        if n in f.variables:
            v = np.ma.filled(f[n][0] if f[n].dimensions[0] in ("time", "nt") else f[n][:], np.nan)
            return np.asarray(v, np.float32)
    raise SystemExit(f"{f.filepath()}: none of {names}; has {sorted(f.variables)[:80]}")


def shape_nu(nd_cm3):
    pg = 0.0005714 * nd_cm3 + 0.2714; pg = min(max(1 / pg**2 - 1, 2.0), 10.0); n = int(pg)
    return DNU[n] + (DNU[n + 1] - DNU[n]) * (pg - n)


def rates(qc, qr, rho, nd_cm3):
    """Mixing-ratio tendencies (1/s) x rho = kg/m3/s, for KK and SB. Thresholds as in the code: qc >= 1e-6; both >= 1e-8 for accretion."""
    qc = np.maximum(qc, 0.0).astype(np.float64); qr = np.maximum(qr, 0.0).astype(np.float64); rho = rho.astype(np.float64)
    a = qc >= 1e-6; c = (qc >= 1e-8) & (qr >= 1e-8); nu = shape_nu(nd_cm3)
    r = {k: np.zeros_like(qc) for k in ("kk_au", "kk_ac", "sb_au", "sb_ac")}
    r["kk_au"][a] = 1350.0 * qc[a]**2.47 * nd_cm3**-1.79
    r["kk_ac"][c] = 67.0 * (qc[c] * qr[c])**1.15
    t = 1.0 - qc[a] / (qc[a] + qr[a]); p = np.where(t > 0, t, 0.0)**0.68; phi = 600.0 * p * (1 - p)**3
    r["sb_au"][a] = 9.44e9 / (20 * 2.6e-7) * (nu + 2) * (nu + 4) / (nu + 1)**2 * (rho[a] * qc[a] / 1000)**4 / nd_cm3**2 * (1 + phi / (1 - t)**2) * 1000 / rho[a]
    t = 1.0 - qc[c] / (qc[c] + qr[c])
    r["sb_ac"][c] = 5.78e3 * rho[c] / 1000 * qc[c] * qr[c] * (t / (t + 5e-4))**4
    return {k: v * rho for k, v in r.items()}


def block(a, n, both=True):
    if n == 1: return a
    ny, nx = a.shape[-2:]; x = nx // n * n
    if both:
        y = ny // n * n
        return a[..., :y, :x].reshape(a.shape[:-2] + (y // n, n, x // n, n)).mean((-3, -1), dtype=np.float64)
    return a[..., :x].reshape(a.shape[:-1] + (x // n, n)).mean(-1, dtype=np.float64)


def label(m):
    l, n = nd.label(m); p = np.arange(n + 1)
    def find(i):
        while p[i] != i: p[i] = p[p[i]]; i = p[i]
        return i
    for a, b in ((l[0], l[-1]), (l[:, 0], l[:, -1])):
        for i, j in set(zip(a[(a > 0) & (b > 0)].tolist(), b[(a > 0) & (b > 0)].tolist())):
            i, j = find(i), find(j)
            if i != j: p[max(i, j)] = min(i, j)
    r = np.array([find(i) for i in range(n + 1)]); s = np.bincount(r[l].ravel())[1:]
    return s[s > 0]


def chords(m, dx):
    """Lengths of runs of True along periodic rows; rows that are all True are left out."""
    out = []
    for r in m:
        if r.all() or not r.any(): continue
        r = np.roll(r, -int(np.argmin(r))); d = np.diff(np.concatenate(([0], r.astype(np.int8), [0])))
        out.append((np.flatnonzero(d == -1) - np.flatnonzero(d == 1)) * dx)
    return np.concatenate(out) if out else np.zeros(0)


def main():
    p = argparse.ArgumentParser(); p.add_argument("files", nargs="+"); p.add_argument("--dx", type=float, required=True); p.add_argument("--dz", type=float, required=True)
    p.add_argument("--nd", type=float, required=True); p.add_argument("--out", required=True); p.add_argument("--blocks", type=int, nargs="+", default=[1, 2, 4, 8])
    p.add_argument("--zcloud", type=float, nargs=2, default=[700., 1500.]); p.add_argument("--drop-top", type=int, default=5); p.add_argument("--irain-run", type=int)
    o = p.parse_args(); res = []
    for path in o.files:
        with nc.Dataset(path) as f:
            t = float(np.ravel(f["time"][:])[0]) if "time" in f.variables else None
            qc, qr = get(f, ["qa_qc", "qc"]), get(f, ["qa_qr", "qr"]); rho = get(f, ["rho"]) if "rho" in f.variables else None
            if rho is None: raise SystemExit("no rho")
        K = slice(0, qc.shape[0] - o.drop_top); qc, qr, rho = qc[K], qr[K], rho[K]; z = (np.arange(qc.shape[0]) + 0.5) * o.dz
        if not (np.isfinite(qc).all() and np.isfinite(qr).all()): raise SystemExit("non-finite water")
        R = dict(file=path, time_h=None if t is None else t / 3600, dx=o.dx, nd=o.nd, irain_run=o.irain_run, shape=list(qc.shape)); base = None
        R["A"] = {}
        for n in o.blocks:                                  # level by level: memory
            s = {k: 0.0 for k in ("kk_au", "kk_ac", "sb_au", "sb_ac")}
            for k in range(qc.shape[0]):
                if qc[k].max() < 1e-6: continue
                rk = rates(block(qc[k], n), block(qr[k], n), block(rho[k], n), o.nd)
                for q in s: s[q] += rk[q].mean() * o.dz
            if base is None: base = dict(s)
            R["A"][f"{o.dx * n:.0f} m"] = {q: dict(rate_Wm2=s[q] * 2.5e6, E=s[q] / base[q] if base[q] else None) for q in s}
        cwc = np.maximum(qc, 0) * rho * 1000                 # g/m3 (rho is dry-air density)
        lev = [k for k in range(len(z)) if o.zcloud[0] <= z[k] <= o.zcloud[1]]
        R["B"], R["C"] = {}, {}
        for L in (o.dx, 100.0, 200.0):
            n = int(round(L / o.dx))
            if n < 1 or (n == 1 and L != o.dx): continue
            L = n * o.dx                                     # the true length: 100 m asked for on a 40 m grid is 80 m
            aN, aD, per_track, ch, cf = [], [], [], {0.01: [], 0.05: []}, {0.01: [], 0.05: []}
            for k in lev:
                c = cwc[k]; cl = c > 0.01
                if cl.sum() < 50: continue
                ref = np.percentile(c[cl], 98); m, N = block(c, n, False), block(cl.astype(np.float32), n, False)
                s = m > 0.01; aN.append(N[s]); aD.append((m[s] / N[s]) / ref)
                for th in ch: ch[th].append(chords(m > th, L)); cf[th].append((m > th).mean(1))
            if not aN: continue
            aN, aD = np.concatenate(aN), np.concatenate(aD); x, y = np.log(aN * aD), np.log(aN)
            R["B"][f"{L:.0f} m"] = dict(slope_number=float(np.cov(x, y)[0, 1] / np.var(x)), mean_aN=float(aN.mean()), samples=int(aN.size),
                                        frac_aN_below_0p9=float((aN < 0.9).mean()), median_aD=float(np.median(aD)))
            R["C"][f"{L:.0f} m"] = {}
            km = qc.shape[-1] * o.dx / 1000; g = max(1, int(round(60 / km)))
            for th in ch:
                q = np.concatenate(ch[th]); a = np.array(cf[th])                          # levels x rows
                rng = np.random.default_rng(1); tr = a[len(a) // 2][rng.integers(0, a.shape[1], (2000, g))].mean(1)
                R["C"][f"{L:.0f} m"][f"LWC>{th}"] = dict(cloud_fraction=float(a.mean()), chord_mean=float(q.mean()), chord_median=float(np.median(q)), chord_p90=float(np.percentile(q, 90)),
                                                          chords_per_100km=float(q.size / (a.size * km) * 100), spread_60km_track_mid=float(tr.std()), mean_mid=float(a[len(a) // 2].mean()))
        cwp = cwc.sum(0, dtype=np.float64) * o.dz; R["D"] = {}
        for L in (o.dx, 100.0, 200.0):
            n = int(round(L / o.dx))
            if n < 1 or (n == 1 and L != o.dx): continue
            L = n * o.dx                                     # the true length: 100 m asked for on a 40 m grid is 80 m
            m = block(cwp, n) > 10.0; s = label(m) * L * L; D = np.sqrt(4 * s / np.pi) if s.size else np.zeros(1)
            R["D"][f"{L:.0f} m"] = dict(cover=float(m.mean()), per_km2=float(s.size / (m.size * L * L / 1e6)), D_median=float(np.median(D)), D_area_weighted=float((D * s).sum() / s.sum()) if s.size else None,
                                        share_area_above_1km=float(s[D > 1000].sum() / s.sum()) if s.size else None)
        res.append(R); print(json.dumps(R, indent=1), flush=True)
    json.dump(res, open(o.out + ".json", "w"), indent=1)


def selftest():
    """Closure: uniform field gives E = 1; half-filled blocks give the known power."""
    q = np.zeros((1, 8, 8), np.float32); q[..., ::2] = 1e-3; r = np.ones_like(q)
    a = rates(q, 0 * q, r, 70.)["kk_au"].mean(); b = rates(block(q, 2), 0 * block(q, 2), block(r, 2), 70.)["kk_au"].mean()
    assert abs(b / a - 2**-1.47) < 1e-6, b / a
    a = rates(q, 0 * q, r, 70.)["sb_au"].mean(); b = rates(block(q, 2), 0 * block(q, 2), block(r, 2), 70.)["sb_au"].mean()
    assert abs(b / a - 2**-3.0) < 1e-6, b / a
    m = np.zeros((6, 6), bool); m[0, 0] = m[5, 0] = m[0, 5] = True; assert list(label(m)) == [3]
    assert sorted(chords(np.array([[1, 0, 1, 1, 0, 1]], bool), 1.0)) == [2, 2]
    print("selftest ok")


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["selftest"] else main()
