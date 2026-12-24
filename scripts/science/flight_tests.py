#!/usr/bin/env python3
"""Virtual aircraft and radar through saved 3-D cm1k states, for comparison with published RICO numbers. Post-processing only.

flight_tests.py FILE [FILE ...] --dx M --dz M --out PREFIX [--length 100]     (or: flight_tests.py selftest)

FILE: a cm1k restart file or a snapshot (names are looked up). Flights are all rows along x. "Sample" is an average over --length m of track.

V1, rain drops (Geoffroy et al. 2014, 1 Hz = 100 m, drops > 75 um diameter, samples with more than 0.01 g/m3 of them): median number (1/L), water (g/m3)
  and mean volume diameter (um) in layers of 200 m around 200, 900, 1600, 2300 and 3000 m. The bulk scheme's drops are exponential in diameter.
V2, radar (vanZanten et al. 2011: echoes above 7 dBZ): area above 7 dBZ at 200, 500 and 1000 m and for the column maximum, and rain rate inside, native and averaged
  over 480 m. Z of an exponential spectrum, 720 Nr / lambda^6; rain rate with the scheme's fall speed.
V3, cloud water by height above base (Gerber et al. 2008; vanZanten et al. 2011): samples inside chords longer than 400 m whose mean w is above 0.5 m/s, and all cloudy
  samples; adiabatic water of a parcel lifted from cloud base (lowest level with 0.2% cloudy cells) with the mean cloudy air there.
V4, cores and shells at 1450 m (Heus et al. 2009, 1-D cuts at 10 m): mean w and share of the track for cells more than 50 m inside an edge, and from 50 m inside to 150 m outside;
  all rows, and rows that cross a chord longer than 400 m. A grid of 20 to 40 m cannot follow the 10 m data near the edge: compare only runs with each other there.
"""
import argparse, json, math, sys
import numpy as np
import netCDF4 as nc
from scale_tests import get, block, chords

RHOW = 997.0; AR, BR = 841.99667, 0.8; RHOSU = 85000.0 / (287.15 * 273.15)
D0 = 75e-6; LV = 2.5e6; RD, RV, CP, G = 287.04, 461.5, 1005.7, 9.81


def drops(qr, nr, rho):
    """Per m3 of air: number and water (kg) of drops > D0, all water, slope (1/m), reflectivity (mm6/m3), rain rate (mm/h)."""
    q = np.maximum(qr, 0.0).astype(np.float64) * rho; n = np.maximum(nr, 0.0).astype(np.float64) * rho
    ok = (q > 1e-9) & (n > 1e-3); lam = np.where(ok, np.cbrt(np.pi * RHOW * n / np.where(ok, q, 1.0)), 1.0)
    lam = np.where(ok, np.clip(lam, 1 / 2800e-6, 1 / 20e-6), 1.0); n = np.where(ok, q * lam**3 / (np.pi * RHOW), 0.0); q = np.where(ok, q, 0.0)
    x = lam * D0; e = np.exp(-x)
    v = np.minimum(AR * math.gamma(4 + BR) / 6 / lam**BR, 9.1) * (RHOSU / rho)**0.54
    return n * e, q * e * (1 + x + x**2 / 2 + x**3 / 6), 720 * n / lam**6 * 1e18, q * v * 3600


def qsat(t, p):
    e = 611.2 * np.exp(17.67 * (t - 273.15) / (t - 29.65)); return RD / RV * e / (p - e)


def adiabatic(tb, pb, qvb, z, kb, p):
    """Liquid water (kg/kg) of a parcel lifted from level kb, at each level (0 below)."""
    out = np.zeros(len(z)); t, q, ql = tb, qvb, 0.0
    for k in range(kb + 1, len(z)):
        t -= G / CP * (z[k] - z[k - 1])
        for _ in range(12):
            d = (q - qsat(t, p[k])) / (1 + LV**2 * qsat(t, p[k]) / (CP * RV * t**2)); d = max(d, -ql); t += LV / CP * d; q -= d; ql += d
        out[k] = ql
    return out


def distance(m, dx):
    """Signed distance (m) of each cell centre to the nearest edge of m along periodic rows: positive inside. Rows without an edge: +-inf."""
    n = m.shape[1]; x = np.arange(n) + 0.5; out = np.full(m.shape, np.inf)
    for j, r in enumerate(m):
        e = np.flatnonzero(r != np.roll(r, 1)).astype(float)
        if e.size:
            s = np.sort(np.concatenate((e - n, e, e + n))); i = np.searchsorted(s, x); out[j] = np.minimum(x - s[i - 1], s[i] - x) * dx
    return np.where(m, out, -out)


def long_chords(m, dx, least):
    """Mask of the runs of True of at least `least` metres along periodic rows, and a number for each run."""
    ids = np.zeros(m.shape, np.int64); c = 0
    for j, r in enumerate(m):
        if not r.any() or r.all(): continue
        s = int(np.argmin(r)); q = np.roll(r, -s); d = np.diff(np.concatenate(([0], q.astype(np.int8), [0])))
        for a, b in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)):
            if (b - a) * dx >= least: c += 1; ids[j, (np.arange(a, b) + s) % r.size] = c
    return ids, c


def analyse(F, dx, dz, length):
    qc, qr, nr, w, rho, t, p, qv = (F[k] for k in ("qc", "qr", "nr", "w", "rho", "t", "p", "qv"))
    nk = qc.shape[0]; z = (np.arange(nk) + 0.5) * dz; n = max(1, int(round(length / dx))); R = dict(sample_m=n * dx, V1={}, V2={}, V3={}, V4={})
    near = lambda h: [k for k in range(nk) if abs(z[k] - h) <= 100.0]
    for h in (200, 900, 1600, 2300, 3000):
        a = [], []
        for k in near(h):
            N, Q, _, _ = drops(qr[k], nr[k], rho[k]); N, Q = block(N, n, False).ravel(), block(Q, n, False).ravel() * 1e3; s = Q > 0.01; a[0].append(N[s]); a[1].append(Q[s])
        N, Q = map(np.concatenate, a) if a[0] else (np.zeros(0),) * 2
        if N.size < 30: R["V1"][h] = dict(samples=int(N.size)); continue
        D = np.cbrt(6 * Q * 1e-3 / (np.pi * RHOW * N)) * 1e6; q = lambda x: [float(v) for v in np.percentile(x, (25, 50, 75))]
        R["V1"][h] = dict(samples=int(N.size), Nr_per_L=q(N / 1e3), qr_gm3=q(Q), Dv_um=q(D))
    top = np.zeros(qc.shape[1:])
    for k in range(nk): top = np.maximum(top, drops(qr[k], nr[k], rho[k])[2])
    for name, m in (("native", 1), ("480 m", int(round(480 / dx)))):
        R["V2"][name] = {}
        for h in (200, 500, 1000):
            k = int(np.argmin(abs(z - h))); _, _, Z, rr = drops(qr[k], nr[k], rho[k]); Z, rr = block(Z, m), block(rr, m); e = Z > 10**0.7
            R["V2"][name][h] = dict(area_pct=float(e.mean() * 100), rate_in_echo_mm_day=float(rr[e].mean() * 24) if e.any() else 0.0, mean_rate_mm_day=float(rr.mean() * 24),
                                   area_above_0p11_mm_h_pct=float((rr > 0.11).mean() * 100))
        R["V2"][name]["column maximum"] = dict(area_pct=float((block(top, m) > 10**0.7).mean() * 100))
    lwc = np.maximum(qc, 0) * rho * 1e3; cl = lwc > 0.01; cover = (qc > 1e-5).mean((1, 2)); base = np.flatnonzero(cover >= 0.002)
    if base.size:
        kb = int(base[0]); c = qc[kb] > 1e-5; ad = adiabatic(float(t[kb][c].mean()), float(p[kb].mean()), float(qv[kb][c].mean()), z, kb, p.mean((1, 2))) * rho.mean((1, 2)) * 1e3
        R["V3"]["base_m"] = float(z[kb])
        for h in (100, 250, 440, 615, 920, 1075, 1500):
            k = int(np.argmin(abs(z - z[kb] - h)))
            if k >= nk or not cl[k].any(): continue
            a = block(lwc[k], n, False); s = a > 0.01; ids, c = long_chords(cl[k], dx, 400.0); r = dict(height_m=float(z[k] - z[kb]), adiabatic_gm3=float(ad[k]))
            if s.any(): r["all"] = dict(samples=int(s.sum()), lwc_gm3=float(a[s].mean()), p95=float(np.percentile(a[s], 95)), fraction=float(a[s].mean() / ad[k]) if ad[k] > 0 else None)
            if c:
                i = ids > 0; cnt = np.bincount(ids[i], minlength=c + 1)[1:]; W = np.bincount(ids[i], w[k][i], c + 1)[1:] / cnt; L = np.bincount(ids[i], lwc[k][i], c + 1)[1:] / cnt; g = W > 0.5
                if g.any(): r["active"] = dict(chords=int(g.sum()), lwc_gm3=float(np.average(L[g], weights=cnt[g])), w=float(np.average(W[g], weights=cnt[g])), width_m=float(cnt[g].mean() * dx),
                                               fraction=float(np.average(L[g], weights=cnt[g]) / ad[k]) if ad[k] > 0 else None)
            R["V3"][h] = r
    s = {(a, b): [0.0, 0, 0] for a in ("all rows", "rows with a chord > 400 m") for b in ("core", "shell")}
    for k in near(1450):
        d = distance(cl[k], dx); ids, _ = long_chords(cl[k], dx, 400.0)
        for a, rows in (("all rows", np.ones(len(d), bool)), ("rows with a chord > 400 m", ids.any(1))):
            for b, m in (("core", d > 50), ("shell", (d <= 50) & (d >= -150))):
                x = m[rows]; v = s[a, b]; v[0] += float(w[k][rows][x].sum()); v[1] += int(x.sum()); v[2] += x.size
    for (a, b), v in s.items(): R["V4"].setdefault(a, {})[b] = dict(w=v[0] / v[1] if v[1] else None, track_pct=100 * v[1] / v[2] if v[2] else None)
    c = np.concatenate([w[k][cl[k]] for k in near(1450)] or [np.zeros(0)]); R["V4"]["downdraught_share_in_cloud_pct"] = float((c < 0).mean() * 100) if c.size else None
    return R


def load(path, drop_top):
    with nc.Dataset(path) as f:
        time = float(np.ravel(f["time"][:])[0]) if "time" in f.variables else None
        g = lambda *n: get(f, list(n)); F = dict(qc=g("qa_qc", "qc"), qr=g("qa_qr", "qr"), nr=g("qa_ncr", "ncr", "nr"), qv=g("qa_qv", "qv"), rho=g("rho"), p=g("prs"))
        w = g("winterp", "wa", "w"); nk = F["qc"].shape[0]; F["w"] = w if w.shape[0] == nk else 0.5 * (w[:-1] + w[1:])
        if "th" in f.variables: th = g("th")
        else:
            th = g("tha"); th0 = g("th0")
            if th0.ndim == 1 and len(th0) == nk + 2:      # restart files keep a level below the ground and one above the top
                th0 = th0[1:]
            th = th + (th0 if th0.ndim == 3 else th0[:nk, None, None])
        F["t"] = th * (F["p"] / 1e5)**(RD / CP)
    k = nk - drop_top
    for n, a in F.items():
        if a.shape != F["qc"].shape: raise SystemExit(f"{path}: {n} has shape {a.shape}")
        if not np.isfinite(a).all(): raise SystemExit(f"{path}: {n} is not finite")
    if not 200 < F["t"][:k].mean() < 310: raise SystemExit(f"{path}: mean temperature {F['t'].mean()}")
    return time, {n: a[:k] for n, a in F.items()}


def main():
    a = argparse.ArgumentParser(); a.add_argument("files", nargs="+"); a.add_argument("--dx", type=float, required=True); a.add_argument("--dz", type=float, required=True)
    a.add_argument("--out", required=True); a.add_argument("--length", type=float, default=100.0); a.add_argument("--drop-top", type=int, default=5); o = a.parse_args(); res = []
    for path in o.files:
        time, F = load(path, o.drop_top); R = dict(file=path, time_h=None if time is None else time / 3600, dx=o.dx, dz=o.dz, **analyse(F, o.dx, o.dz, o.length)); res.append(R)
        print(json.dumps(R)); sys.stdout.flush()
    json.dump(res, open(o.out + ".json", "w"), indent=1)


def selftest():
    # drops: 10/L with 400 um mean volume diameter, against direct integration of the exponential spectrum
    n, D = 1e4, 400e-6; q = np.pi / 6 * RHOW * n * D**3; N, Q, Z, rr = (float(v) for v in drops(np.array(q), np.array(n), 1.0))
    lam = np.cbrt(np.pi * RHOW * n / q); x = np.linspace(0, 40 / lam, 400001); f = n * lam * np.exp(-lam * x); I = lambda y: float(np.trapezoid(y, x) if hasattr(np, "trapezoid") else np.trapz(y, x))
    assert abs(N / I(np.where(x > D0, f, 0)) - 1) < 1e-3 and abs(Q / I(np.where(x > D0, f * np.pi / 6 * RHOW * x**3, 0)) - 1) < 1e-3
    assert abs(Z / I(f * x**6 * 1e18) - 1) < 1e-3 and 2 < rr / (q * 3600) < 5
    # signed distance and chords on a periodic row
    m = np.zeros((2, 10), bool); m[0, [9, 0, 1]] = True; d = distance(m, 10.0)[0]; assert list(d[[9, 0, 1, 2, 5]]) == [5, 15, 5, -5, -35], d
    ids, c = long_chords(m, 10.0, 30.0); assert c == 1 and ids[0, [9, 0, 1]].all() and ids.sum() == 3 and np.isinf(distance(m, 10.0)[1]).all()
    # adiabatic water close to 2 g/kg per km near 290 K
    z = np.arange(50) * 40.0 + 20; p = 95000 * np.exp(-z / 8400); a = adiabatic(293.0, p[0], float(qsat(293.0, p[0])), z, 0, p); assert 1.9e-3 < a[25] < 2.4e-3 and (np.diff(a) > 0).all(), a[25]
    # a made-up field: one square cloud 800 m wide with half the adiabatic water and w = 2, rain with known drops
    K, X = 60, 64; dx = 40.0; z = (np.arange(K) + 0.5) * 40; o = np.ones((K, X, X), np.float32); p = 101500 * np.exp(-z / 8400)[:, None, None] * o; t = (298 - 0.0065 * z)[:, None, None] * o
    F = dict(qc=0 * o, qr=0 * o, nr=0 * o, w=-0.01 * o, rho=p / (287 * t), p=p, t=t, qv=0.9 * qsat(t, p)); s = (slice(15, 45), slice(10, 30), slice(10, 30)); F["qv"][s] = qsat(t, p)[s]
    ad = adiabatic(float(t[15, 0, 0]), float(p[15, 0, 0]), float(qsat(t, p)[15, 0, 0]), z, 15, p[:, 0, 0]); F["qc"][s] = np.maximum(0.5 * ad[15:45], 2e-5)[:, None, None]; F["w"][s] = 2.0
    F["qr"][(slice(0, 45),) + s[1:]] = q / F["rho"][(slice(0, 45),) + s[1:]]; F["nr"][(slice(0, 45),) + s[1:]] = n / F["rho"][(slice(0, 45),) + s[1:]]
    R = analyse(F, dx, 40.0, 80.0); v = R["V1"][900]; assert abs(v["Nr_per_L"][1] * 1e3 / N - 1) < 1e-3 and abs(v["qr_gm3"][1] / Q / 1e3 - 1) < 1e-3
    assert abs(R["V2"]["native"][500]["area_pct"] - 100 * 400 / 4096) < 1e-6; g = R["V3"][615]["active"]; assert abs(g["fraction"] - 0.5) < 0.02 and g["width_m"] == 800 and abs(g["w"] - 2) < 1e-5
    c = R["V4"]["all rows"]; assert abs(c["core"]["w"] - 2) < 1e-5 and abs(c["core"]["track_pct"] - 100 * 20 * 18 / 4096) < 1e-6 and abs(c["shell"]["track_pct"] - 100 * 20 * 10 / 4096) < 1e-6, c
    print("selftest ok")


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["selftest"] else main()
