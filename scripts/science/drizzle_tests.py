#!/usr/bin/env python3
"""Where a bulk-microphysics run makes its first rain, and how broad averaged droplet spectra look. Post-processing of saved 3-D states.

drizzle_tests.py FILE [FILE ...] --dx M --dz M --nd CM3 --irain-run 0|1 --out PREFIX [--drop-top 5]
drizzle_tests.py selftest

Test E, place of rain formation. Autoconversion and accretion (scale_tests.rates, on the native grid) are split by: vertical wind; horizontal distance to the
  nearest clear cell of the same level (periodic); dilution a = qc / qc_ref(z), qc_ref = 99.9th percentile of qc in the cloud of that level (a relative
  measure, not the adiabatic fraction); rain already present (qr / qc). Each share stands beside the share of cloudy cells and of cloud water in the same bin.
  A bulk rate depends on the local qc, qr and rho only. So this shows where the SCHEME starts rain, not where droplets grow in nature: any link with an edge,
  a downdraught or an eddy passes through qc. "cells_for_half" is the fraction of cloudy cells that hold half of the autoconversion.
Test F, apparent broadening. Droplet number is fixed, so a cell has one mean-volume diameter Dv = (6 rho qc / (pi rhow N))^(1/3). For windows of length L along
  x with at least 80 % cloudy cells: spread_mean = std(Dv)/mean(Dv) within a window (cloudy cells only). This is the relative dispersion that averaging would show
  if every cell held droplets of ONE size; an own dispersion d of the cells gives sqrt((1 + d^2)(1 + s^2) - 1). Only resolved differences in size count, and
  no differences in number: neither a bound from above nor a droplet spectrum.
"""
import argparse, json, sys
import numpy as np
from scipy import ndimage as nd
import netCDF4 as nc
from scale_tests import get, rates, RHOW

W = np.array([-np.inf, -0.5, 0.0, 1.0, 2.0, 4.0, np.inf])
EDGE = np.array([0.0, 50.0, 100.0, 200.0, 400.0, np.inf])      # (lo, hi] m; a cloudy cell beside a clear one is at distance dx
DIL = np.array([0.0, 0.1, 0.25, 0.5, 0.75, np.inf])
RAIN = np.array([0.0, 0.001, 0.01, 0.1, 1.0, np.inf])


def edge_distance(cl, dx, reach=1000.0):
    """Horizontal distance (m) from each cloudy cell to the nearest clear cell, periodic; capped at `reach`."""
    if cl.all(): return np.full(cl.shape, reach)
    n = min(int(np.ceil(reach / dx)), min(cl.shape))
    d = nd.distance_transform_edt(np.pad(cl, n, mode="wrap"))[n:-n, n:-n] * dx
    return np.minimum(d, reach)


def hist(x, bins, weights):
    i = np.clip(np.searchsorted(bins, x, "left") - 1, 0, len(bins) - 2)
    return np.array([np.bincount(i, w, len(bins) - 1) for w in weights])


def cells_for_half(r):
    s = np.sort(r)[::-1]; c = np.cumsum(s, dtype=np.float64)
    return float((np.searchsorted(c, 0.5 * c[-1]) + 1) / r.size) if c[-1] > 0 else None


def windows(dv, cl, n):
    """Within-window relative spread of Dv over cloudy cells, for windows of n cells along x that are at least 80 % cloudy."""
    x = dv.shape[-1] // n * n; d = dv[..., :x].reshape(-1, n); c = cl[..., :x].reshape(-1, n)
    k = c.sum(1); s = k >= max(2, 0.8 * n); d, c, k = d[s].astype(np.float64), c[s], k[s]
    m = (d * c).sum(1) / k; v = ((d - m[:, None])**2 * c).sum(1) / k
    return np.sqrt(v) / m


def main():
    p = argparse.ArgumentParser(); p.add_argument("files", nargs="+"); p.add_argument("--dx", type=float, required=True); p.add_argument("--dz", type=float, required=True)
    p.add_argument("--nd", type=float, required=True); p.add_argument("--irain-run", type=int, required=True); p.add_argument("--out", required=True); p.add_argument("--drop-top", type=int, default=5)
    o = p.parse_args(); res = []; au, ac = ("sb_au", "sb_ac") if o.irain_run == 1 else ("kk_au", "kk_ac")
    for path in o.files:
        with nc.Dataset(path) as f:
            t = float(np.ravel(f["time"][:])[0]) if "time" in f.variables else None
            qc, qr, rho, w = get(f, ["qa_qc", "qc"]), get(f, ["qa_qr", "qr"]), get(f, ["rho"]), get(f, ["winterp", "wa", "w"])
        if w.shape[0] == qc.shape[0] + 1: w = 0.5 * (w[1:] + w[:-1])
        if w.shape != qc.shape: raise SystemExit(f"w {w.shape} against qc {qc.shape}")
        nk = qc.shape[0] - o.drop_top; kinds = dict(w=W, edge=EDGE, dilution=DIL, rain=RAIN); H = {k: 0.0 for k in kinds}
        allr, zprof, F = [], [], {L: [] for L in (100, 200, 400, 1000)}
        for k in range(nk):
            c = np.maximum(qc[k], 0); cl = c > 1e-5
            if cl.sum() < 50: continue
            r = rates(qc[k], qr[k], rho[k], o.nd); a, b, cc = r[au][cl], r[ac][cl], c[cl]; one = np.ones(cc.size); lwc = cc * rho[k][cl]
            v = dict(w=w[k][cl], edge=edge_distance(cl, o.dx)[cl], dilution=cc / np.percentile(cc, 99.9), rain=np.maximum(qr[k][cl], 0) / cc)
            for q in kinds: H[q] = H[q] + hist(v[q], kinds[q], (one, lwc, a, b))
            allr.append(a.astype(np.float32)); zprof.append(((k + 0.5) * o.dz, float(cl.mean()), float(r[au].mean()), float(r[ac].mean())))
            dv = np.cbrt(6 * rho[k] * c / (np.pi * RHOW * o.nd * 1e6))
            for L in F:
                n = int(round(L / o.dx))
                if n >= 2: F[L].append(windows(dv, cl, n))
        R = dict(file=path, time_h=None if t is None else t / 3600, dx=o.dx, nd=o.nd, scheme=au[:2])
        if not allr: res.append(R); continue
        R["E"] = {q: dict(bins=[str(x) for x in kinds[q]], **{n: [round(float(x), 5) for x in H[q][i] / max(H[q][i].sum(), 1e-300)]
                  for i, n in enumerate(("cloudy_cells", "cloud_water", "autoconversion", "accretion"))}) for q in kinds}
        R["E"]["cells_for_half"] = cells_for_half(np.concatenate(allr)); z = np.array(zprof)
        R["E"]["mean_height_m"] = {n: float((z[:, 0] * z[:, i]).sum() / z[:, i].sum()) if z[:, i].sum() > 0 else None for i, n in ((1, "cloud"), (2, "autoconversion"), (3, "accretion"))}
        R["F"] = {}
        for L in F:
            s = np.concatenate(F[L]) if F[L] else np.zeros(0)
            if s.size > 20: R["F"][f"{int(round(L / o.dx)) * o.dx:.0f} m"] = dict(windows=int(s.size), spread_mean=float(s.mean()), spread_p10=float(np.percentile(s, 10)), spread_p90=float(np.percentile(s, 90)))
        res.append(R); print(json.dumps(R, indent=1), flush=True)
    json.dump(res, open(o.out + ".json", "w"), indent=1)


def selftest():
    c = np.zeros((20, 20), bool); c[[19, 0, 1]] = True                        # a band of three rows across the edge
    d = edge_distance(c, 10.0, 100.0); assert d[0, 5] == 20 and d[19, 5] == 10 and d[10, 5] == 0, d[:, 5]
    h = hist(np.array([-1.0, 0.0, 0.5, 9.0]), W, (np.ones(4),))[0]; assert h.tolist() == [1, 1, 1, 0, 0, 1], h
    assert cells_for_half(np.array([4.0, 1, 1, 1, 1])) == 0.2
    s = windows(np.array([[1.0, 3.0, 2.0, 2.0]]), np.ones((1, 4), bool), 2); assert np.allclose(s, [0.5, 0.0])
    print("selftest ok")


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["selftest"] else main()
