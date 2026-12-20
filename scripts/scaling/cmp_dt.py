#!/usr/bin/env python3
"""cmp_dt.py RUN_A RUN_B [variables]: hourly means of two runs side by side, from cm1out_diag.nc and cm1out_stats.nc.

A run is a directory, or several joined by commas (legs of one run: the later leg wins where times overlap). Default variables: cloud
cover, cloud and rain water path, surface rain rate (from the accumulated rain), surface fluxes, extremes of w, Courant number.
Extremes and the Courant number are hourly maxima (minimum for wmin), everything else means. Needs numpy, netCDF4."""
import sys, os, numpy as np, netCDF4 as nc
WANT = ["qcfrac_col", "cwp", "rwp", "rain", "lhf", "shf", "wmax", "wmin", "cflmax"]
def read(dirs):
    out = {}
    for d in dirs.split(","):
        for f in ("cm1out_stats.nc", "cm1out_diag.nc"):
            p = os.path.join(d, f)
            if not os.path.exists(p): continue
            D = nc.Dataset(p); D.set_auto_mask(False); t = np.ravel(D["time"][:]).astype("f8")
            for v in D.variables:
                if D[v].dtype.kind == "f" and "time" in D[v].dimensions and D[v].size == t.size:
                    for a, b in zip(t, np.ravel(D[v][:]).astype("f8")): out.setdefault(v, {})[round(a, 3)] = b
    return {v: (np.array(sorted(x)), np.array([x[k] for k in sorted(x)])) for v, x in out.items()}
runs = [read(a) for a in sys.argv[1:3]]; hours = int(max(r["wmax"][0][-1] for r in runs) / 3600 + 1e-6)
for v in sys.argv[3:] or WANT:
    print(v + (" (rate, mm/day)" if v == "rain" else ""))
    for n, r in zip(sys.argv[1:3], runs):
        if v not in r: print("   not in", n); continue
        t, x = r[v]; row = []
        for h in range(hours):
            m = (t > h * 3600 + 1e-3) & (t <= (h + 1) * 3600 + 1e-3)
            if v == "rain":     # cm, accumulated
                y = np.interp([h * 3600, (h + 1) * 3600], t, x); row.append((y[1] - y[0]) * 10 * 24)
            else: row.append(np.nan if not m.any() else x[m].max() if v.endswith("max") else x[m].min() if v.endswith("min") else x[m].mean())
        print("  ", " ".join(f"{y:10.4g}" for y in row), "", n)
