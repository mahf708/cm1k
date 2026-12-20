#!/usr/bin/env python3
"""Compare CM1 netCDF output files of two runs, variable by variable.

    cmpcm1nc.py REF NEW [--time T] [--tol R] [--all]

REF and NEW are files of the same kind (cm1out_NNNNNN.nc, cm1out_stats.nc or
cm1out_diag.nc). NEW may also be a quoted pattern of the parts of one snapshot
(cm1k_run --files). Times present in both files are compared, or only T.
The error of a variable is the largest difference over the largest magnitude
of REF at that time (for a constant offset such as theta, over the range).
CM1 rounds some variables when it writes them and records the largest error in
attributes; differences within that are not counted.
Prints the variables above --tol (default 1e-5; all with --all), and those that
only one file has. Exit status 1 if a shared variable is above the tolerance.
"""
import argparse, glob, sys
import numpy as np
from netCDF4 import Dataset


def read(files):
    """{name: array}, with parts joined along y; attributes; rounding errors."""
    out, atts, rounding = {}, {}, {}
    for f in sorted(files, key=lambda f: getattr(Dataset(f), "part", 0)):
        d = Dataset(f)
        d.set_auto_mask(False)
        for n, v in d.variables.items():
            y = [i for i, x in enumerate(v.dimensions) if x in ("yh", "yf")]
            if n in out and y:
                out[n] = np.concatenate([out[n], v[...]], axis=y[0])
            else:
                out[n] = np.asarray(v[...])
            rounding[n] = (getattr(v, "quantization_maximum_error", 0.0), getattr(v, "quantization_maximum_relative_error", 0.0))
            atts[n] = (v.dimensions, getattr(v, "units", ""), getattr(v, "long_name", ""))
    return out, atts, rounding


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("ref"); p.add_argument("new")
    p.add_argument("--time", type=float); p.add_argument("--tol", type=float, default=1e-5)
    p.add_argument("--all", action="store_true")
    a = p.parse_args()
    (r, ra, rounding), (n, na, _) = read([a.ref]), read(glob.glob(a.new))
    times = [t for t in r["time"] if np.any(np.abs(n["time"] - t) < 1e-3 * max(1, t)) and (a.time is None or abs(t - a.time) < 1e-3)]
    if not times:
        sys.exit("no common time")
    ir = [int(np.argmin(np.abs(r["time"] - t))) for t in times]
    i2 = [int(np.argmin(np.abs(n["time"] - t))) for t in times]
    shared = [v for v in r if v in n]
    worst, meta = [], []
    for v in shared:
        x, y = r[v], n[v]
        if ra[v][0] and ra[v][0][0] == "time":
            x, y = x[ir], y[i2]
        else:
            x, y = x[None], y[None]
        if x.shape != y.shape:
            worst.append((np.inf, v, f"shape {x.shape} {y.shape}")); continue
        if ra[v] != na[v]:
            meta.append((v, ra[v], na[v]))
        e = 0.0; where = ""
        for k in range(x.shape[0]):
            b, c = x[k].astype(float).ravel(), y[k].astype(float).ravel()
            scale = np.ptp(b) if b.size > 1 and np.ptp(b) > 0 else np.abs(b).max()
            step, relative = (float(q) for q in rounding[v])
            diff = np.maximum(np.abs(b - c) - 1.001 * np.maximum(step, relative * np.abs(b)), 0.0)
            if step > 0 or relative > 0:
                diff = np.where(diff < 1e-6 * np.abs(b), 0.0, diff)
            diff = diff.max()
            if diff > 0:
                q = diff / scale if scale > 0 else np.inf
                if not q <= e:
                    e = q; where = f"t={times[k] if len(times) == x.shape[0] else 0:g} max diff {diff:.3g} of {scale:.3g}"
        worst.append((e, v, where))
    bad = [w for w in worst if not w[0] <= a.tol]
    print(f"{len(times)} times; {len(shared)} shared variables, {sum(w[0] == 0 for w in worst)} identical, {len(bad)} above {a.tol:g}")
    for e, v, w in sorted(worst if a.all else bad, reverse=True):
        print(f"  {v:16s} {e:9.2e}  {w}")
    for v, x, y in meta:
        print(f"  metadata of {v}: {x} / {y}")
    print("only in REF:", " ".join(v for v in r if v not in n) or "none")
    print("only in NEW:", " ".join(v for v in n if v not in r) or "none")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
