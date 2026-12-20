#!/usr/bin/env python3
"""cmp_dt.py RUNDIR: half-hour means of statistics of the two long runs of s4.sh (dt 2 s in two legs, dt 3 s)."""
import sys, numpy as np
from scipy.io import netcdf_file
R = sys.argv[1]
def rd(*d):
    fs = [netcdf_file(f"{R}/{x}/cm1out_stats.nc", mmap=False) for x in d]
    names = [v for v in fs[0].variables if all(v in f.variables and f.variables[v].shape[:1] == f.variables["mtime"].shape for f in fs)]
    o = {v: np.concatenate([np.ravel(f.variables[v][:]).astype(float) for f in fs]) for v in names if fs[0].variables[v][:].size == fs[0].variables["mtime"][:].size}
    _, i = np.unique(o["mtime"], return_index=True); return {k: v[i] for k, v in o.items()}
a, b = rd("dt2a", "dt2b"), rd("dt3")
want = [v for v in sys.argv[2:] if v in a] or print(sorted(a)) or []
for v in want:
    print(v)
    for n, d in (("dt2", a), ("dt3", b)):
        print("  ", n, " ".join(f"{d[v][(d['mtime'] > h*3600) & (d['mtime'] <= (h+1)*3600)].mean():10.4g}" for h in range(6)))
