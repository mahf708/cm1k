"""compare_runs.py CM1K_DIR=FORTRAN_DIR ...: largest relative difference between two runs with the same random numbers, over the whole run.
For every variable that both files hold, max over time and height of |a-b| / max|b|. Variables whose definition differs on purpose
(docs/reports/06_io.md) are listed apart. Needs numpy, netCDF4."""
import sys, numpy as np, netCDF4 as nc
OTHER = {"tke_res_zh", "tke_res_zf", "int_tke_res", "int_tke_tot"}   # CM1 averages velocities over the last step here
def arr(v): return np.ma.filled(np.squeeze(v[:]).astype("f8"), np.nan)
for a in sys.argv[1:]:
    x, y = a.split("="); out = []
    for f in ("cm1out_stats.nc", "cm1out_diag.nc"):
        p, q = nc.Dataset(f"{x}/{f}"), nc.Dataset(f"{y}/{f}"); D = []
        for v in p.variables:
            if v not in q.variables or "time" not in p[v].dimensions or p[v].dtype.kind != "f": continue
            A, B = arr(p[v]), arr(q[v])
            if A.shape != B.shape: D.append((np.inf, v)); continue
            m = (np.abs(A) < 9e5) & (np.abs(B) < 9e5) | (np.isnan(A) & np.isnan(B)); s = np.nanmax(np.where(np.abs(B) < 9e5, np.abs(B), 0)) or 1
            D.append((np.nanmax(np.where(m, np.abs(A - B), 0)) / s, v))
        D.sort(reverse=True); same = sum(d == 0 for d, _ in D); r = [(d, v) for d, v in D if v not in OTHER]
        out.append(f"{f[7:-3]}: {len(D)} variables, {same} equal bits, largest " + ", ".join(f"{v} {d:.1e}" for d, v in r[:4]) + " | other definition: " + ", ".join(f"{v} {d:.1e}" for d, v in D if v in OTHER))
    print(x.split("/")[-1], "\n   " + "\n   ".join(out))
