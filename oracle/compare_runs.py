"""compare_runs.py CM1K_DIR=FORTRAN_DIR ...: largest relative difference between two runs with the same random numbers, over the whole run.
For every time-dependent variable that both statistics and profile files hold: max over time and height of |a-b| / max|b|.
A value that only one of the two runs has (the other says missing, -999999.9, or NaN) is counted separately: it has no relative
difference. Variables whose definition differs on purpose (docs/reports/06_io.md) are listed apart. Needs numpy, netCDF4."""
import sys, numpy as np, netCDF4 as nc
OTHER = {"tke_res_zh", "tke_res_zf", "int_tke_res", "int_tke_tot"}   # CM1 averages velocities over the last step here
def arr(v):
    x = np.squeeze(v[:]).astype("f8"); return np.where(np.isclose(x, -999999.9, rtol=1e-7, atol=0.), np.nan, x)
for a in sys.argv[1:]:
    x, y = a.split("="); print(x.rstrip("/").split("/")[-1])
    for f in ("cm1out_stats.nc", "cm1out_diag.nc"):
        p, q = nc.Dataset(f"{x}/{f}"), nc.Dataset(f"{y}/{f}"); [d.set_auto_mask(False) for d in (p, q)]; D, one = [], []
        for v in p.variables:
            if v not in q.variables or "time" not in p[v].dimensions or p[v].dtype.kind != "f": continue
            A, B = arr(p[v]), arr(q[v])
            if A.shape != B.shape: D.append((np.inf, v)); continue
            na, nb = np.isfinite(A), np.isfinite(B); both = na & nb
            if (na != nb).any(): one.append(f"{v} {int((na != nb).sum())}")
            D.append((abs(A - B)[both].max() / (abs(B[both]).max() or 1) if both.any() else 0., v))
        D.sort(reverse=True); r = [(d, v) for d, v in D if v not in OTHER]
        print(f"   {f[7:-3]}: {len(D)} variables, {sum(d == 0 for d, _ in D)} equal bits, largest " + ", ".join(f"{v} {d:.1e}" for d, v in r[:4])
              + " | other definition: " + (", ".join(f"{v} {d:.1e}" for d, v in D if v in OTHER) or "none") + " | in one run only: " + (", ".join(one) or "none"))
