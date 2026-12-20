"""three_sigma.py <bomex|rico> FORTRAN.nc CM1K.nc [--full]: acceptance test for the statistical tests (docs/PLAN.md).
Both files come from ensemble_stats.py. Every cm1k member must lie within the Fortran mean +- 3 sd at every profile level (below the
height ensemble_stats.py uses; --full: all levels) and in every time-series metric. Yardstick: each Fortran member against the
others (leave one out). Where the Fortran members are equal to rounding, a level is not tested. Needs numpy, netCDF4."""
import sys, numpy as np, netCDF4 as nc
case, fa, fb = sys.argv[1:4]; top = 1e9 if "--full" in sys.argv else dict(bomex=2500., rico=3500.)[case]
A, B = nc.Dataset(fa), nc.Dataset(fb); [f.set_auto_mask(False) for f in (A, B)]
PROF = ["thl", "qt", "u", "v", "cldfrac", "tke_res", "tke_sgs", "tke_tot", "qc", "qr"]
SCAL = [v for v in A.variables if v + "_sd" in A.variables and A[v].dimensions == ("member",)]
def z(x, M):   # departure in standard deviations
    m, s = M.mean(0), M.std(0, ddof=1); ok = np.isfinite(x) & np.isfinite(m) & (s > 1e-6 * (abs(m) + 1e-12))
    with np.errstate(all="ignore"): return np.where(ok, abs(x - m) / s, 0.)
def fails(get, M, skip=None):
    out = []
    for k in PROF + SCAL:
        R = M[k] if skip is None else np.delete(M[k], skip, 0); q = z(get(k), R)
        if np.max(q) > 3: out.append(f"{k} {np.sum(q > 3)}/{np.size(q)} max {np.max(q):.1f}")
    return out
def load(f):
    D = {k: f[k][:].astype("f8") for k in SCAL}
    for k in PROF: h = f[f[k + "_mean"].dimensions[0]][:]; D[k] = f[k][:][:, h <= top].astype("f8")
    return D
a, b = load(A), load(B); n, m = len(A["member"]), len(B["member"]); names = B["member"].names.split()
F = [fails(lambda k: b[k][j], a) for j in range(m)]; L = [fails(lambda k: a[k][j], a, j) for j in range(n)]
print(f"{case}: {sum(not f for f in F)} of {m} cm1k members pass; yardstick: {sum(not f for f in L)} of {n} Fortran members pass against the others")
for q, f in zip(names, F): print(f"  {q:16s}", "; ".join(f) or "pass")
for q, f in zip(A["member"].names.split(), L):
    if f: print(f"  Fortran {q:10s}", "; ".join(f))
