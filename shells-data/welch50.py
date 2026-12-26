"""welch50.py [MEMBERS at 50 m, default all]: full hour, 50 m runs against the 8 runs per season at 100 m. Written on 25 Dec 2026 before member 2 was finished.
Values of each run at the time when its own mean kinetic energy is largest ("peak", as in grid50.py) and at the end. By season and dry minus wet: means, scatter (sd) and the Welch 95% range of
50 m minus 100 m; for dry minus wet the four variances are added, with Welch-Satterthwaite degrees of freedom. Main questions: deep, m200, peak, dry minus wet of ke_b, ke_beff, ke_vn."""
import sys, glob, numpy as np
from scipy.stats import t as T
import netCDF4  # noqa: F401  (same environment as the other scripts)
Q = ("ke", "ke_sum", "ke_b", "ke_vb", "ke_beff", "ke_vl", "ke_vn"); mem = sys.argv[1:] or None
def files(s, g): return [f for f in sorted(glob.glob(f"curves/{s}_{g}_m?.npz")) if g == "100m" or mem is None or f[-5] in mem]
def val(f, tag):
    d = np.load(f); i = int(d[tag+"_ke"].argmax()); return np.array([d[f"{tag}_{q}"][j] for j in (i, -1) for q in Q]+[len(d[tag+"_parcels"]), d[tag+"_cloud"].max()+1])
def welch(groups):       # (sign, values): sum of sign*mean, half width of the 95% range, sd-free t value
    m = sum(k*x.mean() for k, x in groups); v = [x.var(ddof=1)/len(x) for _, x in groups if len(x) > 1]
    if len(v) < len(groups): return m, np.nan, np.nan
    df = sum(v)**2/sum(a*a/(len(x)-1) for a, (_, x) in zip(v, groups)); return m, T.ppf(.975, df)*sum(v)**.5, df
N = [q+" "+w for w in ("peak", "end") for q in Q]+["parcels", "clouds"]
F = {(s, g): files(s, g) for s in ("wet", "dry") for g in ("100m", "50m")}; print({k: [f[-5] for f in v] for k, v in F.items()})
for m in ("m200", "m400", "authors"):
    for k in ("deep", "congestus"):
        X = {a: np.array([val(f, f"{m}_{k}") for f in fs]) for a, fs in F.items()}; print(f"\n== {m} {k}")
        for i, n in enumerate(N):
            x = {a: v[:, i] for a, v in X.items()}; o = f"  {n:13s}"
            for s in ("wet", "dry"):
                a, b = x[s, "100m"], x[s, "50m"]; d, h, _ = welch([(1, b), (-1, a)]); o += f" | {s} {a.mean():7.2f} ({a.std(ddof=1):.2f}) {b.mean():7.2f} ({b.std(ddof=1) if len(b)>1 else np.nan:.2f}) {d:+6.2f} [{d-h:+.2f},{d+h:+.2f}]"
            a = x["dry", "100m"].mean()-x["wet", "100m"].mean(); d, h, df = welch([(1, x["dry", "50m"]), (-1, x["wet", "50m"]), (-1, x["dry", "100m"]), (1, x["wet", "100m"])])
            p = x["dry", "50m"]-x["wet", "50m"]; b, hb, _ = welch([(1, x["dry", "50m"]), (-1, x["wet", "50m"])]); _, ha, _ = welch([(1, x["dry", "100m"]), (-1, x["wet", "100m"])])
            print(o+f" | d-w 100m {a:6.2f} [{a-ha:+.2f},{a+ha:+.2f}] 50m {b:6.2f} [{b-hb:+.2f},{b+hb:+.2f}] diff {d:+6.2f} [{d-h:+.2f},{d+h:+.2f}] df {df:.1f} pairs", *[f"{v:+.2f}" for v in p])
