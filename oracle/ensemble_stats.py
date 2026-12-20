"""ensemble_stats.py <bomex|rico> OUT.nc MEMBER_DIR... [--check NAME=DIR ...]: mean and spread of a seed ensemble, from each run's cm1out_diag.nc.

Writes, for each quantity X: X (member, ...), X_mean, X_sd (n-1), X_min, X_max.
  profiles  mean over (T0, T1] of the 60 s diagnostics: BOMEX hours 3-6, RICO hours 20-24
  series    every 60 s; rates from the accumulated surface rain (prate itself holds only the last time step)
  scalars   window means of the series, and for RICO the time rain starts
--check: compares runs that are NOT members (a C++ run, or the Fortran with the stock seed). At each level below ZTOP, the run is
outside when |x - mean| > t(0.975, n-1) sd sqrt(1 + 1/n). For Gaussian scatter another member would be outside 5 % of the time; cloud and
rain are skewed, so this is approximate. Neighbouring levels are correlated, so the same number for each member against the others (leave-one-out) is printed as the yardstick.
Needs numpy, netCDF4, scipy (module load python)."""
import sys, os, numpy as np, netCDF4 as nc
from scipy.stats import t as tdist
CASE = {"bomex": dict(T0=10800., T1=21600., ZTOP=2500.), "rico": dict(T0=72000., T1=86400., ZTOP=3500.)}
RAIN = dict(total_mm=0.01, rate_mmday=0.1)   # two definitions of "rain has started" (domain mean)
PROF = {"thl": ("K", "liquid-water potential temperature"), "qt": ("g/kg", "total water mixing ratio"), "u": ("m/s", "u wind relative to the ground"),
        "v": ("m/s", "v wind relative to the ground"), "cldfrac": ("1", "cloud fraction (frac_c: qc+qi >= qcrit)"), "tke_res": ("m2/s2", "resolved TKE"),
        "tke_sgs": ("m2/s2", "subgrid TKE"), "tke_tot": ("m2/s2", "resolved + subgrid TKE"), "qc": ("g/kg", "cloud water"), "qr": ("g/kg", "rain water")}
SER = {"cldcover": ("1", "cloud cover (qcfrac_col: fraction of columns with cloud water)"), "lwp": ("g/m2", "liquid water path, cloud + rain"),
       "cwp": ("g/m2", "cloud water path"), "rwp": ("g/m2", "rain water path"), "rain_acc": ("mm", "accumulated surface rain, domain mean"),
       "rain_rate": ("mm/day", "surface rain rate, mean over the preceding 10 minutes")}

def read(d, c):
    f = nc.Dataset(os.path.join(d, "cm1out_diag.nc")); f.set_auto_mask(False); g = lambda v: (lambda x: np.where(x < -9e5, np.nan, x))(np.squeeze(f[v][:]).astype("f8"))   # -999999.9 = missing
    t = np.asarray(f["mtime"][:], "f8").ravel(); w = (t > c["T0"] + 1) & (t <= c["T1"] + 1)
    assert abs(t[0]) < 1 and abs(t[-1] - c["T1"]) < 1 and np.allclose(np.diff(t), 60, atol=.01), (d, t[-1], "incomplete or uneven output times")
    um, vm = g("umove"), g("vmove"); p = {}
    for k, v, s in (("thl", "thl", 1), ("qt", "qt", 1e3), ("cldfrac", "frac_c", 1), ("tke_res", "tke_res_zf", 1), ("tke_sgs", "tke_sgs", 1), ("qc", "qc", 1e3), ("qr", "qr", 1e3)):
        p[k] = g(v if v in f.variables else "qcfrac")[w].mean(0) * s   # cm1k has no frac_c; without ice it equals qcfrac
    p["u"] = (g("u") + um.reshape(-1, 1))[w].mean(0); p["v"] = (g("v") + vm.reshape(-1, 1))[w].mean(0); p["tke_tot"] = p["tke_res"] + p["tke_sgs"]
    r = g("rain") * 10; rr = np.zeros_like(r); rr[10:] = (r[10:] - r[:-10]) / 600 * 86400
    s = dict(cldcover=g("qcfrac_col"), lwp=g("lwp") * 1e3, cwp=g("cwp") * 1e3, rwp=g("rwp") * 1e3, rain_acc=r, rain_rate=rr)
    x = {k + "_win": v[w].mean() for k, v in s.items() if k not in ("rain_acc", "rain_rate")}
    i0 = np.argmin(abs(t - c["T0"])); x["rain_rate_win"] = (r[-1] - r[i0]) / (c["T1"] - c["T0"]) * 86400; x["rain_total"] = r[-1]
    h = lambda m: t[np.argmax(m)] / 3600 if m.any() else np.nan
    x["rain_start_total"] = h(r >= RAIN["total_mm"]); x["rain_start_rate"] = h(rr >= RAIN["rate_mmday"])
    x["peak_tke_tot"] = np.nanmax(p["tke_tot"]); x["peak_cldfrac"] = p["cldfrac"].max()
    return t, g("zh"), g("zf"), p, s, x

def outside(x, M):
    """% of levels outside the 95 % range, largest |x - mean|/sd, and the number of bad levels: not finite where the members are, or
    different from the members where they all agree (sd about 0, for example cloud where no member has any). Bad levels count as outside."""
    n = len(M); mu = M.mean(0); sd = M.std(0, ddof=1); d = abs(x - mu); use = np.isfinite(mu); tiny = 1e-6 * np.nanmax(abs(mu)) if use.any() else 0
    var = use & (sd > 1e-7 * (abs(mu) + 1e-12)); bad = use & (~np.isfinite(x) | (~var & (d > tiny))); good = var & np.isfinite(x)
    out = bad | (good & (d > tdist.ppf(.975, n - 1) * sd * np.sqrt(1 + 1 / n))); m = var | bad
    return (100 * out.sum() / m.sum() if m.any() else 0., (d[good] / sd[good]).max() if good.any() else np.nan, int(bad.sum()))

def main():
    np.seterr(invalid="ignore")
    a = sys.argv[1:]; i = a.index("--check") if "--check" in a else len(a); case, out, dirs, chk = a[0], a[1], a[2:i], [x.split("=") for x in a[i + 1:]]
    c = CASE[case]; R = [read(d, c) for d in dirs]; K = [(n, read(d, c)) for n, d in chk]; t, zh, zf = R[0][:3]
    for d, q in list(zip(dirs, R)) + [(n, q) for n, q in K]:
        for a0, b0, what in ((t, q[0], "output times"), (zh, q[1], "zh"), (zf, q[2], "zf")):
            if a0.shape != b0.shape or not np.allclose(a0, b0, rtol=1e-5, atol=.01): sys.exit(f"{d}: {what} differ from {dirs[0]}")
    f = nc.Dataset(out, "w"); f.title = f"CM1 r21.0 (cm1-ucla 78c10fc) {case.upper()} seed ensemble: members, mean and spread"; f.source_runs = " ".join(map(os.path.abspath, dirs))
    f.window = f"profiles and *_win scalars: {c['T0']:.0f} s < t <= {c['T1']:.0f} s"; f.rain_start = f"rain_start_total: first time with {RAIN['total_mm']} mm accumulated; rain_start_rate: first 10-min mean rate >= {RAIN['rate_mmday']} mm/day (hours, domain mean)"
    for n, v in (("member", np.arange(len(R))), ("time", t), ("zh", zh), ("zf", zf)):
        f.createDimension(n, len(v)); f.createVariable(n, "f8", (n,))[:] = v
    f["member"].names = " ".join(os.path.basename(os.path.normpath(d)) for d in dirs); f["time"].units = "s"; f["zh"].units = f["zf"].units = "m"
    def put(k, M, dim, u, l):
        for s, v, d in (("", M, ("member",) + dim), ("_mean", M.mean(0), dim), ("_sd", M.std(0, ddof=1), dim), ("_min", M.min(0), dim), ("_max", M.max(0), dim)):
            q = f.createVariable(k + s, "f8", d, zlib=bool(d)); q[...] = v; q.units = u; q.long_name = l
    P = {k: np.stack([r[3][k] for r in R]) for k in PROF}; S = {k: np.stack([r[4][k] for r in R]) for k in SER}; X = {k: np.array([r[5][k] for r in R]) for k in R[0][5]}
    for k in PROF: put(k, P[k], ("zf",) if P[k].shape[1] == len(zf) else ("zh",), *PROF[k])
    for k in SER: put(k + "_t", S[k], ("time",), *SER[k])
    for k in X: put(k, X[k], (), "", k)
    for n, r in K:
        for k in PROF: q = f.createVariable(f"{k}_{n}", "f8", ("zf",) if P[k].shape[1] == len(zf) else ("zh",)); q[:] = r[3][k]
        for k in SER: q = f.createVariable(f"{k}_t_{n}", "f8", ("time",)); q[:] = r[4][k]
        for k in X: f.createVariable(f"{k}_{n}", "f8")[...] = r[5][k]
    f.close()
    print(f"{case}: {len(R)} members, window {f_h(c)}\n{'scalar':18s}{'mean':>10s}{'sd':>10s}{'min':>10s}{'max':>10s}" + "".join(f"{n:>10s}" for n, _ in K))
    for k in X: print(f"{k:18s}{X[k].mean():10.4g}{X[k].std(ddof=1):10.2g}{X[k].min():10.4g}{X[k].max():10.4g}" + "".join(f"{r[5][k]:10.4g}" for _, r in K))
    z = lambda k: (zf if P[k].shape[1] == len(zf) else zh) <= c["ZTOP"]
    print(f"\n% of levels below {c['ZTOP']:.0f} m outside the 95 % range (leave-one-out: median and max of the members), max |x-mean|/sd")
    for k in PROF:
        m = z(k); L = [outside(P[k][j][m], np.delete(P[k], j, 0)[:, m])[0] for j in range(len(R))]
        print(f"{k:9s} leave-one-out {np.median(L):5.1f} {max(L):5.1f}" + "".join("   %s %5.1f  max %.1f sd  bad levels %d" % ((n,) + outside(r[3][k][m], P[k][:, m])) for n, r in K) + f"   largest sd {np.nanmax(P[k].std(0, ddof=1)[m]):.3g} {PROF[k][0]}")
def f_h(c): return f"{c['T0']/3600:g}-{c['T1']/3600:g} h"
main()
