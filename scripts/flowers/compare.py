#!/usr/bin/env python3
"""Flowers: a cm1k run against SAM-UW and the MicroHH control of the authors' archive.
usage: compare.py <run dir> <zenodo dir> <output prefix>
Writes <prefix>.txt (tables) and <prefix>_time.png, <prefix>_profiles.png. Reads finished and unfinished runs.
Definitions, the same for all where the files allow it:
  inversion height   level of the largest d(theta_l)/dz of the mean profile between 500 and 4000 m (theta_l = theta - Lv ql/(cp Exner), ql = cloud + rain,
                     MicroHH: its own theta_l)
  LWP                cloud and rain water. SAM: lwp (holds the rain, checked against qlc + qlr). MicroHH: lwp + qr_path
  cover              cm1k: columns with qc >= min(1e-5 kg/kg, 1% of saturation); MicroHH: any cloud water (ql_cover); SAM: clt (threshold not given in the file).
                     Also for cm1k from the snapshots: LWP > 1e-3 kg/m2, the paper's threshold for its Figure 7
  winds              relative to the ground
"""
import sys, glob, re, warnings
import numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
run, Z, out = sys.argv[1:4]
LV, CP, RD = 2.501e6, 1005.7, 287.04
HOURS = (12, 36, 60, 80)
f = lambda d, n: np.ma.filled(np.ma.masked_less(np.ma.masked_invalid(d[n][:].astype(float)), -1e19), np.nan)
exner = lambda p: (p/1e5)**(RD/CP)

def inversion(z, thl):
    zm = .5*(z[1:] + z[:-1]); g = np.diff(thl, axis=1)/np.diff(z)
    j = (zm > 500) & (zm < 4000)
    return zm[j][np.nanargmax(np.where(np.isfinite(g[:, j]), g[:, j], -9), axis=1)]

def series(h, z, th, qv, qc, qr, u, v, thl, **t):
    return dict(h=h, z=z, thl=thl, prof=dict(theta=th, qv=1e3*qv, qc=1e3*qc, qr=1e3*qr, u=u, v=v), t=dict(zi=inversion(z, thl), **t))

d = nc.Dataset(run + "/out/cm1out_diag.nc"); sq = lambda n: f(d, n).squeeze(axis=(-1, -2))
th, qc, qr, p = sq("th"), sq("qc"), sq("qr"), sq("prs"); um, vm = sq("umove")[:, None], sq("vmove")[:, None]
h = sq("mtime")/3600; rain = 10*sq("rain")                                             # cm -> mm since the start
rate = np.concatenate([[np.nan], np.diff(rain)/np.diff(h)*24])                         # mm/day, mean since the last output
C = series(h, f(d, "zh"), th, sq("qv"), qc, qr, sq("u") + um, sq("v") + vm, th - LV*(qc + qr)/(CP*exner(p)), lwp=1e3*sq("lwp"), rain=rate, acc=rain,
           cover=sq("qcfrac_col"), lhf=sq("lhf"), shf=sq("shf"), sst=sq("tsk"))
s = nc.Dataset(Z + "/EUREC4A_2Feb_1024sqx151_150m_SAM_NC400_km.nc"); hs = (f(s, "time") - 2592000)/3600; dt = np.gradient(hs)
th, qc, qr, p = (f(s, n) for n in ("theta", "qlc", "qlr", "pa"))
S = series(hs, f(s, "zf"), th, f(s, "qv"), qc, qr, f(s, "ua"), f(s, "va"), th - LV*(qc + qr)/(CP*exner(p)), lwp=1e3*f(s, "lwp"), rain=86400*f(s, "pr"),
           acc=np.nancumsum(3600*f(s, "pr")*dt), cover=f(s, "clt"), lhf=f(s, "hfls"), shf=f(s, "hfss"), sst=f(s, "ts"))
m = nc.Dataset(Z + "/eurec4a_Feb2_1024_150m_8kmtop_nonudge_01d.nc"); hm = f(m, "time")/3600; dt = np.gradient(hm)
qc, qr, p, thl = (f(m, n) for n in ("qlc", "qlr", "phydro", "thetal"))
M = series(hm, f(m, "zf"), thl + LV*qc/(CP*exner(p)), f(m, "qt") - qc, qc, qr, f(m, "ua"), f(m, "va"), thl, lwp=1e3*(f(m, "lwp") + f(m, "qr_path")),
           rain=86400*f(m, "pr"), acc=np.nancumsum(3600*f(m, "pr")*dt), cover=f(m, "ql_cover"), lhf=f(m, "hfls"), shf=f(m, "hfss"), sst=f(m, "ta")[:, 0]*np.nan)
ALL = {"cm1k": C, "SAM-UW": S, "MicroHH": M}
snap = []
for q in sorted(glob.glob(run + "/out/cm1out_[0-9]*[0-9].nc")):
    with nc.Dataset(q) as g:
        if "lwp" in g.variables: snap.append((float(np.ravel(g["mtime"][:] if "mtime" in g.variables else g["time"][:])[0])/3600, float((np.ma.filled(g["lwp"][:], 0) > 1e-3).mean())))
snap = np.array(sorted(set(snap))) if snap else np.full((1, 2), np.nan)
T = open(out + ".txt", "w")
def say(*a): print(*a); print(*a, file=T)
say(f"{run}: hours {C['h'][0]:.2f} to {C['h'][-1]:.2f}, {len(C['h'])} profile records")
ice = {n: float(np.nanmax(np.abs(f(d, n)))) for n in ("qi", "qs", "qg", "qice", "fwp") if n in d.variables}
say("largest ice values (kg/kg, kg/m2):", ice)
bad = [n for n in ("th", "qv", "u", "v", "lwp", "lhf") if not np.isfinite(f(d, n)).all()]; say("variables with missing or infinite values:", bad or "none")
NAME = dict(lwp="LWP g/m2", rain="rain mm/day", cover="cloud cover", lhf="latent W/m2", shf="sensible W/m2", zi="inversion m", sst="SST K")
say("\nmeans over 6 h (cm1k / SAM-UW / MicroHH); the last bin only where the run reaches")
say("hours   " + "".join(f"{x:>27s}" for x in NAME.values()) + "   cm1k cover LWP>1e-3")
end = C["h"][-1]
for a in range(0, 84, 6):
    if a >= end: break
    row = []
    for n in NAME: row.append("/".join(f"{np.nanmean(x['t'][n][(x['h'] > a) & (x['h'] <= min(a + 6, end))]):8.3f}" for x in ALL.values()))
    j = (snap[:, 0] > a) & (snap[:, 0] <= a + 6); say(f"{a:2d}-{a+6:2d}   " + " ".join(row) + f"   {snap[j, 1].mean() if j.any() else np.nan:.3f}")
say("\npeaks up to the last hour of the run, 1 h running means")
for k, x in ALL.items():
    n = max(1, int(round(1/np.median(np.diff(x["h"]))))); j = x["h"] <= end + 1e-6; r = []
    for q in ("lwp", "rain", "cover"):
        y = np.convolve(np.nan_to_num(x["t"][q][j]), np.ones(n)/n, "same"); i = int(np.argmax(y)); r.append(f"{NAME[q]} {y[i]:.3f} at h {x['h'][j][i]:.1f}")
    say(f"{k:8s} " + "; ".join(r) + f"; rain total {x['t']['acc'][j][-1]:.4f} mm")
near = lambda x, t: (x["h"] > t - 1) & (x["h"] <= t + 1)
say("\nmean profiles, 2 h means: cm1k minus reference, rms and largest difference (height) from 0 to 5 km and rms from 5 km up")
for t in [t for t in HOURS if t <= end + 1e-6]:
    for r in ("SAM-UW", "MicroHH"):
        o = []
        for n in ("theta", "qv", "u", "v"):
            z = C["z"]; a = np.nanmean(C["prof"][n][near(C, t)], axis=0); b = np.interp(z, ALL[r]["z"], np.nanmean(ALL[r]["prof"][n][near(ALL[r], t)], axis=0)); e = a - b
            w = np.gradient(z); lo, hi = z <= 5000, z > 5000; i = int(np.argmax(np.abs(np.where(lo, e, 0))))
            o.append(f"{n} {np.sqrt((e[lo]**2*w[lo]).sum()/w[lo].sum()):.2f} (max {e[i]:+.2f} at {z[i]:.0f} m), above {np.sqrt((e[hi]**2*w[hi]).sum()/w[hi].sum()) if hi.any() else np.nan:.2f}")
        say(f"h {t:2d} - {r:8s} " + "; ".join(o))
steps = sec = 0
for q in glob.glob(run + "/run.*.log"):
    x = re.findall(r"finished at step \d+, [\d.]+ s; (\d+) steps in ([\d.]+) s", open(q, errors="replace").read())
    if x: steps += int(x[-1][0]); sec += float(x[-1][1])
L = [l for q in glob.glob(run + "/run.*.log") for l in re.findall(r"^step +(\d+) +time +([\d.]+) s.*?([\d.]+) s/step", open(q, errors="replace").read(), re.M)]
if L:
    a = np.unique(np.array(L, float), axis=0); w = np.diff(np.concatenate([[0], a[:, 0]])).clip(0); per = (w*a[:, 2]).sum()/w.sum(); n = a[:, 0].max(); tm = a[:, 1].max()
    say(f"\ncost: {n:.0f} steps to {tm/3600:.2f} h, mean step {tm/n:.2f} s, {per:.4f} s per step on the run's GPUs, {n*per/3600:.2f} h of stepping (without start and output)")

COL = {"cm1k": "#257de0", "SAM-UW": "#f47230", "MicroHH": "#00b894"}; INK, INK2 = "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.grid": True,
                     "grid.color": "#e7e7e7", "grid.linewidth": .6, "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True})
fig, ax = plt.subplots(3, 2, figsize=(10, 8), sharex=True, constrained_layout=True)
for a, n in zip(ax.flat, ("lwp", "rain", "cover", "zi", "lhf", "shf")):
    for k, x in ALL.items():
        y = x["t"][n]; w = max(1, int(round(1/np.median(np.diff(x["h"]))))); j = np.arange(len(y))
        if n not in ("lhf", "shf"): y = np.array([np.nanmean(y[max(0, i - w//2):i + w//2 + 1]) if np.isfinite(y[max(0, i - w//2):i + w//2 + 1]).any() else np.nan for i in j])
        a.plot(x["h"], y, color=COL[k], lw=2, label=k, zorder=3 if k == "cm1k" else 2)
    a.set_title(NAME[n], loc="left", fontsize=10); a.set_ylim(bottom=0 if n != "zi" else None); a.set_xlim(0, 83); a.set_xticks(range(0, 84, 12))
for a in ax[-1]: a.set_xlabel("hours since 31 Jan 2020, 00 UTC")
fig.legend(*ax[0, 0].get_legend_handles_labels(), loc="outside upper right", ncols=3, frameon=False)
fig.savefig(out + "_time.png", dpi=150); plt.close(fig)
hh = [t for t in HOURS if t <= end + 1e-6] or [C["h"][-1]]
P = [("theta", "theta, K"), ("qv", "vapour, g/kg"), ("u", "u, m/s"), ("v", "v, m/s"), ("qc", "cloud water, g/kg")]
fig, ax = plt.subplots(len(hh), 5, figsize=(13, 2.9*len(hh)), sharey=True, constrained_layout=True, squeeze=False)
for i, t in enumerate(hh):
    for a, (n, lab) in zip(ax[i], P):
        for k, x in ALL.items(): a.plot(np.nanmean(x["prof"][n][near(x, t)], axis=0), x["z"]/1e3, color=COL[k], lw=2, label=k, zorder=3 if k == "cm1k" else 2)
        if i == len(hh) - 1: a.set_xlabel(lab)
    ax[i, 0].set_ylabel("height, km"); ax[i, 0].set_title(f"hour {t:.0f}", loc="left", fontsize=10); ax[i, 0].set_ylim(0, 8.2)
fig.legend(*ax[0, 0].get_legend_handles_labels(), loc="outside upper right", ncols=3, frameon=False)
fig.savefig(out + "_profiles.png", dpi=110)
