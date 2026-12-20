#!/usr/bin/env python3
"""The life of a run in one figure, from cm1out_diag.nc: mean cloud water and rain with height and time, cloud cover, and surface rain
(after Figures 2 and 3 of Khairoutdinov et al., 2009).   evolution.py <run dir/out> <output.png> [title] [top in m]"""
import sys
import numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

run, out = sys.argv[1:3]
title = sys.argv[3] if len(sys.argv) > 3 else ""
ztop = float(sys.argv[4]) if len(sys.argv) > 4 else 3000.0
d = nc.Dataset(run + "/cm1out_diag.nc")
h = d["time"][:] / 3600
z = d["zh"][:] * (1000.0 if d["zh"].units.startswith("k") else 1.0)
var = lambda *names: next(np.ma.filled(d[n][:], np.nan).squeeze() for n in names if n in d.variables)
qc, qr = var("qc_zh", "qc", "qcavg"), var("qr_zh", "qr", "qravg")
# Some records of a variable can hold impossible values (cm1k issue 40): in the runs seen so far, the bad values come back exactly
# 9 records later.  Such records are left out of that variable's curve, and so is a cloud cover of 0 or below after two hours.
t = d["time"][:]
def repeats(n, lag=9):
    v = np.ma.filled(d[n][:], np.nan).reshape(len(t), -1); same = np.all(v[lag:] == v[:-lag], axis=1)
    b = np.zeros(len(t), bool); b[lag:] |= same; b[:-lag] |= same
    return b & (t > 7200)
cover, rain = var("qcfrac_col", "cldfrac"), var("rain")
badc = repeats("qcfrac_col") | ((cover <= 0) & (t > 7200)) if "qcfrac_col" in d.variables else np.zeros(len(t), bool)
badr = repeats("rain")
badp = repeats("qc_zh" if "qc_zh" in d.variables else "qc") | repeats("qr_zh" if "qr_zh" in d.variables else "qr")
if (badc | badr | badp).any():
    print(f"evolution.py: left out {badc.sum()} cloud-cover, {badr.sum()} rain and {badp.sum()} profile records with impossible values")
cover_h, cover = h[~badc], cover[~badc]
qc[badp], qr[badp] = np.nan, np.nan
rain_h, rain, seconds = h[~badr], rain[~badr], t[~badr]
plt.rcParams.update({"font.family": "STIXGeneral", "font.size": 13, "mathtext.fontset": "stix", "axes.edgecolor": "#26303c", "text.color": "#26303c", "axes.labelcolor": "#26303c",
                     "xtick.color": "#26303c", "ytick.color": "#26303c", "axes.spines.top": False, "axes.spines.right": False})
paper = "#faf6ec"
cloud = LinearSegmentedColormap.from_list("c", ["#0f263e", "#3d607d", "#92a9b5", "#e0d9c7", "#fffbf0"])
rate = np.gradient(rain, seconds) * 10 * 86400     # rain is in cm since the start
wet = np.nanmax(rate) > 0.005
n = 3 if wet else 2         # no rain panel for a dry run
fig, ax = plt.subplots(n, 1, figsize=(11, 8 if wet else 6.5), sharex=True, height_ratios=[3, 1, 1][:n], facecolor=paper, layout="constrained")
for a in ax: a.set_facecolor(paper)
x = np.ma.masked_invalid(qc.T * 1e6)
p = ax[0].pcolormesh(h, z / 1000, x, cmap=cloud, vmin=0, vmax=np.nanpercentile(x.filled(0), 99.7), shading="nearest", rasterized=True)
r = qr.T * 1e6
lev = [v for v in (0.3, 1, 3, 10) if v < np.nanmax(r)]
if lev: ax[0].contour(h, z / 1000, r, levels=lev, colors="#b96648", linewidths=1.1)
ax[0].set(ylim=(0, ztop / 1000), ylabel="height (km)")
ax[0].set_title(title, loc="left", style="italic", fontsize=17)
fig.colorbar(p, ax=ax[0], pad=0.01, label="mean cloud water (mg/kg)").outline.set_visible(False)
if lev: ax[0].text(0.01, 0.95, "lines: mean rain water, " + ", ".join(f"{v:g}" for v in lev) + " mg/kg", transform=ax[0].transAxes, color="#f5efdf", va="top")
ax[1].plot(cover_h, 100 * cover, color="#28507a", lw=1.6); ax[1].set(ylabel="cloud cover (%)", ylim=(0, None))
if wet:
    ax[2].fill_between(rain_h, np.convolve(rate, np.ones(5) / 5, "same"), color="#b96648", lw=0); ax[2].set(ylabel="rain (mm/day)", ylim=(0, None))
ax[-1].set(xlabel="hours since the start", xlim=(h[0], h[-1]))
fig.savefig(out, dpi=160, facecolor=paper)
