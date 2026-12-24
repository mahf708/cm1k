#!/usr/bin/env python3
"""LWP, rain, cloud cover and largest cloud of two cm1k runs beside the four models of the archive of Raghunathan et al. (2025).

  compare_models.py ARCHIVE FULL_RUN SMALL_RUN FULL_CLOUDS SMALL_CLOUDS MONC_CLOUDS PREFIX

The three cloud tables come from cloud_size.py. Writes PREFIX.txt, PREFIX_time.png and PREFIX_maps.png (maps of FULL_RUN).
LWP is cloud and rain water in all models. DALES gives its surface rain as a latent heat flux, W/m2, divided here by 2.5e6 J/kg.
"""
import argparse
import glob

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4 as nc
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for name in ("archive", "full", "small", "full_clouds", "small_clouds", "monc_clouds", "prefix"):
    p.add_argument(name)
args = p.parse_args()
FULL, SMALL = "cm1k 153.6 km", "cm1k 38.4 km"
EVENTS = ((54, 72), (72, 83.01))


def var(d, name):
    return np.ma.filled(np.ma.masked_less(np.ma.masked_invalid(d[name][:].astype(float)), -998), np.nan)


def archive(name):
    return nc.Dataset(f"{args.archive}/{name}")


def cm1k(run):
    """Hour, LWP in g/m2, rain in mm/day (mean since the last output)."""
    d = nc.Dataset(run + "/out/cm1out_diag.nc")
    h, rain = var(d, "mtime").ravel()/3600, 10*var(d, "rain").ravel()
    return h, 1e3*var(d, "lwp").ravel(), np.r_[0, np.diff(rain)/np.diff(h)*24]


sam = archive("EUREC4A_2Feb_1024sqx151_150m_SAM_NC400_km.nc")
micro = archive("eurec4a_Feb2_1024_150m_8kmtop_nonudge_01d.nc")
dales, dales_series = archive("profiles.001.nc"), archive("tmser.001.nc")
monc, monc_maps = archive("d20200202_diagnostic_0+1d.nc"), archive("d20200202_diagnostic_2d.nc")
sam_hour = (var(sam, "time") - 2592000)/3600
dales_lwp = ((var(dales, "ql") + var(dales, "sv002"))*var(dales, "rhobf")*np.gradient(var(dales, "zt"))).sum(1)
MODELS = {
    FULL: cm1k(args.full), SMALL: cm1k(args.small),
    "SAM-UW": (sam_hour, 1e3*var(sam, "lwp"), 86400*var(sam, "pr")),
    "MicroHH": (var(micro, "time")/3600, 1e3*(var(micro, "lwp") + var(micro, "qr_path")), 86400*var(micro, "pr")),
    "DALES": (var(dales, "time")/3600, 1e3*dales_lwp, np.maximum(var(dales, "precmn")[:, 0], 0)/2.5e6*86400),
    "MONC": (var(monc, "time")/3600, 1e3*(var(monc, "LWP_mean") + var(monc, "RWP_mean")), 86400*var(monc, "surface_precip_mean")),
}
CLOUDS = {FULL: np.loadtxt(args.full_clouds), SMALL: np.loadtxt(args.small_clouds), "MONC": np.loadtxt(args.monc_clouds)}


def hourly(h, x):
    return np.array([np.nanmean(x[(h > q - .5) & (h <= q + .5)]) for q in h])


def peak(h, x, a, b, digits):
    j = (h >= a) & (h <= b)
    i = x[j].argmax()
    return f"{x[j][i]:.{digits}f} ({h[j][i]:.1f})"


def cover(maps):
    """Hour and the share of the area with LWP above 0.001, 0.01 and 0.05 kg/m2."""
    return np.array([[h] + [(lwp > x).mean() for x in (1e-3, 1e-2, 5e-2)] for h, lwp in maps])


def run_maps(run):
    for f in sorted(glob.glob(run + "/out/cm1out_[0-9]*[0-9].nc")):
        with nc.Dataset(f) as d:
            yield float(d["time"][0])/3600, np.ma.filled(d["lwp"][0], 0)


def tables():
    out = ["peaks of 1 h means: LWP g/m2 (hour), rain mm/day (hour); rain total mm; largest cloud km (hour)"]
    for n, (h, lwp, rain) in MODELS.items():
        o = [f"  {n:14s}"]
        for a, b in EVENTS:
            o.append(f"h {a}-{b:.0f}: LWP {peak(h, hourly(h, lwp), a, b, 2)} rain {peak(h, hourly(h, rain), a, b, 2)}"
                     + (f" cloud {peak(CLOUDS[n][:, 0], CLOUDS[n][:, 2], a, b, 1)}" if n in CLOUDS else ""))
        o.append(f"total {np.nansum(rain*np.gradient(h))/24:.3f} mm to h {h[-1]:.1f}")
        out.append(" | ".join(o))
    out += ["means over 6 h, LWP g/m2 / rain mm/day", "  hours " + " ".join(f"{n:>16s}" for n in MODELS)]
    mean = lambda h, x, a: np.nanmean(x[(h > a) & (h <= a + 6)], axis=0)
    for a in range(0, 84, 6):
        out.append(f"  {a:2d}-{a+6:2d} " + " ".join(f"{mean(h, lwp, a):8.2f}/{mean(h, r, a):7.3f}" for h, lwp, r in MODELS.values()))
    lwp2 = ((float(t)/3600, np.ma.filled(monc_maps["lwp"][i], 0) + np.ma.filled(monc_maps["rwp"][i], 0)) for i, t in enumerate(monc_maps["time"][:]))
    maps = {FULL: cover(run_maps(args.full)), SMALL: cover(run_maps(args.small)), "MONC": cover(lwp2)}
    own = {"SAM-UW": (sam_hour, var(sam, "clt")), "MicroHH": (var(micro, "time")/3600, var(micro, "ql_cover")),
           "DALES": (var(dales_series, "time")/3600, var(dales_series, "cfrac"))}
    out.append("cloud cover, LWP > 0.001 / 0.01 / 0.05 kg/m2; from the files: SAM-UW clt (threshold not stated), MicroHH ql_cover, DALES cfrac")
    for a in range(0, 84, 6):
        out.append(f"  {a:2d}-{a+6:2d} " + " | ".join([n + " " + "/".join(f"{x:.3f}" for x in mean(c[:, 0], c[:, 1:], a)) for n, c in maps.items()]
                                                       + [f"{n} {mean(h, x, a):.3f}" for n, (h, x) in own.items()]))
    with open(args.prefix + ".txt", "w") as f:
        f.write("\n".join(out) + "\n")


def time_figure():
    colour = {FULL: "#257de0", SMALL: "#257de0", "SAM-UW": "#f47230", "MicroHH": "#00b894", "DALES": "#f2a600", "MONC": "#ee7fac"}
    fig, ax = plt.subplots(3, 1, figsize=(10, 10), sharex=True, constrained_layout=True)
    lines = {}
    for n in reversed(MODELS):
        h, lwp, rain = MODELS[n]
        style = dict(color=colour[n], lw=3 if n == FULL else 2, ls=(0, (4, 1.6)) if n == SMALL else "-")
        lines[n], = ax[0].plot(h, hourly(h, lwp), **style)
        ax[1].plot(h, hourly(h, rain), **style)
        if n in CLOUDS:
            ax[2].plot(CLOUDS[n][:, 0], CLOUDS[n][:, 2], **style)
    for a, title in zip(ax, ("Liquid water path (cloud and rain), g/m²", "Rain at the surface, mm/day",
                             "Length of the largest cloud (root of its area, LWP above 0.01 kg/m²), km; of the archive, MONC only")):
        a.set_title(title, loc="left", fontsize=11)
        a.set_ylim(bottom=0)
    ax[2].set(xlim=(24, 83), xticks=range(24, 84, 6), xlabel="Hours since 31 January 2020, 00 UTC")
    fig.legend([lines[n] for n in MODELS], list(MODELS), loc="outside upper left", ncols=6, frameon=False, handlelength=2.6)
    fig.savefig(args.prefix + "_time.png", dpi=150)


def map_figure(hours=(54, 60, 63, 66, 72, 80)):
    blue = LinearSegmentedColormap.from_list("blue", ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
    lwp = {round(h, 2): x for h, x in run_maps(args.full) if round(h, 2) in hours}
    fig, ax = plt.subplots(2, 3, figsize=(12, 8.6), constrained_layout=True, sharex=True, sharey=True)
    for a, h in zip(ax.flat, hours):
        im = a.imshow(np.maximum(lwp[h], .001), origin="lower", extent=(0, 153.6, 0, 153.6), cmap=blue, norm=LogNorm(.005, 1), interpolation="nearest")
        a.set_title(f"Hour {h}", loc="left", fontsize=11)
        a.grid(False)
        a.set(xticks=(0, 50, 100, 150), yticks=(0, 50, 100, 150))
    for a in ax[-1]:
        a.set_xlabel("km")
    for a in ax[:, 0]:
        a.set_ylabel("km")
    fig.suptitle("cm1k, 153.6 km box: liquid water path of cloud and rain", x=.01, ha="left", fontsize=12)
    bar = fig.colorbar(im, ax=ax, shrink=.6, label="kg/m²", extend="both")
    bar.set_ticks([.01, .1, 1], labels=["0.01", "0.1", "1"])
    bar.ax.minorticks_off()
    fig.savefig(args.prefix + "_maps.png", dpi=125)


plt.rcParams.update({"font.size": 11, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": "#666", "xtick.color": "#666", "ytick.color": "#666", "text.color": "#191919",
                     "axes.grid": True, "grid.color": "#e7e7e7", "grid.linewidth": .7, "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True})
tables()
time_figure()
map_figure()
