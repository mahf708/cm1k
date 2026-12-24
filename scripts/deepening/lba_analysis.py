#!/usr/bin/env python3
"""lba_analysis.py [--figure lba.png] name=run_dir [name=run_dir ...]

From cm1out_diag.nc and cm1out_stats.nc of LBA runs: a table every 30 min (rain, cloud top and base, cover, largest w), the times of the first
cloud and rain, and a figure with the stages that Khairoutdinov and Randall (2006, 10.1175/JAS3810.1) describe. Needs numpy, netCDF4, matplotlib.

Cloud: qcfrac and qifrac of cm1out_diag.nc, the share of points at a level with cloud water, or with ice, snow and graupel together, above
min(1e-5, 1% of saturation) kg/kg. Top: the highest level where the larger share is above SHARE; base: the lowest with cloud water. "Highest cloud":
a share above ANY, a few points in the domain.
"""
import argparse
import os

import numpy as np
from netCDF4 import Dataset

SHARE, ANY = 1e-3, 1e-6
START = 7.5                       # local time at the start, h
# text of Khairoutdinov and Randall (2006), sections 3 and 5: local time (h), what
STAGES = [(9.5, "first clouds"), (10.5, "first light rain"), (11.5, "rain spins up"), (12.5, "deep clouds")]
KR06_TOP = (13.5, 12.0)           # deep clouds "with tops to 12 km" at 13:30


def series(d, name):
    v = d.variables[name][:]
    return np.ma.filled(v, np.nan).reshape(v.shape[0], -1).squeeze() if v.ndim > 1 else np.ma.filled(v, np.nan)


def read(run):
    out = {}
    with Dataset(os.path.join(run, "cm1out_diag.nc")) as d:
        out["t"] = series(d, "mtime") / 3600
        zh = np.ma.filled(d.variables["zh"][:], np.nan).astype(float)
        out["z"] = zh / 1000 if d.variables["zh"].units.strip() == "m" else zh
        out["rain"] = series(d, "rain") * 10                       # cm to mm
        out["water"] = series(d, "qcfrac")
        out["cloud"] = np.maximum(out["water"], series(d, "qifrac"))
        out["cover"] = np.maximum(series(d, "qcfrac_col"), series(d, "qifrac_col"))
    with Dataset(os.path.join(run, "cm1out_stats.nc")) as d:
        out["ts"], out["wmax"] = series(d, "mtime") / 3600, series(d, "wmax")
    for k, share in (("", SHARE), ("_any", ANY)):
        there = out["cloud"] > share
        some = there.any(axis=1)
        out["top" + k] = np.where(some, out["z"][there.shape[1] - 1 - there[:, ::-1].argmax(axis=1)], np.nan)
    water = out["water"] > SHARE
    out["base"] = np.where(water.any(axis=1), out["z"][water.argmax(axis=1)], np.nan)
    return out


def rate(r, t0, t1):
    """Mean rain rate (mm/h) between two times (h), from the accumulated rain"""
    a, b = np.interp([t0, t1], r["t"], r["rain"])
    return (b - a) / (t1 - t0)


def first(t, yes):
    return t[np.argmax(yes)] if yes.any() else np.nan


def clock(t):
    return "-" if np.isnan(t) else f"{int(START + t + 1e-6):02d}:{round((START + t + 1e-6) % 1 * 60) % 60:02d}"


def table(name, r):
    print(f"\n{name}: {r['t'][0]:.2f} to {r['t'][-1]:.2f} h, start at 07:30 local time")
    steps = np.diff(r["rain"]) / np.diff(r["t"])
    print("first cloud", clock(first(r["t"], r["cloud"].max(axis=1) > ANY)),
          "| first rain above 0.001 mm/h", clock(first(r["t"][1:], steps > 1e-3)),
          "| above 0.1 mm/h", clock(first(r["t"][1:], steps > 0.1)),
          "| top above 6 km", clock(first(r["t"], r["top"] > 6)), "| above 10 km", clock(first(r["t"], r["top"] > 10)))
    print("highest cloud above 5, 8, 10 and 12 km:", ", ".join(clock(first(r["t"], r["top_any"] > z)) for z in (5, 8, 10, 12)))
    print("| local | rain, 30 min mean (mm/h) | rain so far (mm) | cloud base (km) | cloud top (km) | highest cloud (km) | cover (%) | largest w (m/s) |")
    print("|---|---|---|---|---|---|---|---|")
    for t in np.arange(0.5, r["t"][-1] + 1e-3, 0.5):
        n, w = np.argmin(abs(r["t"] - t)), (r["ts"] > t - 0.5) & (r["ts"] <= t + 1e-3)
        v = [rate(r, t - 0.5, t), np.interp(t, r["t"], r["rain"]), r["base"][n], r["top"][n], r["top_any"][n], 100 * r["cover"][n], np.nanmax(r["wmax"][w])]
        print(f"| {clock(t)} | " + " | ".join("-" if np.isnan(x) else f"{x:.{d}f}" for x, d in zip(v, (3, 2, 2, 1, 1, 1, 1))) + " |")


def figure(path, runs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ivory, navy, rust = "#faf5e6", "#1f2d4d", "#b5532a"
    colors = [navy, rust, "#6f8f72", "#c79a3b", "#7a5c99", "#3f8fa3"]
    plt.rcParams.update({"figure.facecolor": ivory, "axes.facecolor": ivory, "text.color": navy, "axes.labelcolor": navy, "axes.edgecolor": navy,
                         "xtick.color": navy, "ytick.color": navy, "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    name, r = next(iter(runs.items()))
    fig, ax = plt.subplots(3, 1, figsize=(8, 9), sharex=True, constrained_layout=True, height_ratios=[3, 2, 2])
    levels = [1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 1]
    cm = matplotlib.colors.LinearSegmentedColormap.from_list("ink", ["#dfe1df", "#8b9ab3", navy])
    x = START + r["t"]
    c = ax[0].contourf(x, r["z"], r["cloud"].T, levels=levels, cmap=cm, norm=matplotlib.colors.BoundaryNorm(levels, cm.N))
    fig.colorbar(c, ax=ax[0], label="share of points with cloud", format="%g")
    ax[0].plot(*KR06_TOP, "o", color=rust, ms=8, label="Khairoutdinov and Randall (2006): tops of 12 km")
    ax[0].set(ylim=(0, 16), ylabel="height (km)", title=f"{name}: cloud")
    ax[0].legend(frameon=False, loc="upper left")
    for (n, q), col in zip(runs.items(), colors):
        edges = np.arange(0, q["t"][-1] + 1e-3, 1 / 6)
        ax[1].stairs([rate(q, a, b) for a, b in zip(edges, edges[1:])], START + edges, baseline=None, color=col, lw=1.8, label=n)
        ax[2].plot(START + q["t"], q["top"], color=col, lw=1.8)
        ax[2].plot(START + q["t"], q["top_any"], color=col, lw=0.9, ls="--")
    ax[1].set(ylabel="rain (mm/h, 10 min mean)")
    ax[2].set(ylabel="cloud top (km)", xlabel="local time (h)", ylim=(0, 16))
    ax[2].plot(*KR06_TOP, "o", color=rust, ms=8)
    ax[1].legend(frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.78))
    end = START + max(q["t"][-1] for q in runs.values())
    stages = [s for s in STAGES if s[0] < end]
    ax[1].set_ylim(0, 1.35 * ax[1].get_ylim()[1])                # room for the names of the stages
    for a in ax:
        for h, _ in stages:
            a.axvline(h, ymax=0.8 if a is not ax[2] else 1, color=rust, lw=0.9, ls=":")
    for h, what in stages:
        ax[1].text(h, 0.82, what, color=rust, ha="center", fontsize=8, transform=ax[1].get_xaxis_transform())
    ax[2].set_xlim(START, end)
    fig.savefig(path, dpi=150)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--figure")
    p.add_argument("runs", nargs="+", metavar="name=run_dir")
    a = p.parse_args()
    data = {}
    for item in a.runs:
        name, _, where = item.partition("=")
        data[name] = read(where)
        table(name, data[name])
    if a.figure:
        figure(a.figure, data)
