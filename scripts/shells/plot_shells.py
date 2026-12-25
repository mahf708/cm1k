#!/usr/bin/env python3
"""Figures of the report on subsiding shells.

  plot_shells.py CURVES.json OUT_DIR [UPDRAFTS.npz ...]     (curves.py; updrafts.py, named updrafts_SEASON_GRID_TIME.npz)

shells_curves.png       energy along the descent, our runs and the paper's (paper_curves.json)
shells_difference.png   dry minus wet at the time of the most kinetic energy, by term, grid and paper
shells_updraft.png      the air around strong deep updrafts, mean over all updrafts of the files
"""
import json
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import t as student

from compare import difference

COLOUR = {"dry": "#c8553d", "wet": "#1f3a5f"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})


def runs(data, season, grid):
    """the runs of a season and grid with the full mean buoyancy, in order"""
    names = sorted(n for n in data["runs"] if re.fullmatch(f"{season}_{grid}_m\\d+", n))
    return [data["runs"][n] for n in names]


def stack(rr, mask, kind, term):
    return np.array([r[f"{mask}_{kind}"][term] for r in rr])


def curves(data, paper, out):
    x, xp = np.array(data["descent"]), np.array(paper["descent"])
    n = len(runs(data, "dry", "100m")), len(runs(data, "wet", "100m"))
    fig, ax = plt.subplots(2, 3, figsize=(10, 6), sharex=True, sharey=True)
    for r, kind in enumerate(("deep", "congestus")):
        for c, (term, name) in enumerate((("ke_beff", "Effective buoyancy"), ("ke_vn", "Dynamic pressure"), ("ke", "Kinetic energy"))):
            a = ax[r, c]
            a.axhline(0, color="#999999", lw=.7)
            for s in ("dry", "wet"):
                v = stack(runs(data, s, "100m"), "authors", kind, term)
                m = v.mean(0)
                if len(v) > 1:
                    e = student.ppf(.975, len(v)-1)*v.std(0, ddof=1)/np.sqrt(len(v))
                    a.fill_between(x, m-e, m+e, color=COLOUR[s], alpha=.2, lw=0)
                a.plot(x, m, color=COLOUR[s], lw=2, label=f"{s} season, cm1k")
                a.plot(xp, paper["curves"][f"{s}_{kind}_{term[3:] if term != 'ke' else 'ke'}"], color=COLOUR[s], lw=1.2, ls=(0, (4, 2)), label=f"{s} season, paper")
            a.set_title(f"({'abcdef'[3*r+c]}) {name}, {'deep' if kind == 'deep' else 'congestus'}", loc="left", fontsize=9.5)
        ax[r, 0].set_ylabel("Energy gained (m²/s²)")
    for a in ax[1]:
        a.set_xlabel("Fraction of the descent")
    ax[0, 0].legend(frameon=False, fontsize=8, loc="upper left")
    ax[0, 0].set_xlim(0, 1)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "shells_curves.png"), dpi=170)
    print(f"curves: {n[0]} dry and {n[1]} wet runs at 100 m")


def at_peak(data, grid, mask, kind, term):
    """values at the most kinetic energy of the season's mean, per season"""
    v = {}
    for s in ("dry", "wet"):
        rr = runs(data, s, grid)
        v[s] = stack(rr, mask, kind, term)[:, stack(rr, mask, kind, "ke").mean(0).argmax()]
    return v


def differences(data, paper, out):
    terms = (("ke_b", "Buoyancy"), ("ke_vb", "Its pressure"), ("ke_beff", "Effective\nbuoyancy"), ("ke_vn", "Dynamic\npressure"))
    fine = bool(runs(data, "dry", "50m") and runs(data, "wet", "50m"))
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8), sharey=True)
    for a, kind in zip(ax, ("deep", "congestus")):
        a.axhline(0, color="#999999", lw=.7)
        for i, (term, _) in enumerate(terms):
            for grid, mask, d, mark, col, name in (("100m", "authors", -.24, "o", "#1f3a5f", "100 m, two cells"), ("100m", "m200", -.08, "s", "#1f3a5f", "100 m, 200 m wide"),
                                                   ("50m", "m200", .08, "s", "#c8553d", "50 m, 200 m wide (one pair)")):
                if grid == "50m" and not fine:
                    continue
                v = at_peak(data, grid, mask, kind, term)
                m, e = difference(v["dry"], v["wet"])
                if grid == "50m" and len(v["dry"]) == 1:       # one pair: the 95% range of single pairs at 100 m
                    c = at_peak(data, "100m", mask, kind, term)
                    e = student.ppf(.975, len(c["dry"])-1)*np.sqrt(c["dry"].var(ddof=1)+c["wet"].var(ddof=1))
                a.errorbar(i+d, m, None if np.isnan(e) else e, fmt=mark, color=col, ms=6, lw=1.4, capsize=3, mfc=col if mask == "authors" or grid == "50m" else "white", label=name if i == 0 else None)
            key = term[3:]
            if f"dry_{kind}_{key}" in paper["curves"]:
                p = {s: paper["curves"][f"{s}_{kind}_{key}"][int(np.argmax(paper["curves"][f"{s}_{kind}_ke"]))] for s in ("dry", "wet")}
                a.plot(i+.26, p["dry"]-p["wet"], "D", color="#777777", ms=6, label="paper (one run)" if i == 2 else None)
        a.set_xticks(range(len(terms)), [n for _, n in terms])
        a.set_title(f"({'ab'[kind == 'congestus']}) {kind.capitalize()} shells", loc="left", fontsize=9.5)
    ax[0].set_ylabel("Dry minus wet (m²/s²)")
    ax[0].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "shells_difference.png"), dpi=170)


def updrafts(files, out):
    sets = {}
    for f in files:
        season, grid = re.fullmatch(r"updrafts_(wet|dry)_(\w+?)_(\d+)\.npz", os.path.basename(f)).groups()[:2]
        sets.setdefault((season, grid), []).append(np.load(f))
    rows = [k for k in (("wet", "100m"), ("dry", "100m")) if k in sets]
    fig, ax = plt.subplots(len(rows), 4, figsize=(12, 3.3*len(rows)), sharex=True, sharey=True, squeeze=False)
    panels = (("w", "Vertical velocity (m/s)", 3., "RdBu_r"), ("pd", "Dynamic pressure (Pa)", 15., "PuOr_r"),
              ("ad", "Its push (m/s²)", .03, "RdBu_r"), ("be", "Effective buoyancy (m/s²)", .03, "RdBu_r"))
    for r, key in enumerate(rows):
        d = sets[key]
        n = np.array([q["n"] for q in d])
        total = n.sum(0)
        mean = {f: np.where(total >= 20, np.nansum(np.array([q["mean_"+f] for q in d])*n, 0)/np.maximum(total, 1), np.nan) for f in ("w", "pd", "ad", "be")}
        x, h = d[0]["distance"]/1000, d[0]["h"]/1000
        for c, (f, name, top, cmap) in enumerate(panels):
            a = ax[r, c]
            im = a.pcolormesh(x, h, mean[f], cmap=cmap, vmin=-top, vmax=top, shading="nearest", rasterized=True)
            a.axvline(.5*(x[1]-x[0]), color="k", lw=1)
            a.contour(x, h, mean["w"], [-.5], colors="#222222", linewidths=1, linestyles="--")
            a.set_title(f"({'abcdefgh'[4*r+c]}) {name}", loc="left", fontsize=9.5)
            fig.colorbar(im, ax=a, shrink=.85, extend="both")
        count = sum(len(q["updrafts"]) for q in d)
        ax[r, 0].set_ylabel(f"{key[0].capitalize()} season, {count} updrafts\nHeight from the fastest air (km)")
        print(f"updrafts {key}: {count}")
    for a in ax[-1]:
        a.set_xlabel("Distance from the cloud edge (km)")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "shells_updraft.png"), dpi=170)


def main():
    data = json.load(open(sys.argv[1]))
    paper = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "paper_curves.json")))
    curves(data, paper, sys.argv[2])
    differences(data, paper, sys.argv[2])
    if len(sys.argv) > 3:
        updrafts(sys.argv[3:], sys.argv[2])


if __name__ == "__main__":
    main()
