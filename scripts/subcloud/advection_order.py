#!/usr/bin/env python3
"""BOMEX on a fixed and on a moving grid, for more than one order of the advection scheme.

advection_order.py <output prefix> --order <label> <run dir> [<run dir> ...] [--order <label> <run dir> ...] [--t0 H] [--t1 H]
                   [--xlabel TEXT]

Example: advection_order.py order --order "5th order" fix_m1 fix_m2 mov_m1 mov_m2 --order "9th order" fix9_m1 fix9_m2 mov9_m1 mov9_m2

Each run dir holds cm1out.nc and cm1out_diag.nc of the Fortran CM1 (see grid_speed.py, which this script imports and whose
definitions it uses). Within one order, runs with umove = 0 are the fixed grid and the others the moving grid.
With two orders the figure has the liquid water path and one panel of spectra per order; with more than two it has three
panels of points (liquid water path, cloud cover, variance ratio); --xlabel, written once under the panels, says what the labels are.
Writes <prefix>.json (numbers per run) and <prefix>.png (figure), and prints the table. Needs numpy, netCDF4, matplotlib.
"""
import argparse
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid_speed as gs

FRAMES = (("fixed", "#C4500A", "-", "o"), ("moving", "#0B62A4", "--", "s"))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("prefix")
    p.add_argument("--order", action="append", nargs="+", required=True, metavar=("LABEL", "RUN"))
    p.add_argument("--t0", type=float, default=3.0)
    p.add_argument("--t1", type=float, default=6.0)
    p.add_argument("--xlabel", default="")
    a = p.parse_args()
    t0, t1 = a.t0 * 3600, a.t1 * 3600
    res, ratio, wl = {}, {}, None
    for label, *runs in a.order:
        for run in runs:
            name = os.path.basename(os.path.normpath(run))
            r = gs.diagnostics(run, t0, t1)
            ex, ey, length, n = gs.spectra(run, t0, t1)
            wl = length / np.arange(1, ex.size)
            band = np.where((wl >= 265) & (wl <= 377))[0] + 1
            r.update(variance_ratio=float(ex[band].sum() / ey[band].sum()), snapshots=n, order=label,
                     frame="fixed" if abs(r["umove"]) < 0.05 else "moving")
            res[name], ratio[name] = r, ex[1:] / ey[1:]
    labels = [o[0] for o in a.order]
    members = lambda label, frame: [n for n, r in res.items() if r["order"] == label and r["frame"] == frame]
    print("order      grid    runs  liquid water path  cover  variance ratio  share of the scheme")
    for label in labels:
        for frame, *_ in FRAMES:
            g = [res[n] for n in members(label, frame)]
            mean = lambda k: np.mean([r[k] for r in g])
            print("%-10s %-7s %4d %10.2f g/m2 %9.1f %% %10.2f %14.0f %%   members: %s" % (
                label, frame, len(g), mean("lwp"), mean("cover"), mean("variance_ratio"), mean("scheme_share"),
                ", ".join("%.2f" % r["lwp"] for r in g)))
    with open(a.prefix + ".json", "w") as f:
        json.dump(res, f, indent=1)

    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8,
                         "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                         "axes.titlelocation": "left", "axes.titlesize": 9, "savefig.dpi": 400, "savefig.bbox": "tight"})
    n = len(labels)
    handles = [plt.Line2D([0], [0], color=colour, ls=dash, marker=mark, ms=4, lw=1.5, label=frame + " grid")
               for frame, colour, dash, mark in FRAMES]

    def points(ax, key):
        # every run as a point, the mean of each case as a short bar
        for i, label in enumerate(labels):
            for (frame, colour, dash, mark), dx in zip(FRAMES, (-0.13, 0.13)):
                y = [res[m][key] for m in members(label, frame)]
                ax.plot([i + dx] * len(y), y, mark, color=colour, ms=5, ls="none")
                ax.plot([i + dx - 0.09, i + dx + 0.09], [np.mean(y)] * 2, color=colour, lw=1.6)
        ax.set_xticks(range(n))
        ax.set_xticklabels(labels)
        ax.set_xlim(-0.5, n - 0.5)
        ax.margins(y=0.12)

    if n > 2:
        # more than two schemes: three panels of points, no spectra
        fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw={"wspace": 0.5})
        for ax, key, ylabel, title, letter in zip(
                axes, ("lwp", "cover", "variance_ratio"),
                ("Liquid water path (g m$^{-2}$)", "Cloud cover (%)", "w variance, along / across wind"),
                ("Liquid water path", "Cloud cover", "Eddies of 265 to 377 m"), "abc"):
            points(ax, key)
            ax.set_ylabel(ylabel)
            ax.set_title(title)
            ax.text(-0.25, 1.08, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
        axes[2].set_ylim(0, None)
        if a.xlabel:
            fig.supxlabel(a.xlabel, y=-0.07, fontsize=9)
        # here a point is one run and a bar a mean, so the legend says so (the spectra figure below uses lines instead)
        handles = [plt.Line2D([0], [0], color=colour, marker=mark, ms=5, ls="none", label=frame + " grid, one run")
                   for frame, colour, dash, mark in FRAMES]
        handles.append(plt.Line2D([0], [0], color="#6B6B6B", lw=1.6, label="mean of the runs of a case"))
        fig.legend(handles=handles, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.3 if a.xlabel else -0.15), handlelength=1.4)
        fig.savefig(a.prefix + ".png")
        return

    fig, axes = plt.subplots(1, n + 1, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [0.9] + [1] * n, "wspace": 0.42})
    a1 = axes[0]
    points(a1, "lwp")
    a1.set_ylabel("Liquid water path (g m$^{-2}$)")
    a1.set_title("Liquid water path:\neach run, and the mean")
    for ax, label in zip(axes[1:], labels):
        for frame, colour, dash, mark in FRAMES:
            ax.plot(wl, np.mean([ratio[m] for m in members(label, frame)], axis=0), color=colour, ls=dash, lw=1.5)
        ax.axhline(1, color="#8A8A8A", lw=0.6, zorder=0)
        ax.set_xscale("log")
        ax.set_xticks([200, 400, 800, 1600, 3200, 6400])
        ax.set_xticklabels(["200", "400", "800", "1.6k", "3.2k", "6.4k"])
        ax.minorticks_off()
        ax.set_ylim(0, 1.6)
        ax.set_xlabel("Wavelength (m)")
        ax.set_title(label + ": w variance,\nalong / across wind")
        if ax is not axes[1]:
            ax.set_yticklabels([])
    for ax, letter in zip(axes, "abcdefgh"):
        ax.text(-0.18, 1.2, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.legend(handles=handles, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.17), handlelength=2.8)
    fig.savefig(a.prefix + ".png")


if __name__ == "__main__":
    main()
