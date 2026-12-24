#!/usr/bin/env python3
"""GATE runs beside Khairoutdinov et al. (2009): time series with their Fig. 3, cloud water in time and height as in their Fig. 10, means of hours 12 to 24.

  gate_plot.py OUT_DIR LABEL=RUN/out[:STATS.npz] ...      (coarsest first; STATS.npz from gate_stats.py)
"""
import pathlib
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
PAPER, INK, SOFT = "#fbf6ea", "#1f2430", "#6b675c"
RAMPS = {1: ["#3f6fa8"], 2: ["#7a9cc6", "#12305c"], 3: ["#7a9cc6", "#3f6fa8", "#12305c"], 4: ["#7a9cc6", "#5283bb", "#2f5a91", "#12305c"]}
plt.rcParams.update({"figure.facecolor": PAPER, "axes.facecolor": PAPER, "savefig.facecolor": PAPER, "font.family": "serif", "font.size": 9,
                     "axes.edgecolor": SOFT, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6, "legend.frameon": False})


class Run:
    def __init__(self, spec):
        self.label, where = spec.split("=", 1)
        where, _, stats = where.partition(":")
        self.d = netCDF4.Dataset(pathlib.Path(where)/"cm1out_diag.nc")
        self.t = self("time")/3600.0
        self.z = self("zh")*(1.0 if self("zh").max() < 100 else 1.0e-3)
        self.stats = np.load(stats) if stats else None

    def __call__(self, k):
        x = np.asarray(self.d[k][:], dtype=float)
        return x.reshape(x.shape[:2]) if x.ndim == 4 else x.reshape(-1)

    def late(self, k):
        return self(k)[self.t >= 12.0].mean(0)


def series(runs, out):
    ref = np.genfromtxt(HERE/"khairoutdinov2009_fig3.txt", names=("t", "LHF", "CAPE", "CLD", "SHF", "CIN", "PREC"))
    panels = [("Rain at the surface (mm/day)", "PREC", "prate", 86400.0), ("CAPE (J/kg)", "CAPE", "cape", 1.0), ("Latent heat flux (W/m²)", "LHF", "lhf", 1.0),
              ("Sensible heat flux (W/m²)", "SHF", "shf", 1.0), ("Cloud cover (%)", "CLD", None, 100.0), ("Precipitable water (mm)", None, "pwat", 1.0)]
    fig, axes = plt.subplots(2, 3, figsize=(10, 5.6), sharex=True, constrained_layout=True)
    for ax, (title, r, k, f) in zip(axes.flat, panels):
        if r:
            ok = np.isfinite(ref[r])
            ax.plot(ref["t"][ok], ref[r][ok], color=INK, lw=1.4, ls=(0, (4, 2)), label="SAM, 100 m (2009)")
        for c, run in zip(RAMPS[len(runs)], runs):
            if k:
                ax.plot(run.t, run(k)*f, color=c, lw=1.6, label="cm1k, " + run.label)
            elif run.stats is not None:
                ax.plot(run.stats["time"], run.stats["cover_fixed"]*f, color=c, lw=1.6)
        ax.set_title(title, loc="left", fontsize=9.5)
        ax.set_xlim(0, 24), ax.set_xticks(range(0, 25, 6)), ax.set_ylim(bottom=0 if k != "pwat" and k != "cape" else None)
    for ax in axes[1]:
        ax.set_xlabel("hours")
    axes[0, 0].legend(fontsize=8)
    fig.savefig(out/"gate_series.png", dpi=170), plt.close(fig)


def curtain(runs, out):
    fig, axes = plt.subplots(len(runs), 1, figsize=(8, 1.9*len(runs) + 0.6), sharex=True, squeeze=False, constrained_layout=True)
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("ink", [PAPER, "#a9c0dc", "#5283bb", "#24487a", "#0c1f3f"])
    for ax, run in zip(axes[:, 0], runs):
        m = ax.pcolormesh(run.t, run.z, (run("qc") + run("qi")).T*1.0e3, cmap=cmap, vmin=0, vmax=0.04, shading="nearest", rasterized=True)
        ax.set_ylim(0, 20), ax.set_ylabel("km"), ax.set_title(run.label, loc="left", fontsize=9.5)
    axes[-1, 0].set_xlabel("hours")
    fig.colorbar(m, ax=axes[:, 0].tolist(), extend="max", label="cloud water and ice (g/kg)", shrink=0.8)
    fig.savefig(out/"gate_curtain.png", dpi=170), plt.close(fig)


def profiles(runs, out):
    fig, axes = plt.subplots(1, 5, figsize=(11, 4.2), sharey=True, constrained_layout=True)
    for c, run in zip(RAMPS[len(runs)], runs):
        line = lambda ax, x: ax.plot(x, run.z, color=c, lw=1.6, label=run.label)
        line(axes[0], (run.late("qc") + run.late("qi"))*1.0e6)
        line(axes[1], run.late("rh")*100.0)
        if run.stats is not None:
            s = run.stats
            late = s["time"] >= 12.0
            line(axes[2], s["cf_sam"][late].mean(0)*100.0)
            for ax, k in ((axes[3], "up_w_sam"), (axes[4], "up_dqt_sam")):
                n, x = s["up_frac_sam"][late], s[k][late]
                w = np.where(np.isfinite(x), n, 0.0)
                line(ax, np.where(w.sum(0) > 1.0e-5, (w*np.nan_to_num(x)).sum(0)/np.maximum(w.sum(0), 1e-30), np.nan)*(1.0 if k == "up_w_sam" else 1.0e3))
    for ax, t in zip(axes, ("cloud water and ice (mg/kg)", "relative humidity (%)", "cloud fraction (%)", "w in updraft cores (m/s)", "extra water in the cores (g/kg)")):
        ax.set_xlabel(t), ax.set_ylim(0, 21)
    axes[0].set_ylabel("km"), axes[0].legend(fontsize=8)
    fig.savefig(out/"gate_profiles.png", dpi=170), plt.close(fig)


def main():
    if len(sys.argv) < 3 or sys.argv[1] in ("-h", "--help"):
        raise SystemExit(__doc__)
    out, runs = pathlib.Path(sys.argv[1]), [Run(s) for s in sys.argv[2:]]
    out.mkdir(parents=True, exist_ok=True)
    series(runs, out), curtain(runs, out), profiles(runs, out)
    print("means of hours 12 to 24\nrun           rain  LHF  SHF  CAPE  cover(1e-5)")
    for r in runs:
        cover = r.stats["cover_fixed"][r.stats["time"] >= 12].mean()*100 if r.stats is not None else np.nan
        print("%-12s %5.1f %5.1f %4.1f %5.0f %5.1f" % (r.label, r.late("prate")*86400, r.late("lhf"), r.late("shf"), r.late("cape"), cover))


if __name__ == "__main__":
    main()
