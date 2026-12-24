#!/usr/bin/env python3
"""ASTEX runs against the six LES of de Roode et al. (2016), their tables 3 and 4 (mean and standard deviation of the models).

  compare.py RUN... [--csv hourly.csv] [--plot out.png]      RUN: directory with cm1out_diag.nc

lwp: cloud and rain water (g/m2); cover: columns with qc >= 1e-5 kg/kg; zi: mean height of the inversion (m); we: dzi/dt + D min(zi, 1600 m) (cm/s);
shf, lhf: surface fluxes (W/m2); rain: at the surface (mm/day). Hour means, named by the end of the hour. The paper leaves out the first two hours.
"""
import argparse, csv, pathlib
import numpy as np
from netCDF4 import Dataset

PERIODS = {"N1": (2, 6), "D2": (6, 21), "N2": (21, 30), "D3": (30, 40)}      # hours 3-6, 7-21, 22-30, 31-40 by their end
PAPER = {"lwp": [(210, 20), (130, 20), (80, 20), (30, 10)], "cover": [(1, 0), (.9994, .0004), (.996, .005), (.8, .2)],
         "zi": [(770, 20), (1060, 50), (1480, 50), (1770, 60)], "we": [(1.1, .2), (1.21, .08), (1.49, .04), (.71, .08)],
         "shf": [(7, 1), (14, 1), (5.6, .8), (2.1, .2)], "lhf": [(60, 10), (100, 10), (94, 7), (56, 6)]}
NAMES = ("lwp", "rwp", "cover", "zi", "we", "shf", "lhf", "rain")
COLORS = ("#1f3a5f", "#6f8fb3", "#c8553d", "#2a9d8f", "#b08900", "#7a5195")


def hourly(path):
    with Dataset(path/"cm1out_diag.nc") as d:
        g = lambda n: np.asarray(d[n][:], float).reshape(len(d["time"]), -1)[:, 0]
        t = g("mtime")/3600
        x = {"lwp": 1e3*g("lwp"), "rwp": 1e3*g("rwp"), "cover": g("qcfrac_col"), "zi": g("zi"), "shf": g("shf"), "lhf": g("lhf")}
        rain = 10*g("rain")                                          # cm to mm, since the start
    hours = np.arange(1, int(np.floor(t[-1] + 1e-3)) + 1)
    out = {n: np.array([y[(t > h - 1 + 1e-3) & (t < h + 1e-3)].mean() for h in hours]) for n, y in x.items()}
    at = lambda y, h: np.interp(h, t[1:], y[1:])                     # the first output is before the first step
    D = 5e-6 - 1e-7*(hours - .5)
    out["we"] = 100*((at(x["zi"], hours) - at(x["zi"], hours - 1.0))/3600 + D*np.minimum(out["zi"], 1600))
    out["rain"] = 24*(at(rain, hours) - at(rain, hours - 1.0))
    return hours, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", type=pathlib.Path); ap.add_argument("--csv"); ap.add_argument("--plot")
    a = ap.parse_args()
    if a.plot and len(a.runs) > len(COLORS): ap.error(f"--plot draws at most {len(COLORS)} runs")
    data = {r.name: hourly(r) for r in a.runs}
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.writer(f); w.writerow(("run", "hour") + NAMES)
            for r, (h, x) in data.items():
                for k in range(len(h)): w.writerow([r, h[k]] + [f"{x[n][k]:.5g}" for n in NAMES])
    for n in NAMES:
        print(f"\n{n:12s}" + "".join(f"{p:>16s}" for p in PERIODS))
        if n in PAPER: print(f"{'paper':12s}" + "".join(f"{m:>9g} +-{s:5g}" for m, s in PAPER[n]))
        for r, (h, x) in data.items():
            cells = [x[n][(h > b) & (h <= e)] if h[-1] >= e else [] for b, e in PERIODS.values()]
            print(f"{r:12s}" + "".join(f"{np.mean(c):16.4g}" if len(c) else f"{'-':>16s}" for c in cells))
    if a.plot:
        import matplotlib; matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        label = {"lwp": "Liquid water path (g/m²)", "cover": "Cloud cover", "zi": "Inversion height (m)", "lhf": "Latent heat flux (W/m²)", "rain": "Surface rain (mm/day)"}
        fig, ax = plt.subplots(len(label), 1, figsize=(8, 12), sharex=True)
        for p, n in zip(ax, label):
            for i, ((b, e), (m, s)) in enumerate(zip(PERIODS.values(), PAPER.get(n, ()))):
                p.fill_between([b, e], m - s, m + s, color="#8d8d8d", alpha=.35, lw=0, label="six LES, mean ± 1 s.d." if i == 0 else None); p.plot([b, e], [m, m], color="#555555", lw=1)
            for c, (r, (h, x)) in zip(COLORS, data.items()): p.plot(h - .5, x[n], color=c, lw=1.6, label=r)
            p.set_ylabel(label[n]); p.set_ylim(0); [p.spines[s].set_visible(False) for s in ("top", "right")]
        ax[0].legend(frameon=False, fontsize=8); ax[-1].set_xlabel("Hours from 13 June 1992, 00 UTC"); ax[-1].set_xlim(0, 40); ax[-1].set_xticks(range(0, 41, 4))
        fig.tight_layout(); fig.savefig(a.plot, dpi=160)


if __name__ == "__main__":
    main()
