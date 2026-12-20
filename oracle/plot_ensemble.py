"""plot_ensemble.py <bomex|rico> ENSEMBLE.nc OUT.png [NAME=Label ...]: figure of a seed ensemble written by ensemble_stats.py.
NAME: a run stored there with --check NAME=DIR, drawn over the ensemble. Rows: mean profiles; each run minus the ensemble mean; time series."""
import sys, numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
case, src, out = sys.argv[1:4]; runs = [a.split("=") for a in sys.argv[4:]]
f = nc.Dataset(src); f.set_auto_mask(False); n = len(f["member"]); hrs = f["time"][:] / 3600
INK, MUTE, GRID, BLUE, NAVY, RUN = "#191919", "#666666", "#e4e4e4", "#257de0", "#0e3d7e", ["#f47230", "#00b894"]
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#bdbdbd", "axes.labelcolor": INK, "xtick.color": MUTE, "ytick.color": MUTE, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": .8, "axes.axisbelow": True, "lines.solid_capstyle": "round"})
P = [("thl", "θl (K)"), ("qt", "Total water (g/kg)"), ("u", "u wind (m/s)"), ("v", "v wind (m/s)"), ("cldfrac", "Cloud fraction (%)"), ("tke_tot", "Total TKE (m²/s²)")]
S = [("cldcover", "Cloud cover (%)"), ("lwp", "Liquid water path (g/m²)")] + ([("rwp", "Rain water path (g/m²)"), ("rain_rate", "Surface rain, 10-min mean (mm/day)")] if case == "rico" else [])
top = dict(bomex=2500, rico=3500)[case]; win = dict(bomex="hours 3-6", rico="hours 20-24")[case]; w0 = dict(bomex=3, rico=20)[case]
fig = plt.figure(figsize=(14, 10.4), facecolor="white"); gs = fig.add_gridspec(3, 12, hspace=.42, wspace=1.1, left=.055, right=.985, top=.885, bottom=.055)
for c, (k, lab) in enumerate(P):
    s = 100 if k == "cldfrac" else 1; z = f[f[k + "_mean"].dimensions[0]][:]; m = z <= top; z = z[m] / 1e3; M = f[k][:][:, m] * s; mu = M.mean(0); sd = M.std(0, ddof=1)
    for r in (0, 1):
        ax = fig.add_subplot(gs[r, 2 * c:2 * c + 2]); o = mu * r
        if r: ax.plot((M - o).T, z, color=BLUE, lw=.6, alpha=.35 if n < 20 else .2)
        else: ax.fill_betweenx(z, M.min(0), M.max(0), color=BLUE, alpha=.22, lw=0)
        if r: ax.plot(-2 * sd, z, color=NAVY, lw=1.6); ax.plot(2 * sd, z, color=NAVY, lw=1.6)
        else: ax.plot(mu, z, color=BLUE, lw=2)
        for i, (q, _) in enumerate(runs): ax.plot(f[f"{k}_{q}"][:][m] * s - o, z, color=RUN[i], lw=1.8)
        ax.set_ylim(0, top / 1e3); ax.set_xlabel(lab if r == 0 else lab + " − mean"); ax.locator_params(axis="x", nbins=4)
        if c == 0: ax.set_ylabel("Height (km)")
        else: ax.tick_params(labelleft=False)
        if c == 0: ax.set_title(["Profiles, " + win, "Departure from the ensemble mean, " + win][r], loc="left", fontsize=10, color=INK, fontweight="bold")
for c, (k, lab) in enumerate(S):
    W = 12 // len(S); ax = fig.add_subplot(gs[2, W * c:W * (c + 1)]); s = 100 if k == "cldcover" else 1; M = f[k + "_t"][:] * s
    ax.axvspan(w0, hrs[-1], color="#f3f3f3", lw=0, zorder=0); ax.fill_between(hrs, M.min(0), M.max(0), color=BLUE, alpha=.22, lw=0); ax.plot(hrs, M.mean(0), color=BLUE, lw=2)
    for i, (q, _) in enumerate(runs): ax.plot(hrs, f[f"{k}_t_{q}"][:] * s, color=RUN[i], lw=1.1 if case == "rico" else 1.4)
    ax.set_xlim(0, hrs[-1]); ax.set_ylim(0); ax.set_xlabel("Time (h)"); ax.set_title(lab, loc="left", fontsize=10, color=INK, fontweight="bold")
    ax.set_xticks(range(0, int(round(hrs[-1])) + 1, 1 if case == "bomex" else 4))
H = [plt.Line2D([], [], color=BLUE, lw=2), plt.Rectangle((0, 0), 1, 1, color=BLUE, alpha=.22), plt.Line2D([], [], color=BLUE, lw=.8, alpha=.6), plt.Line2D([], [], color=NAVY, lw=1.6)] + [plt.Line2D([], [], color=RUN[i], lw=2) for i in range(len(runs))]
L = [f"Ensemble mean", f"Lowest to highest of {n} members", "One member (middle row)", "± 2 standard deviations (middle row)"] + [l for _, l in runs]
fig.legend(H, L, loc="upper left", bbox_to_anchor=(.045, .955), ncol=len(L), frameon=False, labelcolor=INK)
fig.text(.055, .965, f"{case.upper()}: {n} Fortran runs that differ only in the random initial perturbation", fontsize=14, fontweight="bold", color=INK); fig.savefig(out, dpi=110)
