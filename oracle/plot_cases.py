"""plot_cases.py BOMEX.nc RICO.nc OUT.png: cm1k against the Fortran run with the same random numbers and the Fortran seed ensemble.
The files come from ensemble_stats.py with --check stock=FORTRAN_RUN gpu_sp=CM1K_RUN. Needs numpy, netCDF4, matplotlib."""
import sys, numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, MUTE, GRID, BAND, F90, CPP = "#191919", "#666666", "#e4e4e4", "#b8b8b8", "#84b9f3", "#f47230"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#bdbdbd", "axes.labelcolor": INK, "xtick.color": MUTE, "ytick.color": MUTE, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .8, "axes.axisbelow": True})
PROF = [("qt", "Total water (g/kg)", 1), ("u", "u wind (m/s)", 1), ("cldfrac", "Cloud fraction (%)", 100), ("tke_tot", "Total TKE (m²/s²)", 1)]
fig, axs = plt.subplots(2, 6, figsize=(15, 7.4), gridspec_kw=dict(width_ratios=[1, 1, 1, 1, 1.35, 1.35], hspace=.42, wspace=.3, left=.045, right=.99, top=.84, bottom=.07))
for row, (src, top, win, w0, last) in enumerate(((sys.argv[1], 2500, "hours 3-6", 3, ("lwp", "Liquid water path (g/m²)")), (sys.argv[2], 3500, "hours 20-24", 20, ("rain_rate", "Surface rain (mm/day)")))):
    f = nc.Dataset(src); f.set_auto_mask(False); n = len(f["member"]); name = ["BOMEX", "RICO"][row]
    for c, (k, lab, s) in enumerate(PROF):
        ax = axs[row, c]; z = f[f[k + "_mean"].dimensions[0]][:]; m = z <= top; zz = z[m] / 1e3; M = f[k][:][:, m] * s
        ax.fill_betweenx(zz, M.min(0), M.max(0), color=BAND, alpha=.6, lw=0)
        ax.plot(f[k + "_stock"][:][m] * s, zz, color=F90, lw=4.5); ax.plot(f[k + "_gpu_sp"][:][m] * s, zz, color=CPP, lw=1.4)
        ax.set_ylim(0, top / 1e3); ax.set_xlabel(lab); ax.locator_params(axis="x", nbins=4)
        if c == 0: ax.set_ylabel("Height (km)"); ax.set_title(f"{name}: profiles, {win}", loc="left", fontsize=10, color=INK, fontweight="bold")
        else: ax.tick_params(labelleft=False)
    t = f["time"][:] / 3600
    for c, (k, lab) in enumerate((("cldcover", "Cloud cover (%)"), last)):
        ax = axs[row, 4 + c]; s = 100 if k == "cldcover" else 1; M = f[k + "_t"][:] * s
        ax.axvspan(w0, t[-1], color="#f3f3f3", lw=0, zorder=0); ax.fill_between(t, M.min(0), M.max(0), color=BAND, alpha=.6, lw=0)
        ax.plot(t, f[k + "_t_stock"][:] * s, color=F90, lw=3.2 if row == 0 else 2.2); ax.plot(t, f[k + "_t_gpu_sp"][:] * s, color=CPP, lw=.9 if row == 0 else .6)
        ax.set_xlim(0, t[-1]); ax.set_ylim(0); ax.set_xlabel("Time (h)"); ax.set_title(lab, loc="left", fontsize=10, color=INK, fontweight="bold"); ax.set_xticks(range(0, round(t[-1]) + 1, 1 if row == 0 else 4))
    NB = n if row == 0 else NB; NR = n
fig.text(.045, .955, "cm1k on one A100 reproduces the Fortran over the full BOMEX and RICO runs", fontsize=14, fontweight="bold", color=INK)
H = [plt.Line2D([], [], color=CPP, lw=1.4), plt.Line2D([], [], color=F90, lw=4.5), plt.Rectangle((0, 0), 1, 1, color=BAND, alpha=.6)]
fig.legend(H, ["cm1k, A100, single precision", "Fortran, same random numbers (thick line underneath)", f"Fortran with other random numbers: lowest to highest of {NB} (BOMEX) and {NR} (RICO) runs"], loc="upper left", bbox_to_anchor=(.038, .945), ncol=3, frameon=False, labelcolor=INK)
fig.savefig(sys.argv[3], dpi=110)
