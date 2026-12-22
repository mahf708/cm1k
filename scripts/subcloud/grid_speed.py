#!/usr/bin/env python3
"""BOMEX against the speed of the grid: liquid water, and what the advection scheme removes along the wind.

grid_speed.py <output prefix> <run dir> [<run dir> ...] [--t0 HOURS] [--t1 HOURS]

Each run dir holds two files of the Fortran CM1: cm1out.nc (3-D fields, here every hour) and cm1out_diag.nc (domain
diagnostics and profiles, here every 60 s). Runs with the same umove are members of one group.
Writes <prefix>.json (numbers per run) and <prefix>.png (figure). Needs numpy, netCDF4, matplotlib.

Definitions (means over t0 < t <= t1, default hours 3 to 6; the wind blows along x)
  wind through the grid   mean of the model's u, which is relative to the grid, between 500 and 2000 m.
  liquid water path       'lwp' of the diagnostics file; cloud cover is 'qcfrac_col'.
  variance ratio          1-D power spectra of w along x and along y, at every level between 600 and 1600 m and every 3-D
                          output from t0 to t1, averaged. The ratio is the spectral density along x over that along y, summed over
                          wavelengths of 265 to 377 m (wavenumbers 17 to 24 of a 6.4 km domain). 1 means no preferred direction.
  share of the scheme     the resolved-TKE budget has two sinks: the implicit diffusion of the advection scheme
                          ('tkeb_res_idiff') and the subgrid model ('tkeb_res_sgs'). The share is idiff / (idiff + sgs), both
                          averaged between 500 and 2000 m.
"""
import argparse
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4
import numpy as np

FILL = -999999.9
STYLES = [("#C4500A", "-", "o"), ("#5E9FD0", ":", "^"), ("#0B62A4", "--", "s"), ("#7A3E9D", "-.", "D"), ("#3B7D3B", "-", "v")]


def profile(d, name, m):
    x = np.ma.masked_invalid(np.ma.masked_values(np.squeeze(d[name][:]), FILL).astype("f8"))
    return np.ma.mean(x[m], axis=0).filled(np.nan)


def diagnostics(run, t0, t1):
    d = netCDF4.Dataset(os.path.join(run, "cm1out_diag.nc"))
    t = np.asarray(d["time"][:], dtype="f8")
    m = (t > t0) & (t <= t1)
    z = np.squeeze(d["zh"][:]).astype("f8")
    z = z * (1000.0 if z.max() < 100 else 1.0)
    series = lambda name: float(np.nanmean(np.squeeze(d[name][:]).astype("f8")[m]))
    cloud = (z > 500) & (z < 2000)
    idiff, sgs = (np.nanmean(profile(d, v, m)[cloud]) for v in ("tkeb_res_idiff", "tkeb_res_sgs"))
    out = {"umove": series("umove"), "lwp": 1e3 * series("lwp"), "cover": 100 * series("qcfrac_col"),
           "wind_through_grid": float(profile(d, "u", m)[cloud].mean()), "scheme_share": float(100 * idiff / (idiff + sgs)),
           "samples": int(m.sum()), "z": z.tolist(), "ql_in_cloud": (1e3 * profile(d, "ql_c", m)).tolist()}
    d.close()
    return out


def spectra(run, t0, t1, zlo=600.0, zhi=1600.0):
    d = netCDF4.Dataset(os.path.join(run, "cm1out.nc"))
    t = np.asarray(d["time"][:], dtype="f8")
    z = np.asarray(d["zh"][:], dtype="f8")
    z = z * (1000.0 if z.max() < 100 else 1.0)
    kk = np.where((z > zlo) & (z < zhi))[0]
    times = np.where((t >= t0 - 1) & (t <= t1 + 1))[0]
    ex = ey = 0.0
    for i in times:
        w = 0.5 * (np.asarray(d["w"][i, kk], dtype="f8") + np.asarray(d["w"][i, kk + 1], dtype="f8"))
        w -= w.mean(axis=(1, 2), keepdims=True)
        ex = ex + (np.abs(np.fft.rfft(w, axis=2)) ** 2).mean(axis=(0, 1))
        ey = ey + (np.abs(np.fft.rfft(w, axis=1)) ** 2).mean(axis=(0, 2))
    length = float(d["xh"][1] - d["xh"][0]) * d["xh"].size
    length = length * (1000.0 if length < 1000 else 1.0)
    d.close()
    return ex / len(times), ey / len(times), length, len(times)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("prefix")
    p.add_argument("runs", nargs="+")
    p.add_argument("--t0", type=float, default=3.0)
    p.add_argument("--t1", type=float, default=6.0)
    a = p.parse_args()
    res, spec = {}, {}
    for run in a.runs:
        name = os.path.basename(os.path.normpath(run))
        r = diagnostics(run, a.t0 * 3600, a.t1 * 3600)
        ex, ey, length, n = spectra(run, a.t0 * 3600, a.t1 * 3600)
        wl = length / np.arange(1, ex.size)
        band = np.where((wl >= 265) & (wl <= 377))[0] + 1
        r["variance_ratio"] = float(ex[band].sum() / ey[band].sum())
        r["snapshots"] = n
        res[name], spec[name] = r, (wl, ex[1:] / ey[1:])
    groups = {}
    for name, r in res.items():
        groups.setdefault(round(r["umove"], 1), []).append(name)
    order = sorted(groups, key=abs)
    print("umove  runs  wind through grid  liquid water path  cover  variance ratio  share of the scheme")
    for u in order:
        g = [res[n] for n in groups[u]]
        mean = lambda k: np.mean([r[k] for r in g])
        print("%6.1f %4d %12.1f m/s %12.2f g/m2 %7.1f %% %10.2f %14.0f %%   members: %s" % (
            u, len(g), mean("wind_through_grid"), mean("lwp"), mean("cover"), mean("variance_ratio"), mean("scheme_share"),
            ", ".join("%.2f" % r["lwp"] for r in g)))
    with open(a.prefix + ".json", "w") as f:
        json.dump(res, f, indent=1)

    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8,
                         "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                         "axes.titlelocation": "left", "axes.titlesize": 9, "savefig.dpi": 400, "savefig.bbox": "tight"})
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1, 1.1, 0.75], "wspace": 0.55})
    handles = []
    for u, (colour, dash, mark) in zip(order, STYLES):
        g = groups[u]
        label = "umove = %g m/s" % u + (" (fixed grid)" if u == 0 else "")
        a1.plot([res[n]["wind_through_grid"] for n in g], [res[n]["lwp"] for n in g], mark, color=colour, ms=5)
        wl = spec[g[0]][0]
        a2.plot(wl, np.mean([spec[n][1] for n in g], axis=0), color=colour, ls=dash, lw=1.4)
        z = np.array(res[g[0]]["z"]) / 1000.0
        a3.plot(np.nanmean([res[n]["ql_in_cloud"] for n in g], axis=0), z, color=colour, ls=dash, lw=1.4)
        handles.append(plt.Line2D([0], [0], color=colour, ls=dash, marker=mark, ms=4, lw=1.4, label=label))
    a1.axvline(0, color="#8A8A8A", lw=0.6)
    a1.margins(0.12)
    a1.set_xlabel("Wind through the grid (m s$^{-1}$)")
    a1.set_ylabel("Liquid water path (g m$^{-2}$)")
    a1.set_title("Most liquid water when\nthe grid follows the wind")
    a2.axhline(1, color="#8A8A8A", lw=0.6)
    a2.set_xscale("log")
    a2.set_xticks([200, 400, 800, 1600, 3200, 6400])
    a2.set_xticklabels(["200", "400", "800", "1.6k", "3.2k", "6.4k"])
    a2.minorticks_off()
    a2.set_ylim(0, None)
    a2.set_xlabel("Wavelength (m)")
    a2.set_ylabel("w variance, along / across wind")
    a2.set_title("Other grids smooth short\neddies along the wind")
    a3.set_ylim(0.5, 2.0)
    a3.set_xlim(0, None)
    a3.set_xlabel("Liquid water in clouds (g kg$^{-1}$)")
    a3.set_ylabel("Height (km)")
    a3.set_title("Clouds keep\nmore water")
    for ax, letter in zip((a1, a2, a3), "abc"):
        ax.text(-0.3, 1.2, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), bbox_to_anchor=(0.5, -0.17), handlelength=2.8)
    fig.savefig(a.prefix + ".png")


if __name__ == "__main__":
    main()
