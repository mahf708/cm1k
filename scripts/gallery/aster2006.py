#!/usr/bin/env python3
"""cm1k cloud fields next to two ASTER cloud masks of trade-wind cumulus, at the same scale, and their cloud statistics.

aster2006.py <figure 4 png> <out prefix> --rico <run dir/out> --bomex <run dir/out> [<run dir/out> ...]

The masks are Figure 4 of Zhao and Di Girolamo (2006, GRL 33, L20802, https://misr.jpl.nasa.gov/media/documents/zhao2006.pdf):
(a) 22 Sep 2004, 14.45 N 53.80 W, and (b) 9 Dec 2004, 19.25 N 55.71 W, both 0.08 to 0.09 cloud fraction at 15 m, but one in
small scattered clouds and the other in a few big clusters. Take the image out of the PDF with  pdfimages -png -f 4 -l 4 zhao2006.pdf z
The figure is a reduced copy: one pixel of it is 140 m, if a row of the scene (427 pixels) is the 60 km of the ASTER swath, and
pixels are square. Cloud is white (above 170 of 255). The scene is cut to the largest upright rectangle inside it.
cm1k clouds: albedo of the cloud water path above 0.15, averaged to the same 140 m pixels. Statistics as in photos1969.py.
"""
import argparse, glob, os, sys
import numpy as np, netCDF4 as nc
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import photos1969 as ph

PX = 140.0
SCENES = {"a": ((3, 505), (53, 448), "ASTER, 22 Sep 2004, 14.5 N 53.8 W"), "b": ((531, 1027), (48, 452), "ASTER, 9 Dec 2004, 19.3 N 55.7 W")}


def masks(png):
    im = np.asarray(Image.open(png).convert("L")).astype(float)
    return {k: (im[r0:r1, c0:c1] > 170)[::-1] for k, ((r0, r1), (c0, c1), _) in SCENES.items()}


def runs(path, hours, side=1e9, blur=0.0):
    files = sorted(glob.glob(path + "/cm1out_0*.nc")); t = {f: float(nc.Dataset(f)["time"][0]) for f in files}
    pick = lambda s: min(t, key=lambda f: abs(t[f] - s))
    return [ph.model(pick(h * 3600), side, blur, PX)[0] for h in hours]


def tiles(m, n):
    return [m[i:i + n, j:j + n] for i in range(0, m.shape[0] - n + 1, n) for j in range(0, m.shape[1] - n + 1, n)]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("png"); p.add_argument("out")
    p.add_argument("--rico", required=True); p.add_argument("--bomex", nargs="+", required=True)
    p.add_argument("--threshold", type=float, default=0.15)
    o = p.parse_args()
    A = masks(o.png)
    rico = [a > o.threshold for a in runs(o.rico, np.arange(24, 36.1, 1.0))]
    bomex = {b: [a > o.threshold for a in runs(b, np.arange(3, 6.01, 0.25))] for b in o.bomex}
    n = int(round(12500 / PX))
    S = {"ASTER (a)": ph.pooled([ph.stats(A["a"], PX)]), "ASTER (b)": ph.pooled([ph.stats(A["b"], PX)]),
         "cm1k RICO, 51 km": ph.pooled([ph.stats(m, PX) for m in rico])}
    T = {"ASTER (a)": ph.pooled([ph.stats(t, PX) for t in tiles(A["a"], n)]), "ASTER (b)": ph.pooled([ph.stats(t, PX) for t in tiles(A["b"], n)]),
         "cm1k RICO, 51 km": ph.pooled([ph.stats(t, PX) for m in rico for t in tiles(m, n)])}
    for b, ms in bomex.items():
        L = ms[0].shape[0] * PX / 1000
        T[f"cm1k BOMEX, {L:.1f} km"] = ph.pooled([ph.stats(t, PX) for m in ms for t in tiles(m, n)])
        if L > 20: S[f"cm1k BOMEX, {L:.1f} km"] = ph.pooled([ph.stats(m, PX) for m in ms])
    for name, d in (("whole scenes", S), ("12.5 km squares", T)):
        print(name)
        for k, s in d.items():
            print(f"  {k:22s} cover {s['cover']:.3f}, {s['density']:5.1f} clouds per 100 km2, median D {np.median(s['D']):4.0f} m, D90 {np.percentile(s['D'], 90):5.0f} m, "
                  f"clear sea > 1 km from cloud {100 * (s['gaps'] > 1000).mean():4.1f}%, > 2 km {100 * (s['gaps'] > 2000).mean():4.1f}%, Iorg {s['iorg']:.2f}")

    ink = "#26303c"; paper = "#faf6ec"; navy = "#1a3550"; sienna = "#b96648"; dust = "#7999aa"; gold = "#c79a4a"
    colors = {"ASTER (a)": sienna, "ASTER (b)": gold, "cm1k RICO, 51 km": navy}
    plt.rcParams.update({"font.family": "STIXGeneral", "font.size": 12, "mathtext.fontset": "stix", "axes.edgecolor": ink,
                         "text.color": ink, "axes.labelcolor": ink, "xtick.color": ink, "ytick.color": ink,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(15, 10.5), facecolor=paper)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1], hspace=0.25, wspace=0.28, left=0.05, right=0.98, top=0.86, bottom=0.07)
    cm = matplotlib.colors.ListedColormap(["#1a3550", "#f5efdf"])
    bm = list(bomex.values())[0][4]; Lb = bm.shape[0] * PX / 1000
    for j, (key, img, title) in enumerate((("ASTER (a)", A["a"], SCENES["a"][2]), ("ASTER (b)", A["b"], SCENES["b"][2]),
                                          ("cm1k RICO, 51 km", rico[6], "cm1k RICO, hour 30, 100 m grid"))):
        ax = fig.add_subplot(gs[0, j]); h, w = img.shape; ax.set_facecolor(paper)
        ax.imshow(img, cmap=cm, origin="lower", extent=[0, w * PX / 1000, 0, h * PX / 1000], interpolation="nearest")
        if j == 2:
            ax.imshow(bm, cmap=cm, origin="lower", extent=[w * PX / 1000 - Lb - 1, w * PX / 1000 - 1, 1, 1 + Lb], interpolation="nearest", zorder=3)
            ax.add_patch(plt.Rectangle((w * PX / 1000 - Lb - 1, 1), Lb, Lb, fill=False, ec=gold, lw=1.5, zorder=4))
            ax.text(w * PX / 1000 - Lb / 2 - 1, 2.0 + Lb, "cm1k BOMEX, hour 4,\nwhole domain", color=gold, ha="center", va="bottom", fontsize=10.5, zorder=4,
                    bbox=dict(fc="#1a3550", ec="none", pad=1.5))
        ax.set_xlim(0, 56); ax.set_ylim(0, 71); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
        s = S[key]; ax.set_title(f"{title}\ncloud cover {100 * s['cover']:.0f}%, Iorg {s['iorg']:.2f}", fontsize=12)
        ax.plot([1, 11], [-1.5, -1.5], color=ink, lw=2.5, solid_capstyle="butt", clip_on=False); ax.text(6, -2.2, "10 km", ha="center", va="top", fontsize=10.5)
    fig.text(0.05, 0.965, "Trade-wind cumulus, cloud masks from space at 140 m, and cm1k at the same scale", fontsize=14, style="italic")
    fig.text(0.05, 0.945, "ASTER masks: Zhao and Di Girolamo (2006), Figure 4, two scenes with the same cloud fraction (0.09, 0.08 at 15 m) "
             "but different patterns. cm1k: cloud albedo above 0.15, averaged to 140 m.", fontsize=10, color="#6d6a62")
    bins = np.geomspace(250, 20000, 40)
    ax = fig.add_subplot(gs[1, 0])
    for k, s in S.items():
        ax.loglog(bins, [(s["D"] >= b).sum() / s["area"] * 1e8 for b in bins], color=colors.get(k, dust), lw=2, label=k)
    ax.set(xlabel="cloud size, equivalent diameter (m)", ylabel="clouds larger, per 100 km²", ylim=(0.01, None), title="whole scenes")
    ax.legend(frameon=False, fontsize=10.5)
    ax = fig.add_subplot(gs[1, 1]); gb = np.linspace(0, 8000, 161)
    for k, s in S.items():
        ax.plot(gb / 1000, [100 * (s["gaps"] > b).mean() for b in gb], color=colors.get(k, dust), lw=2, label=k)
    ax.set(xlabel="distance to the nearest cloud (km)", ylabel="clear sea farther than that (%)", ylim=(0, 100), xlim=(0, 8), title="whole scenes")
    ax = fig.add_subplot(gs[1, 2]); ax.axis("off")
    keys = list(T)
    ax.text(0, 1.0, "in squares of 12.5 km (the BOMEX domain)", transform=ax.transAxes, fontsize=11.5, va="top", style="italic")
    rows = [("", "cover", "clouds", "Iorg", "far clear")] + [
        (k.replace("cm1k ", ""), f"{100 * T[k]['cover']:.0f}%", f"{T[k]['density']:.0f}", f"{T[k]['iorg']:.2f}", f"{100 * (T[k]['gaps'] > 1000).mean():.0f}%") for k in keys]
    for i, r in enumerate(rows):
        y = 0.88 - i * 0.1
        for x, s in zip((0.0, 0.4, 0.55, 0.7, 0.85), r):
            ax.text(x, y, s, transform=ax.transAxes, fontsize=11, va="top", color=colors.get(keys[i - 1], dust) if i and x == 0 else ink)
    ax.text(0.0, 0.88 - len(rows) * 0.1 - 0.02, "clouds: per 100 km². far clear: share of the clear sea\nmore than 1 km from any cloud. "
            "Iorg above 0.5: clustered;\n0.5: random; below: regular.\nScale of the ASTER figure (140 m per pixel) known to about 10%.",
            transform=ax.transAxes, fontsize=9.5, color="#6d6a62", va="top")
    fig.savefig(o.out + ".png", dpi=150, facecolor=paper)


if __name__ == "__main__":
    main()
