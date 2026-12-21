#!/usr/bin/env python3
"""cm1k BOMEX next to the B-57 cloud photographs of 22 June 1969, seen straight down at the same scale, and their cloud statistics.

photos1969.py <atlas page png> <bomex run dir/out> <output prefix> [--plates 21 22 23 24] [--hours 3 4 5 6]

The atlas is "BOMEX Period III High-Level Cloud Photography Atlas" (NOAA, 1971), https://repository.library.noaa.gov/view/noaa/26573.
Page 62 of its PDF holds the plates of the south leg of 22 June, 14:50 to 15:04 GMT, along 13.1 N between 56.3 and 54.5 W, taken
from 51,700 ft (15.8 km) with a panoramic camera: each plate scans 180 degrees across the track. Make the page image with
    pdftoppm -f 62 -l 62 -r 300 -png noaa_26573_DS1.pdf p
How a plate is put on the ground:
  - rows are the scan angle across the track, linear in angle; the nadir row is half way between the horizons, found as the ends
    of the dark bands at the two ends of the plate (the bottom band is thin, so the span between them is fixed at 622 rows);
  - the scale at nadir is 71 m per pixel at cloud level: consecutive plates, 61 s apart at 400 kt ground speed (the flight log),
    overlap by 177 pixels (cross-correlation of the nadir strips of plates 20 to 33, 175 to 182). Taking the 180 degrees of the
    scan between the dark bands instead gives 76 m per pixel, so the scale is known to about 7%;
  - ground position (x along, y across the track) -> scan angle atan(y / H) and column atan(x cos(angle) / H), with H = 15 km
    from the aircraft to the clouds.
Clouds on a plate: brighter than the median of a 41 x 41 pixel (2.9 km) neighbourhood by 3 times the robust spread of that
difference. Sun glint and haze lower the contrast, so plates with glint in the middle (25 to 29) are not used; nor are plates
with big bright clusters (20, 31, 32), where the local test misses the inside of the cloud, and which BOMEX does not make.
cm1k clouds: the two-stream albedo of the cloud water path (sky.albedo), smoothed to the 71 m pixels of the photographs, above
0.15 (optical depth about 2.4); 0.08 and 0.3 bracket it. The photographs are less sharp than their pixels: Gaussians fitted
to the smallest clouds on plates 21 to 24 and 33 have widths (sigma) of 1.1 pixels (10th percentile) and 1.5 (25th), so cm1k is
also smoothed by a Gaussian of 1.25 pixels (89 m) before the clouds are counted (--blur; 0 for the sharp numbers, printed too).
Both are compared in squares of 12.5 km, the size of the BOMEX domain; for the photographs, the square at nadir of each plate
(the squares of consecutive plates just touch).
"""
import argparse, glob, os, sys
import numpy as np, netCDF4 as nc
from PIL import Image
from scipy import ndimage as nd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sky

SCALE, H, SPAN, PX = 71.0, 15000.0, 622, 71.0
SIDE = 12500.0
CLOCK = {19: "14:49:40", 20: "14:50:41", 21: "14:51:42", 22: "14:52:43", 23: "14:53:44", 24: "14:54:45", 25: "14:55:46"}   # flight log, GMT


def plates(page):
    a = np.asarray(Image.open(page).convert("L")).astype(float)
    lab, n = nd.label(nd.binary_fill_holes(nd.binary_opening(a < 235, iterations=2)))
    bx = [(s[0].start, s[0].stop, s[1].start, s[1].stop) for s in nd.find_objects(lab)
          if 640 < s[0].stop - s[0].start < 700 and 280 < s[1].stop - s[1].start < 320]
    top = sorted([b for b in bx if b[0] < 1000], key=lambda b: b[2]); bot = sorted([b for b in bx if b[0] > 1000], key=lambda b: b[2])
    out = {21 + 2 * k: a[b[0]:b[1], b[2]:b[3]] for k, b in enumerate(top)}
    out.update({20 + 2 * k: a[b[0]:b[1], b[2]:b[3]] for k, b in enumerate(bot)})
    return out


def top_horizon(pl):
    r = np.median(pl[:, 30:-30], axis=1)[3:-3]
    top = r[:110]; t = int(np.argmax(top > 0.5 * (np.percentile(top, 5) + np.median(r[120:-120])))) + 3
    return t if 40 <= t <= 75 else 57


def ground(pl, half, k=3.0, win=41):
    """Brightness and cloud mask of a plate on a ground square of side 2 half, PX m pixels, nadir in the middle."""
    t = top_horizon(pl); rn = t + SPAN / 2; c0 = 0.5 * (pl.shape[1] - 1); delta = SCALE / H
    con = pl - nd.median_filter(pl, size=win, mode="nearest")
    s = 1.4826 * np.median(np.abs(con - np.median(con)))
    g = (np.arange(int(round(2 * half / PX))) + 0.5) * PX - half
    X, Y = np.meshgrid(g, g)                       # X along the track (plate columns), Y across it (plate rows)
    th = np.arctan(Y / H)
    rows, cols = rn + th / delta, c0 + np.arctan(X * np.cos(th) / H) / delta
    img = nd.map_coordinates(pl, [rows, cols], order=1, mode="nearest")
    m = nd.map_coordinates(con, [rows, cols], order=1, mode="nearest") > k * s
    return img, nd.binary_fill_holes(m)


def model(path, side, blur=1.25, px=PX):
    d = nc.Dataset(path); dx = float(d["xh"][1] - d["xh"][0]) * (1000.0 if d["xh"].units.startswith("k") else 1.0)
    a = sky.albedo(np.ma.filled(d["cwp"][0], 0.0).astype(float)); t = float(d["time"][0]); d.close()
    f = dx / px                                     # 25 m -> 71 m: smooth over a pixel, then sample
    a = nd.gaussian_filter(a, 0.5 / f, mode="wrap")
    a = nd.zoom(a, f, order=1, grid_mode=True, mode="grid-wrap")
    if blur: a = nd.gaussian_filter(a, blur, mode="wrap")
    n = int(round(side / px)); return a[:n, :n], t


def stats(m, px=PX):
    """Cover, clouds per 100 km2, equivalent diameters (m), distances (m) from clear pixels to the nearest cloud, Iorg."""
    lab, n = nd.label(m)
    area = nd.sum(np.ones_like(m), lab, np.arange(1, n + 1)) * px * px
    keep = area >= 2 * px * px
    D = np.sqrt(4 * area[keep] / np.pi)
    cen = np.array(nd.center_of_mass(m, lab, np.arange(1, n + 1)))[keep] * px if n else np.zeros((0, 2))
    gaps = nd.distance_transform_edt(~m)[~m] * px
    A = m.size * px * px
    if len(cen) > 2:
        dd = np.sqrt(((cen[:, None, :] - cen[None, :, :]) ** 2).sum(-1)); np.fill_diagonal(dd, np.inf); nn = np.sort(dd.min(1))
        lam = len(cen) / A
        W = 1 - np.exp(-lam * np.pi * nn ** 2); F = np.arange(1, len(nn) + 1) / len(nn)
        iorg = np.trapezoid(np.concatenate([[0], F]), np.concatenate([[0], W]))
    else:
        nn, iorg = np.array([]), np.nan
    return dict(cover=m.mean(), density=keep.sum() / A * 1e8, D=D, gaps=gaps, nn=nn, iorg=iorg, area=A)


def pooled(ss):
    return dict(cover=np.mean([s["cover"] for s in ss]), density=np.mean([s["density"] for s in ss]),
                D=np.concatenate([s["D"] for s in ss]), gaps=np.concatenate([s["gaps"] for s in ss]),
                nn=np.concatenate([s["nn"] for s in ss]), iorg=np.nanmean([s["iorg"] for s in ss]),
                iorgs=[s["iorg"] for s in ss], covers=[s["cover"] for s in ss], area=sum(s["area"] for s in ss))


def gray(img, lo, hi):
    return np.clip((img - lo) / (hi - lo), 0, 1)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("page"); p.add_argument("run"); p.add_argument("out")
    p.add_argument("--plates", type=int, nargs="+", default=[21, 22, 23, 24])
    p.add_argument("--hours", type=float, nargs="+", default=[3, 4, 5, 6])
    p.add_argument("--every", type=float, default=600.0, help="s between cm1k snapshots for the statistics (hours 3 to 6)")
    p.add_argument("--threshold", type=float, default=0.15)
    p.add_argument("--blur", type=float, default=1.25, help="Gaussian sigma, in 71 m pixels, to match the sharpness of the photographs")
    o = p.parse_args()

    P = plates(o.page)
    photo = {n: ground(P[n], SIDE / 2) for n in o.plates}
    big = {n: ground(P[n], 10000.0) for n in o.plates}
    files = sorted(glob.glob(o.run + "/cm1out_0*.nc"))
    times = {f: float(nc.Dataset(f)["time"][0]) for f in files}
    pick = lambda t: min(times, key=lambda f: abs(times[f] - t))
    shown = [model(pick(h * 3600), SIDE, o.blur) for h in o.hours]
    ts = np.arange(3 * 3600, 6 * 3600 + 1, o.every)
    sample = [model(pick(t), SIDE, o.blur)[0] for t in ts]
    sharp = pooled([stats(model(pick(t), SIDE, 0.0)[0] > o.threshold) for t in ts])
    print(f"cm1k sharp, albedo > {o.threshold}: cover {sharp['cover']:.3f}, {sharp['density']:.0f} clouds per 100 km2, median D {np.median(sharp['D']):.0f} m, "
          f"median gap {np.median(sharp['gaps']):.0f} m, median nn {np.median(sharp['nn']):.0f} m, Iorg {sharp['iorg']:.2f}")

    sp = pooled([stats(photo[n][1]) for n in o.plates])
    sm = {th: pooled([stats(a > th) for a in sample]) for th in (0.08, o.threshold, 0.3)}
    m0 = sm[o.threshold]
    print(f"photographs {o.plates}: cover {sp['cover']:.3f} {np.round(sp['covers'], 3)}, {sp['density']:.0f} clouds per 100 km2, "
          f"median D {np.median(sp['D']):.0f} m, median gap {np.median(sp['gaps']):.0f} m, median nn {np.median(sp['nn']):.0f} m, "
          f"Iorg {sp['iorg']:.2f} {np.round(sp['iorgs'], 2)}")
    for th, s in sm.items():
        print(f"cm1k albedo > {th}: cover {s['cover']:.3f}, {s['density']:.0f} clouds per 100 km2, median D {np.median(s['D']):.0f} m, "
              f"median gap {np.median(s['gaps']):.0f} m, median nn {np.median(s['nn']):.0f} m, Iorg {s['iorg']:.2f}, {len(sample)} snapshots")

    # ---- figure
    ink = "#26303c"; paper = "#faf6ec"; navy = "#1a3550"; sienna = "#b96648"
    plt.rcParams.update({"font.family": "STIXGeneral", "font.size": 12, "mathtext.fontset": "stix", "axes.edgecolor": ink,
                         "text.color": ink, "axes.labelcolor": ink, "xtick.color": ink, "ytick.color": ink,
                         "axes.spines.top": False, "axes.spines.right": False})
    n = len(o.plates)
    fig = plt.figure(figsize=(3.0 * n, 3.0 * 2 + 3.6), facecolor=paper)
    gs = fig.add_gridspec(3, n * 3, height_ratios=[1, 1, 1.05], hspace=0.28, wspace=0.9, left=0.05, right=0.98, top=0.885, bottom=0.07)
    ext = [0, SIDE / 1000, 0, SIDE / 1000]
    lo, hi = np.percentile(np.concatenate([photo[k][0].ravel() for k in o.plates]), [2, 99.7])
    for j, k in enumerate(o.plates):
        ax = fig.add_subplot(gs[0, 3 * j:3 * j + 3]); ax.imshow(gray(photo[k][0], lo, hi), cmap="gray", vmin=0, vmax=1, extent=ext, origin="lower")
        ax.set_title(f"plate {k}, {CLOCK.get(k, '')} GMT", fontsize=11); ax.set_xticks([]); ax.set_yticks([])
        ax.contour(np.linspace(0, SIDE / 1000, photo[k][1].shape[1]), np.linspace(0, SIDE / 1000, photo[k][1].shape[0]), photo[k][1], [0.5], colors=[sienna], linewidths=0.5)
    for j, (a, t) in enumerate(shown):
        ax = fig.add_subplot(gs[1, 3 * j:3 * j + 3]); ax.imshow(gray(a, 0.0, 0.55), cmap="gray", vmin=0, vmax=1, extent=ext, origin="lower")
        ax.set_title(f"cm1k BOMEX, hour {t / 3600:.0f}", fontsize=11); ax.set_xticks([]); ax.set_yticks([])
        ax.contour(np.linspace(0, SIDE / 1000, a.shape[1]), np.linspace(0, SIDE / 1000, a.shape[0]), a > o.threshold, [0.5], colors=[sienna], linewidths=0.5)
    for row in (0, 1):
        ax = fig.axes[row * n]
        ax.plot([0.6, 5.6], [0.7, 0.7], color="#f5efdf", lw=2.5, solid_capstyle="butt"); ax.text(3.1, 1.0, "5 km", color="#f5efdf", ha="center", va="bottom", fontsize=11)
    fig.text(0.05, 0.968, "Trade-wind cumulus from 15.8 km: B-57 photographs over the BOMEX square, 22 June 1969 (top), and cm1k BOMEX, 25 m grid (below)",
             fontsize=13.5, style="italic")
    fig.text(0.05, 0.948, "Same scale, 12.5 km squares straight down; outlines: the clouds counted. Photographs: NOAA BOMEX Period III atlas (1971), 13.1 N 56 W, "
             "mapped from the panoramic scan.", fontsize=10, color="#6d6a62")
    fig.text(0.05, 0.933, "cm1k: albedo of the cloud water path, smoothed to the sharpness of the photographs (71 m pixels, Gaussian of 89 m).", fontsize=10, color="#6d6a62")

    w = 3 * n // 3
    ax = fig.add_subplot(gs[2, 0:w])
    bins = np.geomspace(100, 5000, 30)
    def cum(D, A):
        return np.array([(D >= b).sum() for b in bins]) / A * 1e8
    ax.fill_between(bins, cum(sm[0.08]["D"], sm[0.08]["area"]), cum(sm[0.3]["D"], sm[0.3]["area"]), color=navy, alpha=0.15, lw=0)
    ax.loglog(bins, cum(m0["D"], m0["area"]), color=navy, lw=2, label="cm1k")
    ax.loglog(bins, cum(sp["D"], sp["area"]), color=sienna, lw=2, label="1969 photographs")
    ax.axvspan(100, 250, color="#e9e2d0", lw=0); ax.text(110, 0.6, "below the\nphotographs'\nsharpness", fontsize=9, color="#6d6a62")
    ax.set(xlabel="cloud size, equivalent diameter (m)", ylabel="clouds larger, per 100 km²", ylim=(0.5, None), xlim=(100, 5000)); ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.3, 0.02))
    ax = fig.add_subplot(gs[2, w:2 * w])
    gb = np.linspace(0, 4000, 201)
    for s_, c, lab in ((m0, navy, "cm1k"), (sp, sienna, "1969 photographs")):
        ax.plot(gb / 1000, [100 * (s_["gaps"] > b).mean() for b in gb], color=c, lw=2, label=lab)
    ax.set(xlabel="distance to the nearest cloud (km)", ylabel="clear sea farther than that (%)", ylim=(0, 100), xlim=(0, 4))
    ax = fig.add_subplot(gs[2, 2 * w:]); ax.axis("off")
    rows = [("", "1969", "cm1k"),
            ("cloud cover", f"{100 * sp['cover']:.0f}%", f"{100 * m0['cover']:.0f}% ({100 * sm[0.3]['cover']:.0f}-{100 * sm[0.08]['cover']:.0f})"),
            ("clouds per 100 km²", f"{sp['density']:.0f}", f"{m0['density']:.0f} ({sm[0.3]['density']:.0f}-{sm[0.08]['density']:.0f})"),
            ("median size", f"{np.median(sp['D']):.0f} m", f"{np.median(m0['D']):.0f} m"),
            ("largest 10%, above", f"{np.percentile(sp['D'], 90):.0f} m", f"{np.percentile(m0['D'], 90):.0f} m"),
            ("median gap", f"{np.median(sp['gaps']):.0f} m", f"{np.median(m0['gaps']):.0f} m"),
            ("nearest neighbour", f"{np.median(sp['nn']):.0f} m", f"{np.median(m0['nn']):.0f} m"),
            ("clustering, Iorg", f"{sp['iorg']:.2f}", f"{m0['iorg']:.2f}"),
            ("squares of 12.5 km", f"{len(o.plates)}", f"{len(sample)}, hours 3-6")]
    for i, r in enumerate(rows):
        y = 0.97 - i * 0.105
        for x, s, wgt in zip((0.0, 0.52, 0.72), r, ("normal", "bold", "bold")):
            ax.text(x, y, s, transform=ax.transAxes, fontsize=11.5, va="top", weight=wgt if i == 0 else "normal",
                    color=(sienna if x == 0.52 else navy if x > 0.6 else ink) if i else ink)
    ax.text(0.0, -0.08, "cm1k range: albedo threshold 0.3 to 0.08.\nIorg above 0.5: clustered; 0.5: random; below: regular.", transform=ax.transAxes,
            fontsize=9.5, color="#6d6a62", va="top")
    fig.savefig(o.out + ".png", dpi=150, facecolor=paper)

    # ---- a straight-down pair at the full 20 km of a plate, for a picture
    k = o.plates[1]; img = big[k][0]
    full, tf = model(pick(o.hours[1] * 3600), 1e9, o.blur)          # the whole periodic domain, repeated
    L = full.shape[0] * PX / 1000
    a20 = np.tile(full, (2, 2))[:img.shape[0], :img.shape[1]]
    fig, axs = plt.subplots(1, 2, figsize=(12, 6.5), facecolor=paper)
    e20 = [0, 20, 0, 20]
    axs[0].imshow(gray(img, lo, hi), cmap="gray", extent=e20, origin="lower"); axs[0].set_title(f"B-57 plate {k}, 22 June 1969, {CLOCK.get(k, '')} GMT, 13.1 N 56 W", fontsize=12)
    axs[1].imshow(gray(a20, 0, 0.55), cmap="gray", extent=e20, origin="lower"); axs[1].set_title(f"cm1k BOMEX, hour {tf / 3600:.0f} (the {L:.1f} km domain, repeated)", fontsize=12)
    axs[1].plot([L, L], [0, 20], color=sienna, lw=0.8, ls=(0, (4, 4))); axs[1].plot([0, 20], [L, L], color=sienna, lw=0.8, ls=(0, (4, 4)))
    for ax in axs:
        ax.set_xticks([]); ax.set_yticks([]); ax.plot([1, 6], [1, 1], color="#f5efdf", lw=3, solid_capstyle="butt"); ax.text(3.5, 1.4, "5 km", color="#f5efdf", ha="center")
    fig.text(0.02, 0.02, "Straight down from 15.8 km, same scale. The photograph is mapped from the panoramic scan, 71 m pixels (scale known to about 7%); "
             "cm1k: albedo of the cloud water path, smoothed to 71 m.", fontsize=9.5, color="#6d6a62")
    fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(o.out + "_pair.png", dpi=150, facecolor=paper)


if __name__ == "__main__":
    main()
