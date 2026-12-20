#!/usr/bin/env python3
"""A vertical section through a cloud, from 3-d snapshots: vertical velocity in colour, cloud and rain drawn over it.

section.py <run dir/out> <output prefix> [--row J] [--x0 M --width M] [--ztop M] [--still N] [--title T] [--wrange W]
Without --row the section goes through the column with the largest liquid water path of the middle snapshot.
Horizontal and vertical scales are the same.
"""
import argparse, glob, os
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import netCDF4 as nc
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter, map_coordinates
import sky
from sky import PAPER, INK, MUTED, font


def frame(job):
    path, o = job
    with nc.Dataset(path) as d:
        kmx = 1000.0 if d["xh"].units.startswith("k") else 1.0
        kmz = 1000.0 if d["zh"].units.startswith("k") else 1.0
        dx, z = float(d["xh"][1] - d["xh"][0]) * kmx, np.asarray(d["zh"][:]) * kmz
        s = {k: np.ma.filled(d[k][0, :, o.row, :], 0).astype(np.float32) for k in ("qc", "qr", "w_zh")}
        t = float(d["time"][0])
    wpx = 1820
    hpx = int(round(wpx * o.ztop / o.width))
    x = (o.x0 + (np.arange(wpx) + 0.5) * o.width / wpx) / dx - 0.5
    k = np.interp((np.arange(hpx)[::-1] + 0.5) * o.ztop / hpx, z, np.arange(len(z)))
    kk, xx = np.meshgrid(k, x, indexing="ij")
    f = {n: map_coordinates(np.concatenate([a, a[:, :1]], 1), [kk, xx % a.shape[1]], order=1, mode="nearest") for n, a in s.items()}
    rgb = sky.WIND(0.5 + 0.5 * f["w_zh"] / o.wrange)
    px = wpx * dx / o.width                                        # pixels per cell
    c = np.clip(f["qc"] / 1.0e-3, 0, 1)[..., None]                 # cloud: white veil, densest from 1 g/kg
    white = np.array((255, 253, 247))
    rgb = rgb * (1 - 0.80 * c ** 0.5) + white * 0.80 * c ** 0.5
    r = np.clip(f["qr"] / 1.0e-3, 0, 1)[..., None] ** 0.5
    rgb = rgb * (1 - 0.6 * r) + np.array(sky.NAVY) * 0.6 * r
    m = gaussian_filter((f["qc"] >= 1e-5).astype(np.float32), 0.6 * px) > 0.5                                            # edge of the cloud
    e = m & ~(np.roll(m, 1, 0) & np.roll(m, -1, 0) & np.roll(m, 1, 1) & np.roll(m, -1, 1))
    e = e | np.roll(e, 1, 0) | np.roll(e, 1, 1)
    rgb[e] = INK
    im = Image.new("RGB", (1920, hpx + 180 + (hpx % 2)), PAPER)
    dr = ImageDraw.Draw(im)
    im.paste(Image.fromarray(np.clip(rgb, 0, 255).astype(np.uint8)), (50, 70))
    dr.text((50, 56), o.title, font=font(32, "italic"), fill=INK, anchor="ls")
    s = int(round(t))
    dr.text((1870, 56), f"{s // 3600} h {s % 3600 // 60:02d} min {s % 60:02d} s", font=font(32), fill=INK, anchor="rs")
    y = 70 + hpx
    dr.line((50, y, 1870, y), fill=sky.NAVY, width=5)
    unit = 500.0
    sky.scale_bar(dr, 60, y + 60, unit / o.width * wpx, "500 m, both ways", color=INK, size=24)
    from films import legend
    legend(dr, 1400, y + 26, 320, sky.WIND, f"\N{MINUS SIGN}{o.wrange:g}", f"+{o.wrange:g} m/s", "vertical velocity; outline: edge of the cloud")
    return im


def main():
    a = argparse.ArgumentParser()
    a.add_argument("run"); a.add_argument("prefix"); a.add_argument("--row", type=int); a.add_argument("--x0", type=float); a.add_argument("--width", type=float, default=6000.0)
    a.add_argument("--ztop", type=float, default=2700.0); a.add_argument("--still", type=int, nargs="*"); a.add_argument("--title", default=""); a.add_argument("--wrange", type=float, default=4.0)
    a.add_argument("--fps", type=int, default=12); a.add_argument("--crf", type=int, default=20); a.add_argument("--workers", type=int, default=24)
    o = a.parse_args()
    paths = sorted(p for p in glob.glob(o.run + "/cm1out_0*.nc"))
    with nc.Dataset(paths[len(paths) // 2]) as d:
        l = d["lwp"][0]
        dx = float(d["xh"][1] - d["xh"][0]) * (1000.0 if d["xh"].units.startswith("k") else 1.0)
        j, i = np.unravel_index(int(np.argmax(l)), l.shape)
    if o.row is None: o.row = int(j)
    if o.x0 is None: o.x0 = (i + 0.5) * dx - o.width / 2
    print("row", o.row, "x0", o.x0)
    if o.still:
        for n in o.still: frame((paths[n], o)).save(f"{o.prefix}_{n:04d}.png")
        return
    film = None
    with ProcessPoolExecutor(o.workers) as pool:
        for im in pool.map(frame, [(p, o) for p in paths]):
            film = film or sky.Film(o.prefix + ".mp4", im.size, o.fps, o.crf)
            film.add(im)
    film.close()


if __name__ == "__main__":
    main()
