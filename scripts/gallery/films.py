#!/usr/bin/env python3
"""Films and stills from the maps of a cm1k run (output_maps = 1).

films.py <run dir/out> <output prefix> <above|pair|winds> [--first N] [--last N] [--every N] [--still N] [--size PIXELS] [--title T]
  above  clouds from above, full frame
  pair   clouds from above, and the air at the surface below them
  winds  vertical velocity at the three heights map_z1..3
--crop I J N draws the square of N x N columns from column I, row J (periodic). The shadows near its edge come from clouds inside it only.
"""
import argparse, glob, os, re
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import netCDF4 as nc
from PIL import Image, ImageDraw
import sky
from sky import IVORY, PAPER, INK, MUTED, NAVY, DUST, SIENNA, font


CROP = None   # (first column, first row, columns): a square part of the domain


def load(path, names):
    with nc.Dataset(path) as d:
        out = {n: np.ma.filled(d[n][0], 0).astype(np.float32) for n in names}
        if CROP:
            i, j, n = CROP
            out = {k: np.roll(v, (-j, -i), (0, 1))[:n, :n] for k, v in out.items()}
        km = 1000.0 if d["xh"].units.startswith("k") else 1.0
        out["dx"] = float(d["xh"][1] - d["xh"][0]) * km
        out["time"] = float(d["time"][0])
    return out


def surface_air(f):
    """Density potential temperature of the lowest level, as departure from the domain mean (K): below 0 is heavy, cold-pool air."""
    t = f["th1"] * (1 + 0.608 * f["qv1"])
    return t - t.mean(dtype=float)


def above(f, size):
    return sky.picture(sky.seen_from_above(f["cwp"], f["ctop"], f["cbase"], f["dx"]), size)


def bar_length(km, size, want=0.2):
    n = min((1, 2, 5, 10, 20, 50), key=lambda x: abs(x - want * km))
    return n, n / km * size


def legend(dr, x, y, w, table, left, right, label):
    for i in range(int(w)):
        dr.line((x + i, y, x + i, y + 14), fill=tuple(int(c) for c in table(np.array(i / w))))
    dr.text((x - 12, y + 7), left, font=font(24), fill=MUTED, anchor="rm")
    dr.text((x + w + 12, y + 7), right, font=font(24), fill=MUTED, anchor="lm")
    dr.text((x + w / 2, y + 24), label, font=font(24), fill=MUTED, anchor="mt")


def frame(job):
    kind, path, o = job
    global CROP
    CROP = o.crop
    n = o.size
    if kind == "above":
        f = load(path, ["cwp", "ctop", "cbase"])
        km = f["cwp"].shape[0] * f["dx"] / 1000
        u = n / 1080                                        # an ivory mount around the picture, with the words on it
        m, foot = int(44 * u), int(70 * u)
        im = Image.new("RGB", (n + 2 * m + n % 2, n + 2 * foot), PAPER)
        im.paste(above(f, n), (m, foot))
        dr = ImageDraw.Draw(im)
        y, size = foot - int(16 * u), int(34 * u)
        dr.text((m, y), o.title, font=font(size, "italic"), fill=INK, anchor="ls")
        dr.text((m + n, y), sky.clock(f["time"]), font=font(size), fill=INK, anchor="rs")
        l, px = bar_length(km, n)
        y = foot + n + int(34 * u)
        dr.line((m, y, m + px, y), fill=INK, width=max(2, int(3 * u)))
        dr.text((m + px + int(14 * u), y), f"{l} km", font=font(int(26 * u)), fill=INK, anchor="lm")
        dr.text((m + n, y), o.note, font=font(int(24 * u)), fill=MUTED, anchor="rm")
        return im
    if kind == "pair":
        f = load(path, ["cwp", "ctop", "cbase", "th1", "qv1", "lwp"])
        km = f["cwp"].shape[0] * f["dx"] / 1000
        n = 880
        im = Image.new("RGB", (1920, 1080), PAPER)
        dr = ImageDraw.Draw(im)
        t = surface_air(f)
        rgb = sky.DIVERGE(0.5 + 0.5 * t / o.range)
        rwp = np.clip((f["lwp"] - f["cwp"]) / o.rain, 0, 1)[..., None] ** 0.5          # rain water in the column above
        rgb = rgb * (1 - 0.75 * rwp) + np.array(INK) * 0.75 * rwp
        for x, pic, name in ((50, above(f, n), "What a satellite would see"), (990, sky.picture(rgb, n), "What the sea surface feels")):
            im.paste(pic, (x, 92))
            dr.text((x, 78), name, font=font(34, "italic"), fill=INK, anchor="ls")
        dr.text((1870, 78), sky.clock(f["time"]), font=font(34), fill=INK, anchor="rs")
        l, px = bar_length(km, n)
        sky.scale_bar(dr, 74, 950, px, f"{l} km", edge=NAVY)
        dr.text((50, 1000), o.title, font=font(26), fill=INK, anchor="lt")
        dr.text((50, 1034), "Cloud brightness: two-stream albedo of the cloud water. Shadows: sun at 38\N{DEGREE SIGN}.", font=font(22), fill=MUTED, anchor="lt")
        legend(dr, 1120, 992, 300, sky.DIVERGE, f"\N{MINUS SIGN}{o.range:g}", f"+{o.range:g} K", "surface air: heavier | lighter than the mean")
        dr.ellipse((1560, 1000, 1584, 1024), fill=tuple(int(0.25 * a + 0.75 * b) for a, b in zip(PAPER, INK)))
        dr.text((1596, 1012), f"rain overhead ({1000 * o.rain:g} g/m\N{SUPERSCRIPT TWO})", font=font(24), fill=MUTED, anchor="lm")
        return im
    if kind == "winds":
        with nc.Dataset(path) as d:
            names = [k for k in ("w_z1", "w_z2", "w_z3") if k in d.variables]
            z = [re.search(r"([\d.]+) m$", d[k].long_name).group(1) for k in names]
        f = load(path, names + ["cwp"])
        n = 590
        im = Image.new("RGB", (1920, 800), PAPER)
        dr = ImageDraw.Draw(im)
        for i, (k, zz) in enumerate(zip(names, z)):
            x = 50 + i * 615
            im.paste(sky.picture(sky.WIND(0.5 + 0.5 * f[k] / o.range), n), (x, 92))
            dr.text((x, 78), f"{float(zz):.0f} m above the sea", font=font(30, "italic"), fill=INK, anchor="ls")
        dr.text((1870, 78), sky.clock(f["time"]), font=font(30), fill=INK, anchor="rs")
        l, px = bar_length(f["cwp"].shape[0] * f["dx"] / 1000, n)
        sky.scale_bar(dr, 70, 660, px, f"{l} km", color=INK)
        dr.text((50, 712), o.title, font=font(26), fill=INK, anchor="lt")
        legend(dr, 1400, 712, 320, sky.WIND, f"\N{MINUS SIGN}{o.range:g}", f"+{o.range:g} m/s", "vertical velocity")
        return im


def main():
    a = argparse.ArgumentParser()
    a.add_argument("run"); a.add_argument("prefix"); a.add_argument("kind")
    a.add_argument("--first", type=int, default=1); a.add_argument("--last", type=int, default=10 ** 9); a.add_argument("--every", type=int, default=1)
    a.add_argument("--still", type=int, nargs="*"); a.add_argument("--size", type=int, default=1080); a.add_argument("--title", default="")
    a.add_argument("--range", type=float, default=0.25, help="colour range: K for pair, m/s for winds"); a.add_argument("--fps", type=int, default=24); a.add_argument("--crf", type=int, default=20)
    a.add_argument("--rain", type=float, default=0.5, help="rain water path drawn darkest, kg/m2")
    a.add_argument("--note", default="brightness: albedo of the cloud water; shadows: sun at 38\N{DEGREE SIGN}")
    a.add_argument("--crop", type=int, nargs=3, help="first column, first row, columns: draw only this square")
    a.add_argument("--workers", type=int, default=32)
    o = a.parse_args()
    path = lambda n: f"{o.run}/cm1out_{n:06d}.nc"
    if o.still:
        for n in o.still:
            frame((o.kind, path(n), o)).save(f"{o.prefix}_{n:06d}.png")
        return
    have = sorted(int(os.path.basename(p)[7:13]) for p in glob.glob(o.run + "/cm1out_0*.nc"))
    jobs = [(o.kind, path(n), o) for n in have if o.first <= n <= o.last and (n - o.first) % o.every == 0]
    film = None
    with ProcessPoolExecutor(o.workers) as pool:
        for im in pool.map(frame, jobs, chunksize=4):
            film = film or sky.Film(o.prefix + ".mp4", im.size, o.fps, o.crf)
            film.add(im)
    film.close()
    print(f"{o.prefix}.mp4: {len(jobs)} frames")


if __name__ == "__main__":
    main()
