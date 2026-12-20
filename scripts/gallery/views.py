#!/usr/bin/env python3
"""3-d views of clouds from the 3-d snapshots of a cm1k run (qc, qr, rho), drawn by clouds3d.py.

views.py <run dir/out> <output prefix> --cam X Y Z --look X Y Z [--cam2 ... --look2 ...] [--still N ...] [--part I/N]
Positions in m. With --cam2 the camera moves evenly from cam to cam2 during the film. --hold N --still K: the film stays at snapshot K for N frames.
--between M draws M - 1 pictures between two snapshots; each is a blend of the two fields moved with the mean wind of the cloud layer.
Frames go to <prefix>_frames/, so that several nodes can share the work (--part); --join makes the film.
"""
import argparse, glob, os
import numpy as np
import netCDF4 as nc
from PIL import Image, ImageDraw
from scipy.ndimage import shift as move
import clouds3d, sky
from sky import PAPER, INK, MUTED, font


def load(path):
    with nc.Dataset(path) as d:
        km = lambda v: 1000.0 if d[v].units.startswith("k") else 1.0
        dx, dz = float(d["xh"][1] - d["xh"][0]) * km("xh"), float(d["zh"][1] - d["zh"][0]) * km("zh")
        g = lambda n: np.ma.filled(d[n][0], 0).astype(np.float32)
        qc = g("qc")
        top = min(int(np.nonzero(qc.reshape(len(qc), -1).max(1) > 1e-6)[0].max(initial=1)) + 4, len(qc))
        rho = g("rho").mean((1, 2)) if "rho" in d.variables else 1.15 * np.exp(-np.asarray(d["zh"][:]) * km("zh") / 9000)
        return dict(qc=qc[:top], qr=g("qr")[:top], rho=rho[:top], dx=dx, dz=dz, t=float(d["time"][0]))


def drift(a, b):
    """Displacement (rows, columns) of the cloud field between two snapshots, from the correlation of the water paths."""
    p, q = (np.fft.rfft2(x["qc"].sum(0) - x["qc"].sum(0).mean()) for x in (a, b))
    c = np.fft.irfft2(np.conj(p) * q, s=a["qc"].shape[1:])
    n = c.shape
    j, i = np.unravel_index(int(np.argmax(c)), n)
    return (j + n[0] // 2) % n[0] - n[0] // 2, (i + n[1] // 2) % n[1] - n[1] // 2


def blend(a, b, f):
    if f == 0: return a
    n = min(len(a["qc"]), len(b["qc"]))
    dj, di = drift(a, b)
    out = dict(a, t=a["t"] + f * (b["t"] - a["t"]), rho=a["rho"][:n])
    for k in ("qc", "qr"):
        x = move(a[k][:n], (0, f * dj, f * di), order=1, mode="grid-wrap")
        y = move(b[k][:n], (0, (f - 1) * dj, (f - 1) * di), order=1, mode="grid-wrap")
        out[k] = (1 - f) * x + f * y
    return out


def draw(s, cam, look, o):
    w, h = o.size
    a = clouds3d.scene(s["qc"], s["qr"], s["rho"], s["dx"], s["dz"], cam, look, fov=o.fov, size=(w, h), sun_el=o.sun[0], sun_az=o.sun[1], haze=o.haze, far=o.far,
                       step=o.step or s["dz"], ss=o.ss, smooth=o.smooth, rain_gain=o.rain_gain)
    if not o.title: return Image.fromarray(a)
    u = h / 1080
    foot = int(64 * u) // 2 * 2
    im = Image.new("RGB", (w, h + foot), PAPER)
    im.paste(Image.fromarray(a), (0, 0))
    dr = ImageDraw.Draw(im)
    y = h + foot // 2
    dr.text((int(30 * u), y), o.title, font=font(int(30 * u), "italic"), fill=INK, anchor="lm")
    t = int(round(s["t"]))
    dr.text((w - int(30 * u), y), f"{t // 3600} h {t % 3600 // 60:02d} min {t % 60:02d} s", font=font(int(30 * u)), fill=INK, anchor="rm")
    return im


def main():
    a = argparse.ArgumentParser()
    a.add_argument("run"); a.add_argument("prefix")
    for n in ("cam", "look", "cam2", "look2"): a.add_argument("--" + n, type=float, nargs=3)
    a.add_argument("--fov", type=float, default=40); a.add_argument("--sun", type=float, nargs=2, default=(30, 250)); a.add_argument("--haze", type=float, default=32e3); a.add_argument("--far", type=float, default=45e3)
    a.add_argument("--size", type=int, nargs=2, default=(1920, 1016)); a.add_argument("--ss", type=int, default=1); a.add_argument("--step", type=float); a.add_argument("--smooth", type=float, default=0.45)
    a.add_argument("--rain-gain", type=float, default=1.0); a.add_argument("--title", default=""); a.add_argument("--still", type=int, nargs="*"); a.add_argument("--hold", type=int, default=0)
    a.add_argument("--between", type=int, default=1); a.add_argument("--part", default="0/1"); a.add_argument("--join", action="store_true"); a.add_argument("--fps", type=int, default=24); a.add_argument("--crf", type=int, default=19)
    o = a.parse_args()
    if o.join:
        film = None
        for p in sorted(glob.glob(o.prefix + "_frames/*.png")):
            im = Image.open(p); film = film or sky.Film(o.prefix + ".mp4", im.size, o.fps, o.crf); film.add(im)
        return film.close()
    paths = sorted(glob.glob(o.run + "/cm1out_0*.nc"))
    cam, look = np.array(o.cam), np.array(o.look)
    cam2, look2 = np.array(o.cam2 or o.cam), np.array(o.look2 or o.look)
    if o.still and not o.hold:
        for n in o.still: draw(load(paths[n]), cam, look, o).save(f"{o.prefix}_{n:04d}.png")
        return
    frames = [(o.still[0], 0.0)] * o.hold if o.hold else [(n, m / o.between) for n in range(len(paths) - 1) for m in range(o.between)]
    i, n = (int(x) for x in o.part.split("/"))
    os.makedirs(o.prefix + "_frames", exist_ok=True)
    have = {}
    for k in range(len(frames) * i // n, len(frames) * (i + 1) // n):
        out = f"{o.prefix}_frames/{k:05d}.png"
        if os.path.exists(out): continue
        q, f = frames[k]
        have = {m: have.get(m) or load(paths[m]) for m in ([q, q + 1] if f else [q])}
        u = k / max(1, len(frames) - 1)
        u = u * u * (3 - 2 * u)
        draw(blend(have[q], have.get(q + 1), f), cam + u * (cam2 - cam), look + u * (look2 - look), o).save(out + ".tmp", "PNG")
        os.rename(out + ".tmp", out)


if __name__ == "__main__":
    main()
