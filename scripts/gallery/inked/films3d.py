#!/usr/bin/env python3
"""Two hand-inked 3-d films of cm1k clouds.

  films3d.py block    OUT rico.npz   [--part I/N] [--still F ...]   a turning block of sea and air with rain and cold pools
  films3d.py balloons OUT bomex.npz  [--part I/N] [--still F ...]   parcels released at the sea ride the model's winds
  films3d.py join     OUT                                           frames to OUT.mp4 (ffmpeg from FFMPEG or imageio-ffmpeg)

Input: one npz per film, made by pack3d.py. Common keys
  t (nt) s, dx, dz m, f (nt nz ny nx) uint8 = 255 sqrt(qc / qc_max), qc_max g/kg, sub (nt 2) box offset (y, x) in cells to add so that
  the clouds do not jump when the box moves by whole cells.
block adds    r (as f, for rain water), qr_max, cold (nt ny nx) K, rain (nt ny nx) mm/h
balloons adds px py pz pq (nt np) parcel position in m and cloud water kg/kg, ox oy (nt) box origin in m, domain m
"""
import argparse, math, os, subprocess
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter, map_coordinates, shift
import inkblock as B
import pens

W, H, FPS = 1920, 1080, 24
ISO = 0.26                      # smoothed sqrt(g/kg) where the cloud surface is drawn: about 0.07 g/kg
ease = lambda u: u * u * (3 - 2 * u)


def at_time(d, key, u, scale=None):
    """Field at the fractional snapshot u, moved by the sub-cell offsets and blended."""
    n = len(d["t"]); a = min(int(u), n - 1); b = min(a + 1, n - 1); w = u - a
    out = 0.0
    for i, q in ((a, 1 - w), (b, w)):
        if q == 0: continue
        v = d[key][i].astype(np.float32)
        s = d["sub"][i]
        if np.abs(s).max() > 1e-3: v = shift(v, ((0,) if v.ndim == 3 else ()) + tuple(s), order=1, mode="nearest")
        out = out + q * v
    return out if scale is None else out * scale


def clouds(d, u, sig):
    """Smoothed sqrt of cloud water (g/kg)^0.5."""
    f = at_time(d, "f", u, math.sqrt(float(d["qc_max"])) / 255)
    dx, dz = float(d["dx"]), float(d["dz"])
    f = gaussian_filter(f, (sig * dx / dz * 0.8, sig, sig), mode="nearest", truncate=3)
    f[f < 0.004] = 0
    return f


def stage(pg, d, f, az, el, look_z, fov, L, depth, tint, boil, disc):
    dx, dz = float(d["dx"]), float(d["dz"])
    c = B.camera(L, az, el, 5 * L, look_z, fov)
    sa, se = math.radians(az + 75), math.radians(42)      # the lamp stays put while the block turns
    sun = np.array([math.cos(se) * math.sin(sa), math.cos(se) * math.cos(sa), math.sin(se)])
    tau = B.sun_depth(np.minimum(f, 1.0) * 0.005, dx, dz, sun)
    buf = B.march(f, ISO, tau, dx, dz, L, depth, c["cam"], c["f"], c["r"], c["u"], c["th"], pg.w, pg.h, sun)
    return c, buf, B.paint(pg, c, buf, sun, L, depth, tint, boil, disc)


def fixtures(p, L, depth, heights, label, t, whale=0.62):
    p.ruler(L, heights, 0)
    cs = [(0, 0, -depth), (L, 0, -depth), (L, L, -depth), (0, L, -depth)]
    X, Y, _ = p.at(cs); lo = int(np.argmax(Y))
    for k in (1, -1): p.edge_text(cs[lo], cs[(lo + k) % 4], label, 26, 34)
    b = p.side_spot(L, -0.5 * depth, whale)
    if b and b[0] > 250 * p.u: p.whale(b[1], b[2], 40, t, 1, 0.8 * b[3])


def corner(p, lines, x=None, y0=None, size=30):
    """Readings, lower right, set flush."""
    u = p.u
    for k, (a, v) in enumerate(lines):
        y = p.h - (52 + 40 * (len(lines) - 1 - k)) * u
        p.text(p.w - 220 * u, y, a, size, anchor="r", halo=False, alpha=0.75)
        p.text(p.w - 200 * u, y, v, size, halo=False)


def title(p, big, small, note):
    u = p.u
    p.text(64 * u, 92 * u, big, 60, "Caprasimo", halo=False)
    p.text(66 * u, 136 * u, small, 31, halo=False)
    for k, s in enumerate(note): p.text(66 * u, p.h - (52 + 34 * (len(note) - 1 - k)) * u, s, 25, halo=False, alpha=0.78)


def clock(p, t):
    p.text(p.w - 64 * p.u, 92 * p.u, f"{int(t) // 60:02d}:{int(t) % 60:02d}", 60, "Caprasimo", anchor="r", halo=False)
    p.text(p.w - 64 * p.u, 134 * p.u, "minutes of model time", 27, anchor="r", halo=False, alpha=0.78)


def block(d, n, N, pg):
    nt = len(d["t"]); s = n / (N - 1); T = n / FPS
    u = np.clip((n - FPS) / (N - 3 * FPS), 0, 1) * (nt - 1)            # a second still at the start, two at the end
    dx, dz = float(d["dx"]), float(d["dz"]); L = d["f"].shape[3] * dx; D = 0.11 * L
    f = clouds(d, u, 0.75)
    cold = gaussian_filter(at_time(d, "cold", u), 1.0) / 0.5            # -1 is 0.5 K colder than the mean
    tint = lambda x, y: map_coordinates(cold, [y / dx - 0.5, x / dx - 0.5], order=1, mode="nearest")
    az = 10 + 70 * ease(s)
    c, buf, img = stage(pg, d, f, az, 20, 0.05 * L, 14.2, L, D, tint, n // 4, (430 * pg.u, 420 * pg.u, 225 * pg.u))
    p = pens.Pens(pg.w, pg.h, c, buf[1], n // 4)
    # rain: seeds fall for ever, and a stroke is drawn where the model has rain water
    r = np.random.default_rng(5); m = 90000
    sx, sy, ph, th = r.uniform(0, L, m), r.uniform(0, L, m), r.random(m), r.random(m)
    top = 3200.0; sz = top * (1 - (ph + T * 0.42) % 1)
    qr = at_time(d, "r", u, 1 / 255.0) ** 2 * float(d["qr_max"])        # g/kg
    q = map_coordinates(qr, [sz / dz - 0.5, sy / dx - 0.5, sx / dx - 0.5], order=1, mode="nearest")
    on = np.nonzero(q > 0.03 + 0.9 * th)[0]
    ln = 0.013 * L
    a = np.c_[sx[on], sy[on], np.maximum(sz[on], 1)]; b = a + [0, 0, ln]
    X, Y, t0 = p.at(a) if len(on) else (np.zeros(0),) * 3
    X1, Y1, _ = p.at(b) if len(on) else (np.zeros(0),) * 3
    ok = p.seen(X, Y, t0, 90) if len(on) else []
    p.x.set_source_rgba(*pens.INK, 0.72); p.x.set_line_width(1.35 * p.u)
    for i in np.nonzero(ok)[0]: p.x.move_to(X[i], Y[i]); p.x.line_to(X1[i] - 2.5 * p.u, Y1[i])
    p.x.stroke()
    p.x.set_source_rgba(*pens.CREAM, 0.85); p.x.set_line_width(1.2 * p.u)
    for i in np.nonzero(ok & (sz[on] < 0.05 * top) if len(on) else [])[0]:          # little rings on the water
        rr = (1.5 + 6 * (1 - sz[on][i] / (0.05 * top))) * p.u
        p.x.save(); p.x.translate(X[i], Y[i]); p.x.scale(1, 0.38); p.x.new_sub_path(); p.x.arc(0, 0, rr, 0, 7); p.x.restore()
    p.x.stroke()
    fixtures(p, L, D, [0, 1000, 2000, 3000, 4000][: int(d["f"].shape[1] * dz // 1000) + 1], f"{L / 1000:.1f} km", T)
    p.boat((0.2 * L, 0.86 * L, 0), 17, T); p.boat((0.84 * L, 0.30 * L, 0), 14, T + 2)
    t = np.interp(u, np.arange(nt), d["t"]); rain = float(at_time(d, "rain", u).max())
    ztop = (np.nonzero((f > ISO).any((1, 2)))[0].max(initial=0) + 0.5) * dz
    title(p, "A block of trade-wind sky", str(d["small"]), str(d["note"]).split("|"))
    clock(p, t - d["t"][0])
    corner(p, [("highest cloud", f"{ztop / 1000:.1f} km"), ("heaviest rain at the sea", f"{rain:.0f} mm/h"), ("coldest air at the sea", f"{float(at_time(d, 'cold', u).min()):+.1f} K".replace("-", "\u2212"))], size=28)
    return B.finish(pg, p.onto(img), n)


def balloon(x, X, Y, r, col, alpha, lean):
    x.set_source_rgba(*pens.INK, 0.75 * alpha); x.set_line_width(0.16 * r)
    x.move_to(X, Y + 1.15 * r); x.curve_to(X - 0.5 * r + lean, Y + 1.9 * r, X + 0.5 * r + lean, Y + 2.4 * r, X + 1.4 * lean, Y + 3.1 * r); x.stroke()
    x.save(); x.translate(X, Y); x.scale(0.88 * r, r); x.new_sub_path(); x.arc(0, 0, 1, 0, 7); x.restore()
    x.set_source_rgba(*col, alpha); x.fill_preserve(); x.set_source_rgba(*pens.INK, 0.95 * alpha); x.set_line_width(0.24 * r); x.stroke()
    x.save(); x.translate(X - 0.32 * r, Y - 0.36 * r); x.scale(0.16 * r, 0.24 * r); x.new_sub_path(); x.arc(0, 0, 1, 0, 7); x.restore()
    x.set_source_rgba(1, 1, 1, 0.8 * alpha); x.fill()


def balloons(d, n, N, pg):
    nt = len(d["t"]); s = n / (N - 1); T = n / FPS
    u = np.clip((n - 1.5 * FPS) / (N - 3.5 * FPS), 0, 1) * (nt - 1)
    dx, dz = float(d["dx"]), float(d["dz"]); L = d["f"].shape[3] * dx; D = 0.11 * L
    f = clouds(d, u, 1.5)
    az = 20 + 80 * ease(s)
    c, buf, img = stage(pg, d, f, az, 15, 0.12 * L, 14.6, L, D, None, n // 4, (430 * pg.u, 430 * pg.u, 225 * pg.u))
    p = pens.Pens(pg.w, pg.h, c, buf[1], n // 4)
    a = min(int(u), nt - 1); b = min(a + 1, nt - 1); w = u - a
    mix = lambda k, i=a, j=b, v=w: (1 - v) * d[k][i] + v * d[k][j]
    dom = float(d["domain"])
    X0 = (mix("px") - mix("ox")) % dom; Y0 = (mix("py") - mix("oy")) % dom; Z = mix("pz")
    been = (d["pq"][: a + 1] > 1e-5).any(0)
    top = d["pz"][: a + 1].max(0)
    m = 0.01 * L
    inside = np.nonzero((X0 > m) & (X0 < L - m) & (Y0 > m) & (Y0 < L - m))[0]
    P = np.c_[X0, Y0, Z][inside]
    X, Y, t0 = p.at(P); vis = p.seen(X, Y, t0, 0.012 * L)
    # threads: where each balloon of the last two minutes came from
    back = [max(u - k, 0) for k in np.arange(0, 12.1, 1.5)]
    tr = []
    for v in back:
        i = min(int(v), nt - 1); j = min(i + 1, nt - 1)
        q = lambda k: mix(k, i, j, v - i)
        tr.append(np.c_[P[:, 0] + (q("px") - q("ox") - mix("px") + mix("ox"))[inside], P[:, 1] + (q("py") - q("oy") - mix("py") + mix("oy"))[inside], q("pz")[inside]])
    tr = np.array(tr); climb = np.abs(tr[0, :, 2] - tr[-1, :, 2]) > 130
    clay, cream = (0.80, 0.36, 0.24), (0.98, 0.90, 0.72)
    order = np.argsort(-t0)
    for i in order:
        if climb[i]:
            tx, ty, _ = p.at(tr[:, i])
            p.x.set_source_rgba(*pens.INK, 0.42 if vis[i] else 0.15); p.x.set_line_width(1.0 * p.u); p.x.move_to(tx[0], ty[0]); [p.x.line_to(g, h) for g, h in zip(tx[1:], ty[1:])]; p.x.stroke()
        # those inside or behind a cloud show through faintly
        balloon(p.x, X[i], Y[i], (6.4 if been[inside[i]] else 5.0) * p.u, clay if been[inside[i]] else cream, 1.0 if vis[i] else 0.42, 1.5 * p.u * math.sin(T * 2 + inside[i]))
    fixtures(p, L, D, [0, 500, 1000, 1500, 2000], f"{L / 1000:.1f} km", T)
    p.boat((0.14 * L, 0.88 * L, 0), 18, T)
    title(p, "Who gets to be a cloud?", str(d["small"]), str(d["note"]).split("|"))
    t = np.interp(u, np.arange(nt), d["t"]); clock(p, t - d["t"][0])
    k = len(been)
    corner(p, [("balloons released", f"{k:,}"), ("have climbed past 500 m", f"{100 * (top > 500).mean():.0f}%"), ("have been in a cloud", f"{100 * been.mean():.0f}%")], size=28)
    return B.finish(pg, p.onto(img), n)


def main():
    a = argparse.ArgumentParser()
    a.add_argument("film", choices=("block", "balloons", "join")); a.add_argument("out"); a.add_argument("data", nargs="?")
    a.add_argument("--part", default="0/1"); a.add_argument("--still", type=int, nargs="*"); a.add_argument("--seconds", type=float); a.add_argument("--crf", type=int, default=20)
    o = a.parse_args()
    if o.film == "join":
        ff = os.environ.get("FFMPEG") or __import__("imageio_ffmpeg").get_ffmpeg_exe()
        return subprocess.run([ff, "-y", "-loglevel", "error", "-framerate", str(FPS), "-i", o.out + "_frames/%05d.jpg", "-c:v", "libx264", "-preset", "slow", "-crf", str(o.crf),
                               "-pix_fmt", "yuv420p", "-movflags", "+faststart", o.out + ".mp4"], check=True)
    d = dict(np.load(o.data)); film = {"block": block, "balloons": balloons}[o.film]
    N = int((o.seconds or {"block": 26, "balloons": 34}[o.film]) * FPS)
    pg = B.Paper(W, H)
    if o.still is not None:
        for n in o.still: Image.fromarray(film(d, n, N, pg)).save(f"{o.out}_{n:04d}.png")
        return
    os.makedirs(o.out + "_frames", exist_ok=True)
    i, k = (int(v) for v in o.part.split("/"))
    for n in range(i, N, k):
        q = f"{o.out}_frames/{n:05d}.jpg"
        if os.path.exists(q): continue
        Image.fromarray(film(d, n, N, pg)).save(q + ".tmp", "JPEG", quality=96, subsampling=0); os.rename(q + ".tmp", q)


if __name__ == "__main__":
    main()
