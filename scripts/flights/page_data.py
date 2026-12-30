#!/usr/bin/env python3
"""Data for the flight page from 3-d snapshots of cm1k (u, v, w, qc), one file per model time.

page_data.py OUT FILE... [--name TEXT] [--minutes 10] [--part I/N]
Cloud water is averaged to 512 x 512 columns and twice the level spacing between Z0 and Z1; the wind to 64 x 64 x 32 blocks up to WTOP, relative to the moving grid.
Run all parts, then once more with --finish: it writes clouds.json and series.json and checks the times.
"""
import argparse, base64, glob, gzip, json, os
import numpy as np
import netCDF4

Z0, Z1, WTOP, GKG, STEP = 480.0, 3040.0, 3200.0, 4.0, 0.1   # GKG: cloud water at the count 255


def coarse(a, f):
    s = a.shape; return a.reshape(s[0] // f[0], f[0], s[1] // f[1], f[1], s[2] // f[2], f[2]).mean((1, 3, 5))


p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("out"); p.add_argument("files", nargs="+"); p.add_argument("--name", default="RICO"); p.add_argument("--minutes", type=float, default=10); p.add_argument("--part", default="0/1"); p.add_argument("--finish", action="store_true")
o = p.parse_args(); os.makedirs(o.out, exist_ok=True); files = sorted(o.files); part, parts = map(int, o.part.split("/"))
b64 = lambda a: base64.b64encode(gzip.compress(a.tobytes(), 9)).decode()
with netCDF4.Dataset(files[0]) as d:
    km = lambda v: 1000.0 if d[v].units.startswith("k") else 1.0
    z, x = np.asarray(d["zh"][:], float) * km("zh"), np.asarray(d["xh"][:], float) * km("xh")
dz, dx, n = z[1] - z[0], x[1] - x[0], len(x)
k0, k1, kw = round(Z0 / dz), round(Z1 / dz), round(WTOP / dz)
if not o.finish:
    for i, f in enumerate(files):
        if i % parts != part: continue
        with netCDF4.Dataset(f) as d:
            d.set_auto_mask(False); t = float(np.ravel(d["time"][:])[0])
            q = coarse(np.asarray(d["qc"][0, k0:k1], "f4") * 1000, (2, n // 512, n // 512))
            w = np.asarray(d["w"][0, :kw + 1], "f4"); w = .5 * (w[1:] + w[:-1]); u, v = np.asarray(d["u"][0, :kw, :, :n], "f4"), np.asarray(d["v"][0, :kw, :n], "f4")
        over = q.max(); q = np.clip(np.round(q / GKG * 255), 0, 255).astype("u1"); g = (kw // 32, n // 64, n // 64)
        wind = np.clip(np.round(np.stack([coarse(a, g) for a in (u, v, w)], -1) / STEP) + 128, 0, 255).astype("u1")
        json.dump(dict(t=t, qc=b64(q), wind=b64(wind)), open(f"{o.out}/c512_{i:02d}.json", "w")); print(i, t, "max qc", over, "wind counts", wind.min(), wind.max(), flush=True)
else:
    t = [json.load(open(f"{o.out}/c512_{i:02d}.json"))["t"] for i in range(len(files))]; dt = t[1] - t[0]
    if np.abs(np.diff(t) - dt).max() > .5: raise SystemExit("times are not evenly spaced")
    size = dict(file="c512", nx=512, ny=512, nz=(k1 - k0) // 2)
    json.dump(dict(name=o.name, minutes=o.minutes, box=n * dx, z0=k0 * dz, z1=k1 * dz, ext=.18, large=size, small=size), open(f"{o.out}/clouds.json", "w"))
    json.dump(dict(t0=t[0], dt=dt, n=len(t), gkg512=GKG / 255, gkg256=GKG / 255, wind_step=STEP), open(f"{o.out}/series.json", "w"))
    print(len(t), "times,", sum(os.path.getsize(f) for f in glob.glob(o.out + "/*")) / 1e6, "MB")
