#!/usr/bin/env python3
"""What Figs. 3 and 11 to 12 of Khairoutdinov et al. (2009) need from the snapshots of a GATE run.

  gate_stats.py RUN/out OUT.npz [--from HOUR]

For every snapshot, profiles over the domain: cloud fraction, updraft cores (cloudy, w > 1 m/s), downdraft cores (w < -1 m/s), and the cover: the
fraction of columns with a cloudy point. A point is cloudy with qc+qi > min(1e-5 kg/kg, 1% of saturation over water), the rule of SAM as far as we
know; the paper does not give one. A second set with 1e-5 everywhere tells how much depends on it.
"""
import argparse
import pathlib
import netCDF4
import numpy as np


def saturation(p, t):
    es = 611.2*np.exp(17.67*(t - 273.15)/(t - 29.65))
    return np.where(p > 2*es, 0.622*es/np.maximum(p - es, 1.0), 1.0)


def snapshot(path):
    with netCDF4.Dataset(path) as d:
        get = lambda k: np.asarray(d[k][0], dtype=np.float32)
        z = np.asarray(d["zh"][:], dtype=float)
        z = z*1000.0 if z.max() < 100 else z
        qn, qv, w = get("qc") + get("qi"), get("qv"), get("w_zh")
        prs = get("prs")
        limit = np.minimum(1.0e-5, 0.01*saturation(prs, get("th")*(prs/1.0e5)**(287.04/1005.7)))
        axes, out = (1, 2), dict(z=z, time=float(d["time"][0])/3600.0)
        for name, cloudy in (("sam", qn > limit), ("fixed", qn > 1.0e-5)):
            out["cf_" + name], out["cover_" + name] = cloudy.mean(axes), cloudy.any(0).mean()
            excess = qv + qn
            excess -= excess.mean(axes, keepdims=True)
            for core, mask in (("up", cloudy & (w > 1.0)), ("down", w < -1.0)):
                n = mask.sum(axes)
                mean = lambda x: np.where(n > 0, np.where(mask, x, 0).sum(axes)/np.maximum(n, 1), np.nan)
                out[f"{core}_frac_{name}"], out[f"{core}_w_{name}"], out[f"{core}_dqt_{name}"] = n/mask[0].size, mean(w), mean(excess)
        return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", type=pathlib.Path)
    ap.add_argument("npz", type=pathlib.Path)
    ap.add_argument("--from", dest="start", type=float, default=0.0)
    a = ap.parse_args()
    rows = []
    for f in sorted(a.out.glob("cm1out_[0-9]*.nc")):
        with netCDF4.Dataset(f) as d:
            if float(d["time"][0])/3600.0 < a.start - 1e-3:
                continue
        rows.append(snapshot(f))
        print(f.name, "%.2f h, cover %.3f (1e-5: %.3f)" % (rows[-1]["time"], rows[-1]["cover_sam"], rows[-1]["cover_fixed"]), flush=True)
    if not rows:
        raise SystemExit(f"no snapshots in {a.out}")
    np.savez_compressed(a.npz, **{k: rows[0][k] if k == "z" else np.array([r[k] for r in rows]) for k in rows[0]})


if __name__ == "__main__":
    main()
