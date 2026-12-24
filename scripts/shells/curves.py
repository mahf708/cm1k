#!/usr/bin/env python3
"""The mean curves of many runs in one small text file, for plot_shells.py.

  curves.py OUT.json RUN.npz ...      files of budget.py, named SEASON_GRID_MEMBER.npz (wet_100m_m0.npz, dry_100m_m0_theta.npz)

Per run, mask and kind of shell: number of parcels and clouds, and the mean over parcels of w and of each energy at
21 points of the descent.
"""
import json
import os
import sys

import numpy as np

KEEP = ("w", "ke", "ke_sum", "ke_b", "ke_vb", "ke_beff", "ke_vl", "ke_vn")


def main():
    out = {}
    at = np.round(np.linspace(0, 99, 21)).astype(int)
    for path in sys.argv[2:]:
        name = os.path.basename(path)[:-4]
        if len(name.split("_")) < 3 or name.split("_")[0] not in ("wet", "dry"):
            raise SystemExit(f"{path}: the name should be like wet_100m_m0.npz")
        f = np.load(path)
        run = {}
        for mask in ("authors", "m200", "m400"):
            for kind in ("deep", "congestus", "all"):
                tag = f"{mask}_{kind}"
                if tag+"_w" not in f.files:
                    continue
                run[tag] = {"parcels": len(f[tag+"_parcels"]), "clouds": int(f[tag+"_cloud"].max())+1,
                            **{n: [round(float(x), 4) for x in f[f"{tag}_{n}"][at]] for n in KEEP}}
        out[name] = run
    with open(sys.argv[1], "w") as g:
        json.dump({"descent": [round(i/99, 4) for i in at], "runs": out}, g, separators=(",", ":"))
    print(f"{len(out)} runs, {os.path.getsize(sys.argv[1])} bytes")


if __name__ == "__main__":
    main()
