#!/usr/bin/env python3
"""find_snapshot.py OUT_DIR PARCELS.bin: the cm1out file of the same time as a parcel file"""
import glob
import sys

import netCDF4
import numpy as np

with open(sys.argv[2], "rb") as f:
    t = np.frombuffer(f.read(24)[16:], "<f8")[0]
for p in sorted(glob.glob(sys.argv[1]+"/cm1out_[0-9]*.nc")):
    with netCDF4.Dataset(p) as d:
        if abs(float(d["time"][0])-t) < 0.51:
            print(p)
            sys.exit(0)
sys.exit(1)
