#!/usr/bin/env python3
"""Checks that the samples of a case are complete, before its snapshots are deleted.

  check_samples.py CASE_DIR [--first 36030 --last 39600 --every 30] [--samples DIR] [--list FILE]

For one chunk of the hour give its own first and last time. Every time of the sequence must be there exactly once,
as a parcel file, as a snapshot and as a sample, and no other time between them. Each sample must
  - have all arrays, one value per parcel, all finite, and be newer than its snapshot;
  - hold the positions of its parcel file bit for bit (same parcels, same order);
  - follow from the sample before: the change of height must agree with w (if the order changed it would not).
The sample before the first is used too if it exists, so that chunks are tied together.

Only if all of this holds, --list writes the names of the snapshots that are no longer needed, and the exit code is 0.
Nothing is deleted here. Snapshots at the same time are an error: look at them, do not choose by name.
"""
import argparse
import glob
import os
import sys

import netCDF4
import numpy as np

from sample import read_parcels

ARRAYS = ("x", "y", "z", "w", "b", "vb", "vl", "vn", "db", "dbm", "shell")


def parcel_time(path):
    with open(path, "rb") as f:
        return float(np.frombuffer(f.read(24)[16:], "<f8")[0])


def snapshot_time(path):
    with netCDF4.Dataset(path) as d:
        return float(d["time"][0])


def sample_time(path):
    with np.load(path) as f:
        return float(f["time"])


def match(kind, paths, when, want, errors):
    """the one file for each wanted time; everything else inside the interval is an error"""
    found = {}
    for p in paths:
        try:
            t = when(p)
        except Exception as e:
            errors.append(f"{kind} {p} cannot be read: {e}")
            continue
        if not want[0]-0.51 < t < want[-1]+0.51:
            continue
        i = int(np.abs(want-t).argmin())
        if abs(want[i]-t) >= 0.51:
            errors.append(f"{kind} {p} at {t} s is not a time of the sequence")
        elif i in found:
            errors.append(f"{kind} twice at {want[i]:.0f} s: {found[i]} and {p}")
        else:
            found[i] = p
    missing = [f"{want[i]:.0f}" for i in range(len(want)) if i not in found]
    if missing:
        errors.append(f"{kind}: {len(missing)} of {len(want)} times missing: {' '.join(missing[:20])}")
    return found


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case")
    ap.add_argument("--first", type=float, default=36030.0); ap.add_argument("--last", type=float, default=39600.0)
    ap.add_argument("--every", type=float, default=30.0)
    ap.add_argument("--samples", help="CASE_DIR/samples"); ap.add_argument("--list", help="file for the names of the snapshots")
    a = ap.parse_args()
    if a.list and os.path.exists(a.list):
        os.remove(a.list)        # never leave an old list behind a failed check
    where = a.samples or os.path.join(a.case, "samples")
    n = round((a.last-a.first)/a.every)+1
    want = a.first+a.every*np.arange(n)
    if n < 1 or abs(want[-1]-a.last) > 1e-6:
        raise SystemExit("--last is not a whole number of steps after --first")
    errors = []
    parcels = match("parcels", sorted(glob.glob(f"{a.case}/out/parcels_*.bin")), parcel_time, want, errors)
    shots = match("snapshot", sorted(glob.glob(f"{a.case}/out/cm1out_[0-9]*.nc")), snapshot_time, want, errors)
    files = sorted(f for f in glob.glob(f"{where}/*.npz") if not f.endswith(".tmp.npz"))
    samples = match("sample", files, sample_time, want, errors)

    before, worst = None, 0.0
    for p in files:              # the end of the chunk before, if there is one
        try:
            if abs(sample_time(p)-(a.first-a.every)) < 0.51:
                with np.load(p) as f:
                    before = f["z"], f["w"]
        except Exception:
            pass
    tied = before is not None
    count = None
    for i in range(n):
        if i not in samples or i not in parcels:
            before = None
            continue
        p = samples[i]
        try:
            with np.load(p) as f:
                lack = [v for v in ARRAYS if v not in f.files]
                d = {v: f[v] for v in ARRAYS if v in f.files}
            _, pos = read_parcels(parcels[i])
        except (Exception, SystemExit) as e:
            errors.append(f"{p} or {parcels[i]} cannot be read: {e}")
            before = None
            continue
        size = pos.shape[1]
        count = count or size
        if size != count:
            errors.append(f"{parcels[i]} has {size} parcels, the first one {count}")
        bad = [v for v, x in d.items() if x.shape != (size,)]
        if lack or bad:
            errors.append(f"{p}: missing {lack}, wrong size {bad}")
            before = None
            continue
        bad = [v for v, x in d.items() if not np.isfinite(x).all()]
        if bad:
            errors.append(f"{p}: values that are not finite in {bad}")
        if not all(np.array_equal(d[v], pos[j]) for j, v in enumerate("xyz")):
            errors.append(f"{p}: positions differ from {parcels[i]}")
        if i in shots and os.path.getmtime(p) < os.path.getmtime(shots[i]):
            errors.append(f"{p} is older than {shots[i]}")
        if before is not None and before[0].shape == d["z"].shape:
            dz = d["z"].astype(float)-before[0]
            rest = np.sqrt(np.mean((dz-0.5*a.every*(d["w"].astype(float)+before[1]))**2))/max(np.sqrt(np.mean(dz**2)), 1e-30)
            worst = max(worst, rest)
            if not rest < 0.7:
                errors.append(f"{p}: the change of height since the last sample does not follow w (misfit {rest:.2f})")
        before = d["z"], d["w"]

    print(f"{a.case}: {want[0]:.0f} to {want[-1]:.0f} s every {a.every:.0f} s, {n} times; {len(parcels)} parcel files, {len(shots)} snapshots, {len(samples)} samples; "
          f"{count or 0} parcels; worst misfit of dz and w {worst:.2f}; {'tied' if tied else 'not tied'} to a sample before the first")
    for e in errors:
        print("  FAILED", e)
    if errors:
        print("NOT COMPLETE: keep all snapshots")
        return 1
    if a.list:
        with open(a.list+".tmp", "w") as f:
            f.write("".join(os.path.abspath(shots[i])+"\n" for i in range(n)))
        os.replace(a.list+".tmp", a.list)
    print("COMPLETE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
