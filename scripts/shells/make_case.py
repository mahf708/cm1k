#!/usr/bin/env python3
"""Run directory for the wet or dry season of Mulhern et al. (2026), from their own files.

  make_case.py DIR wet|dry [--dx 100] [--part spinup|hour] [name=value ...]

Downloads their namelist and soundings (figshare 30032242; no licence is stated there, so they are not in this
repository) to DIR/../setup unless they are there, checks their md5, and writes DIR/namelist.input, input_sounding and
lsnudge_0001.dat (not in their archive; the paper says that the vapour is nudged to the first profile).

What differs from their namelist, besides the grid spacing:
  spinup  0 to 10 h: a snapshot every hour, no parcels
  hour    10 to 11 h: from a restart file at 36000 s, snapshots and parcels every 30 s, 121 of them
  fix_clip_water = 0, as the Fortran of the paper (Morrison's clipping makes water, issue 41)
  cfl_sum = 0: the time step rule of CM1, with which the runs of report 22 were made
  nudging above 3900 m, which is their hard-coded level 40 at 100 m, at every grid spacing
  parcels every 500 m from edge to edge and every 100 m from 1.5 to 15 km, at the start of the hour. Their text has these
  distances "across the entire domain" and starts them with the run; their archived count (201 x 201 x 136) covers a quarter of it
"""
import argparse
import hashlib
import json
import pathlib
import re
import urllib.request

FILES = {"CM1_namelist.input": "8829116177d483afe624a215c3c5befa", "dry_season_CM1_input_sounding": "5617002cdf8e050b369c4aa0ad4d0797",
         "wet_season_CM1_input_sounding": "dbe871aac6e549321215ca38bdd9c878"}


def fetch(where):
    where.mkdir(parents=True, exist_ok=True)
    listing = None
    for name, md5 in FILES.items():
        p = where/name
        if not p.exists():
            if listing is None:
                with urllib.request.urlopen("https://api.figshare.com/v2/articles/30032242", timeout=60) as r:
                    listing = {f["name"]: f["download_url"] for f in json.load(r)["files"]}
            with urllib.request.urlopen(listing[name], timeout=120) as r:
                p.write_bytes(r.read())
        if hashlib.md5(p.read_bytes()).hexdigest() != md5:
            raise SystemExit(f"{p} is not the file that this script was written for")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dir", type=pathlib.Path); ap.add_argument("season", choices=("wet", "dry"))
    ap.add_argument("--dx", type=int, default=100); ap.add_argument("--part", choices=("spinup", "hour"), default="spinup")
    ap.add_argument("--setup", type=pathlib.Path)
    ap.add_argument("sets", nargs="*", metavar="name=value")
    a = ap.parse_intermixed_args()
    setup = a.setup or a.dir.parent/"setup"
    fetch(setup)
    n = 200000//a.dx
    new = {"nx": n, "ny": n, "nz": 20000//a.dx, "ppnode": 1, "dx": float(a.dx), "dy": float(a.dx), "dz": float(a.dx), "dtl": a.dx/100.0}
    if a.part == "spinup":
        new.update(timax=36000.0, tapfrq=3600.0, prclfrq=3600.0, statfrq=300.0, rstfrq=1800.0, iprcl=0)
    else:
        new.update(timax=39600.0, tapfrq=30.0, prclfrq=30.0, statfrq=30.0, rstfrq=600.0, iprcl=1)
    # only what sample.py reads
    for k in ("thpert", "prspert", "rho", "rhopert", "buoyancy", "upert", "vpert", "uinterp", "vinterp", "winterp", "basestate", "zh", "wbudget", "dbz"):
        new["output_"+k] = 0
    for k in ("th", "prs", "qv", "q", "u", "v", "w"):
        new["output_"+k] = 1
    new.update(s.split("=", 1) for s in a.sets)
    text = (setup/"CM1_namelist.input").read_text()
    extra = []
    for k, v in new.items():
        text, found = re.subn(rf"(?mi)^(\s*{k}\s*=)[^,\n]*,", rf"\g<1> {v},", text)
        if found != 1:
            extra.append((k, v))
    if extra:
        raise SystemExit(f"not in their namelist: {extra}")
    text, found = re.subn(r"(?mi)^(\s*&param2\s*)$", r"\1\n cfl_sum = 0.0,", text)
    if found != 1:
        raise SystemExit("no &param2 in their namelist")
    text = re.sub(r"(?mi)^(\s*output_q\s*=.*)$", r"\1\n output_q_ice = 1,", text, count=1)
    if not re.search(r"(?s)&nssl2mom_params[^&]*\n\s*/", text):
        text += "\n /\n"
    text += "\n &cm1k\n lsnudge_zmin = 3900.0,\n prcl_start = 36000.0,\n prcl_dxy = 500.0,\n prcl_dz = 100.0,\n prcl_z1 = 1500.0,\n prcl_z2 = 15000.0,\n fix_clip_water = 0,\n /\n"
    a.dir.mkdir(parents=True, exist_ok=True)
    (a.dir/"namelist.input").write_text(text)
    sounding = (setup/f"{a.season}_season_CM1_input_sounding").read_text()
    (a.dir/"input_sounding").write_text(sounding)
    rows = [r for r in sounding.splitlines() if r.split()]
    (a.dir/"lsnudge_0001.dat").write_text("time1 (s), time2 (s)\n 0.0 1.0e6\n\n z (m), theta (K), qv (g/kg), u (m/s), v (m/s)\n"+"\n".join(rows[1:])+"\n")


if __name__ == "__main__":
    main()
