#!/usr/bin/env python3
"""Cost of a production day from the result lines of the scaling jobs (jobs/common.sh, run()).

estimate.py LOG... : table of the runs, then wall time and node-hours per simulated day.
Assumptions, all printed: cloudy steps cost CLOUDY times a clear step and a cloudy radiation
call RAD_CLOUDY times a clear one (hour 6 of grid A on 512 GCDs, s6.sh, against A_512_new of s5.sh), radiation every DTRAD s,
a snapshot every hour and a restart file every 6 hours at the rates measured on 8 and 128 nodes (rate()).
"""
import math, re, sys
CLOUDY, RAD_CLOUDY, DTRAD, PER_NODE = (0.2406 - 0.8687/150)/0.185, 0.8687/0.6447, 300.0, 8
BYTES = {"snapshot": 413.4e9/(5000*5000*164), "restart": 465.3e9/(5000*5000*164)}   # per point, measured
LINE = re.compile(r"^(\w+): (\d+) x (\d+), (\d+) GCDs, rc=0, .*?\| ([\d.]+) s/step, [\d.e+]+ point-steps/s \| radiation: (\d+) calls of ([\d.]+) s, ([\d.]+) s on")

def rate(nodes):
    """GB/s to one file: 10 on 8 nodes (32 stripes), 85 on 128 nodes (128 stripes; the slowest of three files). In proportion to the nodes
    below 8, linear between, constant above 128 (not measured there)."""
    if nodes <= 8: return 10.0*nodes/8
    return 10.0 + 75.0*(min(nodes, 128) - 8)/120

def day(points, dt, step, rad, gbs):
    """Seconds of computing and of files per simulated day."""
    return 86400/dt*step*CLOUDY + 86400/DTRAD*rad*RAD_CLOUDY, (24*BYTES["snapshot"] + 4*BYTES["restart"])*points/(gbs*1e9)

def grid(label, nx, ny):
    if label[0] == "D" and nx == ny == 20000: return "D", 800, 0.5
    if label[0] in "BC" and nx == ny == 10000: return label[0], (400 if label[0] == "C" else 164), 1.0
    return ("A" if nx == ny == 5000 and label.startswith("A") else "weak"), 164, (3.0 if label.endswith("dt3") else 2.0)

def steps_of(path, label, default=60):
    """Steps of the run, from the job script's own log of that run."""
    import glob, os
    job = re.search(r"(\w+)\.(\d+)\.log$", path)
    for f in glob.glob(os.path.join(os.path.dirname(path), "..", "runs", f"{job[1]}.{job[2]}", label + ".log")):
        m = re.search(r"finished at step (\d+)", open(f).read())
        if m: return int(m[1])
    return default

def main(paths):
    rows = []
    for p in paths:
        for line in open(p):
            m = LINE.match(line)
            if not m or m[1].startswith(("mem", "io", "cloudy", "read", "straight")) or m[1].endswith("_old"): continue
            label, nx, ny, n, s, calls, rad = m[1], int(m[2]), int(m[3]), int(m[4]), float(m[5]), int(m[6]), float(m[8])
            g, nz, dt = grid(label, nx, ny)
            step = s - (calls - 1)*rad/steps_of(p, label)     # one call is part of the initial state
            rows.append((g, n, label, nx, ny, nz, dt, step, rad))
    rows.sort(key=lambda r: (r[0], r[1]))
    print(f"{'run':12} {'GCDs':>5} {'nodes':>5} {'Mpts/GCD':>8} {'s/step':>7} {'radiation':>9} {'Mpt-steps/s/GCD':>15}")
    for g, n, label, nx, ny, nz, dt, step, rad in rows:
        pts = nx*ny*nz/n
        print(f"{label:12} {n:5} {max(1, n//PER_NODE):5} {pts/1e6:8.1f} {step:7.3f} {rad:9.2f} {pts/step/1e6:15.1f}")
    print(f"\nPer simulated day: cloudy steps x {CLOUDY:.2f}, radiation calls x {RAD_CLOUDY:.2f}, radiation every {DTRAD:.0f} s, hourly snapshots and 6-hourly restarts")
    print(f"{'grid':4} {'nodes':>5} {'dt':>4} {'hours':>6} {'node-hours':>10} {'of it files':>11} {'parallel efficiency':>19}")
    first = {}
    for g, n, label, nx, ny, nz, dt, step, rad in rows:
        if g == "weak": continue
        nodes = n/PER_NODE
        compute, files = day(nx*ny*nz, dt, step, rad, rate(nodes))
        h = (compute + files)/3600
        base = first.setdefault(g, compute*n)
        print(f"{g:4} {nodes:5.0f} {dt:4.1f} {h:6.1f} {h*nodes:10.0f} {files/(compute+files):11.0%} {base/(compute*n):19.0%}")

def a100():
    """A100s from grid A on 64 of them (16 Perlmutter nodes, 60 steps with 2 radiation calls in the timing), without files. B and C at the same
    points per GPU, assuming that the weak scaling stays flat as on Frontier."""
    print("\nPerlmutter, from 64 A100 (measured for A, projected for B and C): 64 M points per GPU, no files")
    for name, total, rad in (("with PR 16", 0.8425, 2.8288),):
        step = total - 2*rad/60
        for g, pts, dt in (("A", 5000*5000*164, 2.0), ("B", 10000*10000*164, 1.0), ("C", 10000*10000*400, 1.0)):
            gpus = pts/(625*625*164); nodes = math.ceil(gpus/4)
            h = day(pts, dt, step, rad, 1.0)[0]/3600*gpus/4/nodes
            print(f"{name:13} {g} {nodes:4} nodes  {h:5.1f} h  {h*nodes:6.0f} node-hours")

if __name__ == "__main__":
    main(sys.argv[1:]); a100()
