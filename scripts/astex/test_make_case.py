#!/usr/bin/env python3
"""Tests of make_case.py on a made-up input file with the variables of astex_input_v5.nc."""
import pathlib, re, subprocess, sys, tempfile
try:
    import numpy as np
    from scipy.io import netcdf_file
except ImportError:
    print("SKIPPED: needs numpy and scipy"); sys.exit(77)
script = pathlib.Path(__file__).with_name("make_case.py")
failed = 0
def check(what, ok):
    global failed
    if not ok: failed += 1; print("FAILED " + what)
def near(a, b, tol=1e-6): return np.allclose(np.asarray(a, float), np.asarray(b, float), rtol=0, atol=tol)

t = np.arange(5)*3600.0
z = np.array([5.0, 600.0, 650.0, 1590.0, 5000.0, 40000.0])
faces = np.r_[np.arange(0, 2400, 100.0), 2400.0, 2700.0, 3000.0]
D = 5e-6 - 1e-6*t/3600
def make(path, epoch="Time since 13 June 1992, 0 UTC", **change):
    f = netcdf_file(path, "w")
    for n, s in (("time", len(t)), ("lev", len(z)), ("zh", len(faces))): f.createDimension(n, s)
    w = -np.minimum(z, 1600.0)[:, None]*D
    w[0] = w[-1] = 0
    v = dict(time=t, height=z, zh=faces, thetal=[288.0, 288, 293, 299, 310, 900], qt=[.01, .01, .009, .006, .001, 0], u=[-1.0]*6, v=[-10.0]*6, w=w, div=D,
             ug=-2 - t/3600, vg=-10 + t/3600, ufa=-3 - t/3600, vfa=-9 + t/3600, Tg=290 + t/3600, Ps=0*t + 102900.0, lat=0*t + 30, lon=0*t - 25)
    v.update(change)
    for n, x in v.items():
        x = np.asarray(x, float)
        dims = ("lev", "time") if x.ndim == 2 else ("time",) if len(x) == len(t) else ("zh",) if len(x) == len(faces) else ("lev",)
        q = f.createVariable(n, "d", dims); q[:] = x
        if n == "time": q.long_name = epoch
    f.close()
def run(d, *args, ok=True):
    r = subprocess.run([sys.executable, script, d/"in.nc", d/"out", *args], capture_output=True, text=True)
    check(f"{args}: exit status {r.returncode}\n{r.stdout}{r.stderr}", (r.returncode == 0) == ok and "Traceback" not in r.stderr)
def profiles(path):
    w = path.read_text().splitlines()
    nz, nt = map(int, w[1].split())
    x = np.array([[list(map(float, r.split())) for r in w[4 + n*(nz + 1):3 + (n + 1)*(nz + 1)]] for n in range(nt)])
    return [float(w[3 + n*(nz + 1)]) for n in range(nt)], x[0, :, 0], x[:, :, 1:]

with tempfile.TemporaryDirectory() as tmp:
    d = pathlib.Path(tmp); o = d/"out"
    make(d/"in.nc")
    run(d, "--hours", "2.5", "--nx", "64", "irain=1")
    times, zl, x = profiles(o/"lsforce_tv.dat")
    now = np.array([0, 1, 2, 2.5]); fine = np.array(times)/3600; hour = np.array([0, 0, 1, 1, 2, 2, 2])      # ug, vg hold for an hour
    check("times", near(times, [0, 3599, 3600, 7199, 7200, 8999, 9000])); check("top above the lid", zl[0] == 0 and zl[-1] > faces[-1])
    check("subsidence", near(x[..., 0], -(5e-6 - 1e-6*fine)[:, None]*np.minimum(zl, 1600), 1e-9))
    check("no advection", (x[..., 1:5] == 0).all())
    check("geostrophic wind", near(x[..., 5], (-2 - hour)[:, None]*np.ones(len(zl))) and near(x[..., 6], (-10 + hour)[:, None]*np.ones(len(zl))))
    _, zn, y = profiles(o/"lsnudge_tv.dat"); _, zr, r = profiles(o/"lsnudge_tv_rate.dat")
    check("wind targets", near(y[..., 2], (-3 - now)[:, None]*np.ones(len(zn))) and near(y[..., 3], (-9 + now)[:, None]*np.ones(len(zn))))
    check("nudging of the wind above 2400 m only", (r[0, zr <= 2400] == 0).all() and (r[0, :, :2] == 0).all() and near(r[0, -1, 2:], 1/600, 1e-9))
    s = [list(map(float, l.split())) for l in (o/"input_sounding").read_text().splitlines()]
    check("sounding", near(s[0], [1029.0, 288.0, 10.10101], 1e-5) and near(s[1:], np.c_[z, [288, 288, 293, 299, 310, 900], 1000*np.array([.01/.99, .01/.99, .009/.991, .006/.994, .001/.999, 0]), [-1]*6, [-10]*6], 1e-4))
    check("levels", near(np.loadtxt(o/"input_grid_z"), faces))
    check("sst", near([list(map(float, l.split())) for l in (o/"sst_tv.dat").read_text().splitlines()[3:]], np.c_[3600*now, 290 + now]))
    check("surface pressure", near([list(map(float, l.split())) for l in (o/"ps_tv.dat").read_text().splitlines()[3:]], np.c_[3600*now, 0*now + 102900]))
    n = (o/"namelist.input").read_text()
    value = lambda k: re.search(rf"(?<!\w){k} = ([^,]*),", n).group(1)
    check("namelist", [value(k) for k in ("nx", "ny", "nz", "irain", "do_ps_tv")] == ["64", "64", str(len(faces) - 1), "1", ".true."] and near([float(value(k)) for k in ("timax", "fcor", "tsk0")], [9000, 7.2921e-5, 290], 1e-9))
    run(d, "--hours", "9", ok=False); run(d, "irian=1", ok=False)
    make(d/"in.nc", epoch="Time since 12 June 1992, 0 UTC"); run(d, "--hours", "2", ok=False)
    make(d/"in.nc", div=2*D); run(d, "--hours", "2", ok=False)
print("make_case.py: " + (f"{failed} checks failed" if failed else "all checks passed"))
sys.exit(1 if failed else 0)
