#!/usr/bin/env python3
"""Tests of iop2cm1k.py on a made-up IOP file whose answers are known in closed form."""
import datetime as dt, pathlib, subprocess, sys, tempfile
try:
    import numpy as np
    from scipy.io import netcdf_file
except ImportError:
    print("SKIPPED: needs numpy and scipy"); sys.exit(77)
script = pathlib.Path(__file__).with_name("iop2cm1k.py")
G, RD, CP, P00 = 9.81, 287.04, 1005.7, 1.0e5
failed = checks = 0
def check(what, ok):
    global failed, checks
    checks += 1
    if not ok: failed += 1; print("FAILED " + what)
def near(a, b, tol): return np.allclose(np.asarray(a, float), np.asarray(b, float), rtol=0, atol=tol)

# dry and isothermal at 280 K: z = H ln(ps/p). Two levels lie below the ground
T0, PS = 280.0, 101000.0
H = RD*T0/G
lev = np.r_[np.linspace(5000, 97500, 38), 102000.0, 103000.0]          # top first, as in the library
def make(path, times=(0, 21600, 43200), drop=(), q=0.0, **change):
    nt, nz = len(times), len(lev)
    f = netcdf_file(path, "w")
    for n, s in (("time", nt), ("lev", nz), ("lat", 1), ("lon", 1)): f.createDimension(n, s)
    def put(name, dims, x, kind="d"):
        if name in drop: return
        f.createVariable(name, kind, dims)[...] = change.get(name, x)
    put("bdate", (), 20130721, "i"); put("tsec", ("time",), np.array(times)); put("lev", ("lev",), lev); put("lat", ("lat",), 28.0); put("lon", ("lon",), 225.0)
    s, c = ("time", "lat", "lon"), ("time", "lev", "lat", "lon")
    ramp = np.array(times).reshape(-1, 1, 1, 1)/21600.0                  # 0, 1, 2
    z = H*np.log(PS/lev).reshape(1, -1, 1, 1)
    put("Ps", s, PS); put("Tg", s, 290.0 + ramp[:, 0]); put("shflx", s, 10.0 + ramp[:, 0]); put("lhflx", s, 100.0)
    put("T", c, T0); put("q", c, q); put("u", c, -5.0 + z/1000 + ramp); put("v", c, 2.0)
    put("divT", c, -1e-5*(1 + ramp)); put("divq", c, 1e-8); put("divT3d", c, -3e-5); put("divq3d", c, 3e-8)
    put("omega", c, 0.05*(1 + ramp)*np.minimum(z, 2000.0)/2000.0)
    f.close()
def run(d, *args, ok=True):
    r = subprocess.run([sys.executable, script, d/"iop.nc", "--out", d/"out", *map(str, args)], capture_output=True, text=True)
    if (r.returncode == 0) != ok or "Traceback" in r.stderr: check(f"{args}: exit status {r.returncode}\n{r.stdout}{r.stderr}", False)
    return r.stdout + r.stderr
def profiles(path):
    w = path.read_text().splitlines()
    nz, nt = map(int, w[1].split())
    blocks = [w[3 + n*(nz + 1):3 + (n + 1)*(nz + 1)] for n in range(nt)]
    check(f"{path.name}: number of lines", len(w) == 3 + nt*(nz + 1))
    x = np.array([[list(map(float, r.split())) for r in b[1:]] for b in blocks])
    return w[2].split(), np.array([float(b[0]) for b in blocks]), x[0, :, 0], x[:, :, 1:]

with tempfile.TemporaryDirectory() as tmp:
    d = pathlib.Path(tmp); o = d/"out"
    make(d/"iop.nc")
    # the converter takes theta as constant below the lowest level: its heights are 1.4 m above H ln(ps/p), hence the tolerances
    # start between two times of the file: 3 h after the first; 6 h long
    (d/"base").write_text(" &param1\n timax = 1.0, dx = 50.0,\n /\n &param3\n fcor = 9.0,\n /\n")
    run(d, "--start", "2013-07-21T03:00", "--hours", 6, "--top", 4000, "--nudge-uv", 3, "--fluxes", "--geostrophic", "wind", "--namelist", d/"base")
    names, t, z, x = profiles(o/"lsforce_tv.dat")
    check("columns", names == "z wls thl_adv qt_adv u_adv v_adv ug vg".split())
    check("times", near(t, [0, 10800, 21600], 0)); check("heights", z[0] == 0 and z[-1] == 4000 and (np.diff(z) > 0).all())
    p = PS*np.exp(-z/H); rho = p/(RD*T0); s = np.array([0.5, 1.0, 1.5])      # ramp at the output times
    inner = (z > 600) & (np.abs(z - 2000) > 600)                         # between the levels linear is not exact; at 2 km a kink
    for n in range(3):
        check("subsidence", np.allclose(x[n, inner, 0], (-0.05*(1 + s[n])*np.minimum(z, 2000)/2000/(rho*G))[inner], rtol=4e-3))
        check("theta advection", np.allclose(x[n, inner, 1], (-1e-5*(1 + s[n])/(p/P00)**(RD/CP))[inner], rtol=1e-3))
        check("vapour advection", near(x[n, :, 2], 1e-8, 1e-14))
        check("geostrophic wind", near(x[n, z > 400, 5], (-5 + z/1000 + s[n])[z > 400], 2e-3) and near(x[n, :, 6], 2, 1e-9))
    check("no subsidence at the ground", (x[:, 0, 0] == 0).all())
    names, t, z, x = profiles(o/"lsnudge_tv.dat")
    check("targets", names == "z th qv u v".split() and near(x[1, z > 400, 2], (-4 + z/1000)[z > 400], 2e-3))
    names, t, z, x = profiles(o/"lsnudge_tv_rate.dat")
    check("rates", len(t) == 1 and (x[0, :, :2] == 0).all() and near(x[0, :, 2:], 1/10800, 1e-11))
    w = (o/"sst_tv.dat").read_text().split("\n")
    check("SST", w[1] == "3" and w[2] == "t tsk" and near(w[3].split(), [0, 290.5], 1e-6) and near(w[5].split(), [21600, 291.5], 1e-6))
    w = (o/"sfcflux_tv.dat").read_text().split("\n")
    check("fluxes", w[2] == "t shflx lhflx" and near(w[4].split(), [10800, 11, 100], 1e-6))
    rows = [list(map(float, r.split())) for r in (o/"input_sounding").read_text().splitlines()]
    check("surface of the sounding", near(rows[0][0], 1010, 1e-6) and near(rows[0][1], T0*(P00/97500)**(RD/CP), 1e-3))
    s = np.array(rows[1:])
    zl = H*np.log(PS/lev[::-1][2:])
    check("levels below the ground are left out", len(s) == 38 and near(s[:, 0], zl + 1.43, 0.1))
    check("wind of the sounding", near(s[:, 3], -4.5 + zl/1000, 2e-3))
    nml = (o/"namelist.input").read_text()
    check("namelist", nml.index("timax = 1.0") < nml.index("timax = 21600.0") and "ctrlon = -135.000" in nml and "hour = 3, minute = 0" in nml and "do_sfcflux_tv = .true." in nml)
    check("Coriolis", f"fcor = {2*7.2921e-5*np.sin(np.radians(28)):.6e}" in nml)
    # surface pressure and a moving column, across 180 degrees
    (d/"track").write_text("# UTC lat lon\n2013-07-21T00:00 30.0 179.0\n2013-07-21T06:00Z 28.0 -179.0  # read off a map\n2013-07-21T12:00 26.0 -177.0\n")
    run(d, "--start", "2013-07-21T03:00", "--hours", 6, "--top", 4000, "--surface-pressure", "--track", d/"track")
    w = (o/"ps_tv.dat").read_text().split("\n")
    check("surface pressure", w[1:3] == ["3", "t ps"] and near(w[4].split(), [10800, PS], 1e-6))
    w = (o/"sun_tv.dat").read_text().split("\n")
    check("track", w[1:3] == ["3", "t lat lon"] and near([r.split() for r in w[3:6]], [[0, 29, 180], [10800, 28, 181], [21600, 27, 182]], 1e-6))
    check("cm1k's switches", "do_ps_tv = .true., do_sun_tv = .true." in (o/"iop.nml").read_text())
    (d/"track").write_text("2013-07-21T00:00 30.0 179.0\n2013-07-21T06:00 28.0 181.0\n")
    check("track too short", "the file covers" in run(d, "--start", "2013-07-21T03:00", "--hours", 6, "--top", 4000, "--track", d/"track", ok=False))
    # total advection has no subsidence; steady; extra cooling
    (d/"cool").write_text("0 -1.0\n1000 -2.0\n")
    run(d, "--hours", 48, "--steady", "--top", 4000, "--advection", "total", "--extra", d/"cool")
    _, t, z, x = profiles(o/"lsforce_tv.dat")
    want = -3e-5/(PS*np.exp(-z/H)/P00)**(RD/CP) - np.interp(z, [0, 1000], [1, 2])/86400
    check("total advection and extra cooling", (x[:, :, 0] == 0).all() and np.allclose(x[0, z > 600, 1], want[z > 600], rtol=1e-3))
    check("steady", near(t, [0, 172800], 0) and (x[0] == x[1]).all())
    check("no Coriolis force", "fcor = 0.0" in (o/"iop.nml").read_text() and (x[:, :, 5:] == 0).all())
    # moist: mixing ratio, and heights from the virtual temperature
    make(d/"iop.nc", q=0.01)
    run(d, "--hours", 6, "--top", 4000)
    s = np.loadtxt((o/"input_sounding").read_text().splitlines()[1:])
    check("mixing ratio", near(s[:, 2], 1000*0.01/0.99, 1e-3))
    check("virtual temperature", np.allclose(s[:, 0], zl*(1 + (461.5/RD - 1)*0.01), atol=12.0))
    check("vapour tendency", near(profiles(o/"lsforce_tv.dat")[3][0, :, 2], 1e-8/0.99**2, 1e-14))
    # cloud water of the file: theta_l and total water. 1 g/kg at every level
    make(d/"iop.nc", q=0.01)
    f = netcdf_file(d/"iop.nc", "a"); f.createVariable("CLDLIQ", "d", ("time", "lev", "lat", "lon"))[:] = 0.001; f.close()
    run(d, "--hours", 6, "--top", 4000)
    l = np.loadtxt((o/"input_sounding").read_text().splitlines()[1:])
    check("total water", near(l[:, 2], 1000*0.011/0.99, 1e-3) and "snd_thl_qt = 1" in (o/"iop.nml").read_text())
    check("theta_l", np.allclose(l[:, 1], s[:, 1]*(1 - 2.501e6*0.001/0.99/(CP*T0)), atol=1e-3))
    # a fill value given as text, a level without pressure, as in DYCOMSrf01
    make(d/"iop.nc", lev=np.r_[0.0, lev[1:]])
    f = netcdf_file(d/"iop.nc", "a"); f.variables["T"].missing_value = "-9999.f"; f.close()
    run(d, "--hours", 6, "--top", 4000, "--liquid")
    check("level at p = 0", "inf" not in (o/"input_sounding").read_text() and "snd_thl_qt = 1" in (o/"iop.nml").read_text())
    # what must stop
    for what, make_args, args, message in (
        ("too long", {}, ("--hours", 13, "--top", 4000), "the run needs"),
        ("starts too early", {}, ("--start", "2013-07-20T23:00", "--hours", 2, "--top", 4000), "the run needs"),
        ("top too high", {}, ("--hours", 6, "--top", 30000), "below --top"),
        ("no omega", {"drop": ("omega",)}, ("--hours", 6, "--top", 4000), "no omega"),
        ("no total advection", {"drop": ("divT3d",)}, ("--hours", 6, "--top", 4000, "--advection", "total"), "no vertdivT"),
        ("steady, start outside", {}, ("--start", "2013-07-20T00:00", "--hours", 6, "--top", 4000, "--steady"), "which is outside"),
        ("one time", {"times": (0,)}, ("--top", 4000), "--hours"),
        ("bad Tg", {"Tg": -9999.0}, ("--hours", 6, "--top", 4000), "--sst"),
        ("missing wind", {"u": np.nan}, ("--hours", 6, "--top", 4000, "--nudge-uv", 3), "u is missing")):
        make(d/"iop.nc", **make_args)
        out = run(d, *args, ok=False)
        check(f"{what}: {out}", message in out)
    make(d/"iop.nc")
    run(d, "--hours", 6, "--top", 4000); one = profiles(o/"lsforce_tv.dat")[3]
    run(d, "--hours", 6, "--top", 4000, "--omega-scale", 100); two = profiles(o/"lsforce_tv.dat")[3]
    check("scale of omega", np.allclose(two[:, :, 0], 100*one[:, :, 0], rtol=1e-6) and (two[:, :, 1:] == one[:, :, 1:]).all())
    # levels in hPa; SST in degrees Celsius from a file with a record of zeros after the case, as that of MAGIC
    make(d/"iop.nc")
    run(d, "--hours", 6, "--top", 4000); pa = (o/"lsforce_tv.dat").read_text()
    make(d/"iop.nc", drop=("Tg",), lev=lev/100)
    for epoch, day in (("2013-01-01 00:00:00", 201.0), ("2013-01-01T12:00:00", 200.5), ("2013-01-01", 201.0)):
      f = netcdf_file(d/"sst.nc", "w")
      for n, s in (("time", 3), ("lat", 2), ("lon", 3)): f.createDimension(n, s)
      for n, x in (("time", [day, day + 1, 365.0]), ("lat", [10.0, 27.0]), ("lon", [0.0, 224.0, 300.0])): f.createVariable(n, "d", (n,))[:] = x
      f.variables["time"].units = "days since " + epoch; f.variables["time"].calendar = "365_day"
      x = np.full((3, 2, 3), 5.0); x[:, 1, 1] = [17.0, 21.0, 0.0]
      f.createVariable("SST_cpl", "d", ("time", "lat", "lon"))[:] = x
      f.close()
      run(d, "--hours", 6, "--top", 4000, "--sst-file", d/"sst.nc")           # 21 July is day 201 after 1 January
      w = (o/"sst_tv.dat").read_text().split("\n")
      check("SST file, " + epoch, near(w[3].split(), [0, 290.15], 1e-4) and near(w[4].split(), [21600, 291.15], 1e-4))
    check("levels in hPa", (o/"lsforce_tv.dat").read_text() == pa)
    make(d/"iop.nc", times=(0,))
    run(d, "--hours", 10, "--top", 4000)
    check("a file with one time", near(profiles(o/"lsforce_tv.dat")[1], [0, 36000], 0))
print(f"{checks} checks, {failed} failed")
sys.exit(bool(failed))
