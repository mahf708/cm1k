#!/usr/bin/env python3
"""Forcing files of the E3SM case library (IOP files, "4scam" format) to the input files of cm1k.

    iop2cm1k.py CASE_iopfile_4scam.nc --start 2013-07-21T05:27 --hours 78 --top 5000 --nudge-uv 3 --out DIR

Writes into DIR (formats: docs/MAGPIE.md; usage and conventions: docs/IOP.md)
    input_sounding        pressure, theta, vapour and wind at the start, on the levels of the file
    lsforce_tv.dat        subsidence, advection of theta and vapour, geostrophic wind
    lsnudge_tv.dat, lsnudge_tv_rate.dat   with --nudge-uv or --nudge-tq
    sst_tv.dat            surface temperature, from Tg or --sst-file
    sfcflux_tv.dat        with --fluxes: sensible and latent heat flux (W/m2, positive up)
    ps_tv.dat             with --surface-pressure: Ps
    sun_tv.dat            with --track: where the sun is seen from
    iop.nml               namelist groups to append to a namelist of cm1k (--namelist BASE writes DIR/namelist.input):
                          a later value replaces an earlier one
"""
import argparse, datetime as dt, math, pathlib, sys
import numpy as np

# cm1k's constants (share/cm1k_constants.hpp), so that the heights fit the pressure that the model makes from the sounding
G, RD, RV, CP, P00, XLV = 9.81, 287.04, 461.5, 1005.7, 100000.0, 2501000.0
OMEGA = 7.2921e-5


def fail(what):
    sys.exit("iop2cm1k: " + what)


def number(a):
    """an attribute as a number; that of DYCOMSrf01 is the text -9999.f"""
    a = np.ravel(a)[0]
    a = a.decode() if isinstance(a, bytes) else a
    return float(a.strip().rstrip("fFdD") if isinstance(a, str) else a)


class File:
    """The variables of a netCDF file as float arrays, read when asked for; missing values are NaN."""
    def __init__(self, path):
        self.path = path
        try:
            from netCDF4 import Dataset
            self.f = Dataset(path)
            self.f.set_auto_maskandscale(False)
            self.att = lambda x: {a: x.getncattr(a) for a in x.ncattrs()}
        except ImportError:
            from scipy.io import netcdf_file          # classic format only
            self.f = netcdf_file(path, mmap=False)
            self.att = lambda x: dict(x._attributes)

    def __contains__(self, name): return name in self.f.variables

    def text(self, name, attribute):
        a = self.att(self.f.variables[name]).get(attribute, "")
        return a.decode() if isinstance(a, bytes) else str(a)

    def get(self, name, index=Ellipsis):
        v = self.f.variables[name]
        x, att = np.array(v[index] if v.shape else v[...], dtype=float), self.att(v)
        for a in ("_FillValue", "missing_value"):
            if a in att: x[x == number(att[a])] = np.nan
        x[np.abs(x) > 1e30] = np.nan
        return v.dimensions, x*number(att.get("scale_factor", 1)) + number(att.get("add_offset", 0))


class Iop:
    """time in seconds after `start`; profiles [time, level] from the ground up."""
    def __init__(self, path, start):
        f = self.f = File(path)
        for n in ("bdate", "lev", "T", "q", "Ps"):
            if n not in f: fail(f"{path} has no variable {n}")
        tname = next((n for n in ("tsec", "time") if n in f), None)
        if not tname: fail(f"{path} has no tsec")
        date = int(np.ravel(f.get("bdate")[1])[0])
        if date < 1000000: date += 19000000 if date >= 500000 else 20000000       # yymmdd
        self.base = dt.datetime(date // 10000, date // 100 % 100, date % 100)
        self.t = np.atleast_1d(f.get(tname)[1]).ravel() - (0.0 if start is None else (start - self.base).total_seconds())
        if len(self.t) > 1 and not (np.diff(self.t) > 0).all(): fail(f"the times of {path} do not increase")
        p = f.get("lev")[1].ravel()
        if p.max() < 2000.0: p = 100.0*p                                          # GATEIII has hPa
        self.order = np.argsort(-p)
        self.p = p[self.order]
        self.lat, self.lon = (float(np.ravel(f.get(n)[1])[0]) if n in f else None for n in ("lat", "lon"))

    def series(self, name):
        dims, x = self.f.get(name)
        x = x.reshape(-1)
        return np.full(len(self.t), x[0]) if x.size == 1 else x if x.size == len(self.t) else fail(f"{name} is not a series in time")

    def profiles(self, name):
        dims, x = self.f.get(name)
        if "lev" not in dims: fail(f"{name} has no dimension lev")
        x = np.moveaxis(x, dims.index("lev"), -1).reshape(-1, len(self.p))
        if len(x) == 1: x = np.repeat(x, len(self.t), 0)
        if len(x) != len(self.t): fail(f"{name} has more than one column")
        return x[:, self.order]


class Column:
    """One time: the levels above the ground with their heights (m), from the weight of the moist air."""
    def __init__(self, iop, n, ps, T, q):
        good = np.isfinite(T) & np.isfinite(q)
        above = (iop.p < ps) & (iop.p > 0)
        keep = above & good
        idx = np.flatnonzero(keep)
        if len(idx) < 3: fail(f"fewer than three levels with T and q at time {iop.t[n]:.0f} s")
        gaps = above[idx[0]:idx[-1] + 1] & ~good[idx[0]:idx[-1] + 1]
        if gaps.any(): fail(f"T or q is missing between two good levels at time {iop.t[n]:.0f} s")
        self.keep, self.p, self.ps = keep, iop.p[keep], ps
        self.T, self.q = T[keep], np.maximum(q[keep], 0.0)
        self.tv = self.T*(1 + (RV/RD - 1)*self.q)
        # theta is taken as constant below the lowest level
        ts = self.T[0]*(ps/self.p[0])**(RD/CP)*(1 + (RV/RD - 1)*self.q[0])
        tv, lp = np.r_[ts, self.tv], np.log(np.r_[ps, self.p])
        self.z = np.cumsum(RD/G*0.5*(tv[1:] + tv[:-1])*-np.diff(lp))
        self.exner = (self.p/P00)**(RD/CP)
        self.rho = self.p/(RD*self.tv)
        self.theta, self.r = self.T/self.exner, self.q/(1 - self.q)

    def at(self, x, z, ground=None):
        """x (on all levels of the file) at heights z; below the lowest level the value `ground` at z = 0, or that level's."""
        x = x[self.keep]
        ok = np.isfinite(x)
        if not ok.any(): return np.full(len(z), np.nan)
        zz, x = self.z[ok], x[ok]
        if ground is not None: zz, x = np.r_[0.0, zz], np.r_[ground, x]
        return np.where(z <= zz[-1], np.interp(z, zz, x), np.nan)

    def own(self, x):
        """the same for a quantity that is already on this column's levels"""
        full = np.full(len(self.keep), np.nan)
        full[self.keep] = x
        return full


def output_heights(top):
    """20 m apart up to 1 km, then 2% of the height, to at least `top`"""
    z = [0.0]
    while z[-1] < top: z.append(round(z[-1] + max(20.0, 0.02*z[-1]), 1))
    z[-1] = top
    if len(z) > 2 and z[-1] - z[-2] < 5.0: del z[-2]
    return np.array(z)


def times_for(t, end, steady):
    """Times of the output, from 0 to at least `end`: those of the file between, or two for steady forcing."""
    if steady and len(t) > 1 and not t[0] <= 0 <= t[-1]: fail(f"the file covers {t[0]:.0f} to {t[-1]:.0f} s after the start of the run, which is outside")
    if steady or len(t) == 1: return np.array([0.0, end])
    if t[0] > 0 or t[-1] < end: fail(f"the file covers {t[0]:.0f} to {t[-1]:.0f} s after the start, the run needs 0 to {end:.0f} s")
    inside = t[(t > 0) & (t < end)]
    return np.r_[0.0, inside, end]


def in_time(t, x, tn, steady):
    """x[time, ...] linear in time at tn"""
    if len(t) == 1: return np.repeat(x[:1], len(tn), 0)
    if steady: return np.repeat(in_time(t, x, np.array([0.0]), False), len(tn), 0)
    n = np.clip(np.searchsorted(t, tn, side="right") - 1, 0, len(t) - 2)
    a = ((tn - t[n])/(t[n + 1] - t[n])).reshape((-1,) + (1,)*(x.ndim - 1))
    lo, hi = x[n], x[n + 1]
    return np.where(a == 0, lo, np.where(a == 1, hi, (1 - a)*lo + a*hi))     # a missing neighbour with no weight does not matter


def write_profiles(path, title, names, t, z, columns):
    for n, c in zip(names, columns):
        if not np.isfinite(c).all():
            it, k = np.argwhere(~np.isfinite(c))[0]
            fail(f"{path.name}: {n} is missing at {z[k]:.0f} m, {t[it]:.0f} s after the start")
    with open(path, "w") as f:
        f.write(f"{title}\n{len(z)} {len(t)}\nz {' '.join(names)}\n")
        for it, time in enumerate(t):
            f.write(f"{time:.3f}\n")
            for k, h in enumerate(z): f.write(f"{h:.1f} " + " ".join(f"{c[it, k]:.8g}" for c in columns) + "\n")


def write_series(path, title, names, t, columns):
    for n, c in zip(names, columns):
        if not np.isfinite(c).all(): fail(f"{path.name}: {n} has missing values")
    with open(path, "w") as f:
        f.write(f"{title}\n{len(t)}\nt {' '.join(names)}\n")
        for row in zip(t, *columns): f.write(f"{row[0]:.3f} " + " ".join(f"{x:.8g}" for x in row[1:]) + "\n")


def leap_days(base, start):
    """29 Februaries between the two dates, which a calendar of 365 days leaves out"""
    return sum(1 for y in range(base.year, start.year + 1) if y % 4 == 0 and (y % 100 != 0 or y % 400 == 0) and base < dt.datetime(y, 2, 29) < start)


def sst_from_file(path, lat, lon, start):
    """Series at the nearest point of an SST file (E3SM's docn: SST_cpl or SST [time, lat, lon], time in days since a date)"""
    f = File(path)
    name = next((n for n in ("SST_cpl", "SST", "sst") if n in f), None)
    if not name: fail(f"{path} has no SST_cpl, SST or sst")
    att = f.text("time", "units")
    w = att.split()
    if len(w) < 3 or w[1] != "since" or w[0] not in ("days", "hours", "seconds"): fail(f"{path}: cannot read the time units '{att}'")
    day, _, clock = " ".join(w[2:]).replace("T", " ").partition(" ")
    y, m, d = (int(s) for s in day.split("-"))
    h = [float(s) for s in clock.split("Z")[0].split()[0].split(":")] if clock.strip("Z ") else [0.0]
    base = dt.datetime(y, m, d) + sum((dt.timedelta(seconds=x*3600/60**k) for k, x in enumerate(h)), dt.timedelta())
    t = (base - start).total_seconds() + f.get("time")[1].ravel()*{"days": 86400.0, "hours": 3600.0, "seconds": 1.0}[w[0]]
    la, lo = f.get("lat")[1].ravel(), f.get("lon")[1].ravel()
    j, i = int(np.argmin(np.abs(la - lat))), int(np.argmin(np.abs((lo - lon + 180) % 360 - 180)))
    if f.f.variables[name].shape != (len(t), len(la), len(lo)): fail(f"{path}: {name} is not [time, lat, lon]")
    x = f.get(name, (slice(None), j, i))[1]                                      # one point: these files can have gigabytes
    if "365" in f.text("time", "calendar") or "noleap" in f.text("time", "calendar"):
        t = t + 86400.0*leap_days(base, start)
    print(f"SST from {path} at {la[j]:.2f} N, {lo[i]:.2f} E")
    return t, x + 273.15 if np.nanmax(x) < 100 else x


def read_track(path, start):
    """time, latitude, longitude, one line each; # begins a comment"""
    rows = [w for w in (line.partition("#")[0].split() for line in path.read_text().splitlines()) if w]
    try: x = np.array([[(dt.datetime.fromisoformat(w[0].rstrip("Z")) - start).total_seconds(), float(w[1]), float(w[2])] for w in rows])
    except (ValueError, IndexError): fail(f"{path}: a line is not 'time latitude longitude'")
    if len(x) < 2 or not (np.diff(x[:, 0]) > 0).all(): fail(f"{path}: needs two or more times, increasing")
    if not (np.abs(x[:, 1]) <= 90).all(): fail(f"{path}: a latitude is beyond 90 degrees")
    x[:, 2] = np.degrees(np.unwrap(np.radians(x[:, 2])))                         # across 180 degrees
    return x[:, 0], x[:, 1:]


def parse(argv):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("iop")
    p.add_argument("--start", help="start of the run, UTC, like 2013-07-21T05:27 (default: the first time of the file)")
    p.add_argument("--hours", type=float, help="length of the run (default: to the end of the file)")
    p.add_argument("--top", type=float, required=True, help="height (m) that the forcing must reach: at least the model top")
    p.add_argument("--out", required=True, type=pathlib.Path)
    p.add_argument("--advection", choices=("horizontal", "total", "none"), default="horizontal",
                   help="horizontal: divT, divq, and omega as subsidence; total: divT3d, divq3d (or divT + vertdivT, divq + vertdivq), which hold the vertical part, and no subsidence; none: omega only")
    p.add_argument("--no-subsidence", action="store_true", help="wls = 0 with --advection horizontal")
    p.add_argument("--omega-scale", type=float, default=1.0, help="factor on omega: 100 for a file that holds hPa/s under the name of Pa/s")
    p.add_argument("--steady", action="store_true", help="forcing, targets and surface of the start time for the whole run")
    p.add_argument("--geostrophic", choices=("file", "wind", "none"), default="none",
                   help="ug, vg: u_ls and v_ls of the file; its wind; none: no Coriolis force (fcor = 0)")
    p.add_argument("--nudge-uv", type=float, metavar="H", help="nudge the mean wind to the file's, time scale in hours")
    p.add_argument("--nudge-tq", type=float, metavar="H", help="nudge theta and vapour, time scale in hours")
    p.add_argument("--nudge-tq-above", type=float, nargs=2, default=(0.0, 0.0), metavar=("Z1", "Z2"), help="theta and vapour: no nudging below Z1 (m), full rate above Z2")
    p.add_argument("--fluxes", action="store_true", help="prescribed surface fluxes from shflx and lhflx")
    p.add_argument("--surface-pressure", action="store_true", help="the mean surface pressure follows Ps (do_ps_tv): without it the closed top keeps the mass, and a column that cools loses pressure")
    p.add_argument("--track", type=pathlib.Path, help="text file with UTC time (2013-07-21T05:30), latitude and longitude (degrees north and east) of a moving column: the sun is seen from there (do_sun_tv)")
    p.add_argument("--sst-file", help="surface temperature from this file instead of Tg")
    p.add_argument("--sst", type=float, help="constant surface temperature (K) instead of Tg")
    p.add_argument("--surface-air", action="store_true", help="sounding at the ground from Tsair and qsrf, not from the lowest level")
    p.add_argument("--liquid", action="store_true", help="T and q of the file are those of air without condensation (theta_l and total water, as in DYCOMSrf01): "
                   "cm1k makes the cloud of the start from them. A file with CLDLIQ gets this treatment by itself")
    p.add_argument("--extra", type=pathlib.Path, help="text file with z (m), theta tendency (K/day) and, if wanted, vapour tendency (g/kg/day), added to the advection; linear in between, constant outside")
    p.add_argument("--namelist", type=pathlib.Path, help="base namelist: writes DIR/namelist.input, base and iop.nml in one")
    return p.parse_args(argv)


def main(argv=None):
    a = parse(argv)
    start = dt.datetime.fromisoformat(a.start.rstrip("Z")) if a.start else None
    iop = Iop(a.iop, start)
    if start is None:
        start = iop.base + dt.timedelta(seconds=float(iop.t[0]))
        iop.t = iop.t - iop.t[0]
    single = len(iop.t) == 1
    if a.hours is None and (single or a.steady): fail("--hours is needed with steady forcing")
    end = a.hours*3600.0 if a.hours is not None else float(iop.t[-1])
    t = times_for(iop.t, end, a.steady)
    title = f"{pathlib.Path(a.iop).name} from {start.isoformat()} UTC, by scripts/iop/iop2cm1k.py"

    # what the run needs of the file
    ps, T, q = iop.series("Ps"), iop.profiles("T"), iop.profiles("q")
    if np.nanmax(q) > 0.1: fail("q is above 0.1: not kg/kg")
    def var(name, why):
        if name not in iop.f: fail(f"{a.iop} has no {name}, which {why} needs")
        return iop.profiles(name)
    def total(horizontal, both, vertical):                                       # as EAMxx: the sum if the file has no total
        return iop.profiles(both) if both in iop.f else var(horizontal, "--advection total") + var(vertical, f"--advection total without {both}")
    zero = np.zeros_like(T)
    if a.advection == "horizontal": dT, dq = var("divT", "--advection horizontal"), var("divq", "--advection horizontal")
    elif a.advection == "total": dT, dq = total("divT", "divT3d", "vertdivT"), total("divq", "divq3d", "vertdivq")
    else: dT, dq = zero, zero
    sinks = a.advection != "total" and not a.no_subsidence
    omega = var("omega", "subsidence (or give --no-subsidence)")*a.omega_scale if sinks else zero
    u, v = var("u", "the sounding"), var("v", "the sounding")
    ug, vg = (var("u_ls", "--geostrophic file"), var("v_ls", "--geostrophic file")) if a.geostrophic == "file" else (u, v)

    # profiles in height at the times of the file around the run
    z = output_heights(a.top)
    use = np.arange(len(iop.t))
    if not single: use = use[max(np.searchsorted(iop.t, 0.0, side="right") - 1, 0):np.searchsorted(iop.t, end) + 1]
    names = ("w", "th", "qv", "ug", "vg", "u", "v", "dth", "dqv")
    x = {n: [] for n in names}
    for n in use:
        c = Column(iop, n, ps[n], T[n], q[n])
        if c.z[-1] < a.top: fail(f"T and q of the file end at {c.z[-1]:.0f} m, {iop.t[n]:.0f} s after the start: below --top {a.top:.0f}")
        rho_g = c.own(c.rho*G)
        x["w"].append(c.at(-omega[n]/rho_g, z, 0.0))                             # omega = 0 at the ground
        x["th"].append(c.at(c.own(c.theta), z)); x["qv"].append(c.at(c.own(c.r), z))
        x["dth"].append(c.at(dT[n]/c.own(c.exner), z)); x["dqv"].append(c.at(dq[n]/c.own((1 - c.q)**2), z))
        for name, y in (("ug", ug), ("vg", vg), ("u", u), ("v", v)): x[name].append(c.at(y[n], z))
    tf = iop.t[use]
    x = {n: in_time(tf, np.array(y), t, a.steady) for n, y in x.items()}
    if a.extra:
        e = np.atleast_2d(np.loadtxt(a.extra))
        x["dth"] = x["dth"] + np.interp(z, e[:, 0], e[:, 1])/86400.0
        if e.shape[1] > 2: x["dqv"] = x["dqv"] + np.interp(z, e[:, 0], e[:, 2])/86400.0e3

    a.out.mkdir(parents=True, exist_ok=True)
    flat = np.zeros_like(x["w"])
    write_profiles(a.out/"lsforce_tv.dat", title, ("wls", "thl_adv", "qt_adv", "u_adv", "v_adv", "ug", "vg"), t, z,
                   (x["w"], x["dth"], x["dqv"], flat, flat) + ((flat, flat) if a.geostrophic == "none" else (x["ug"], x["vg"])))
    nudge = a.nudge_uv or a.nudge_tq
    if nudge:
        write_profiles(a.out/"lsnudge_tv.dat", title, ("th", "qv", "u", "v"), t, z, (x["th"], x["qv"], x["u"], x["v"]))
        z1, z2 = a.nudge_tq_above
        ramp = np.clip((z - z1)/(z2 - z1), 0, 1) if z2 > z1 else (z >= z1).astype(float)
        tq = ramp/(3600.0*a.nudge_tq) if a.nudge_tq else 0*z
        uv = np.full(len(z), 1/(3600.0*a.nudge_uv) if a.nudge_uv else 0.0)
        write_profiles(a.out/"lsnudge_tv_rate.dat", title, ("rate_th", "rate_qv", "rate_u", "rate_v"), np.array([0.0]), z, [r[None, :] for r in (tq, tq, uv, uv)])

    # surface
    if a.sst: tst, sst = np.array([0.0, end]), np.full(2, a.sst)
    elif a.sst_file:
        if iop.lat is None: fail("the IOP file has no lat and lon to look up the SST")
        ts, s = sst_from_file(a.sst_file, iop.lat, iop.lon, start)
        tst = times_for(ts, end, a.steady); sst = in_time(ts, s, tst, a.steady)
    elif "Tg" in iop.f: tst, sst = t, in_time(iop.t, iop.series("Tg"), t, a.steady)
    else: fail("the file has no Tg: give --sst or --sst-file")
    if not ((sst > 250) & (sst < 320)).all(): fail(f"surface temperatures from {np.nanmin(sst):.1f} to {np.nanmax(sst):.1f} K: give --sst or --sst-file")
    write_series(a.out/"sst_tv.dat", title, ("tsk",), tst, (sst,))
    if a.fluxes:
        for n in ("shflx", "lhflx"):
            if n not in iop.f: fail(f"the file has no {n}, which --fluxes needs")
        write_series(a.out/"sfcflux_tv.dat", title, ("shflx", "lhflx"), t, [in_time(iop.t, iop.series(n), t, a.steady) for n in ("shflx", "lhflx")])

    own = []                                                                     # cm1k's own switches
    if a.surface_pressure:
        write_series(a.out/"ps_tv.dat", title, ("ps",), t, (in_time(iop.t, ps, t, a.steady),))
        own.append("do_ps_tv = .true.")
    if a.track:
        ttr, place = read_track(a.track, start)
        tsun = times_for(ttr, end, False)
        write_series(a.out/"sun_tv.dat", f"{title}; track {a.track.name}", ("lat", "lon"), tsun, in_time(ttr, place, tsun, False).T)
        own.append("do_sun_tv = .true.")

    # sounding: the state at the start on the file's own levels, up to its top (the radiation uses what is above the model)
    at0 = np.array([0.0])
    f0 = lambda y: in_time(iop.t, y, at0, False)[0]
    c = Column(iop, 0 if single else int(use[0]), f0(ps), f0(T), f0(q))
    s = lambda y: c.at(f0(y), c.z)
    us, vs = s(u), s(v)
    theta, water, liquid = c.theta.copy(), c.r.copy(), a.liquid
    if "CLDLIQ" in iop.f and not a.liquid:
        rc = np.nan_to_num(f0(iop.profiles("CLDLIQ"))[c.keep])/(1 - c.q)
        liquid = bool(rc.max() > 0)
        theta, water = theta*(1 - XLV*rc/(CP*c.T)), water + rc                   # as cm1k takes them apart (init/cm1k_init.cpp)
    ok = np.isfinite(us) & np.isfinite(vs)
    th0, r0 = theta[0], water[0]
    if a.surface_air:
        if "Tsair" not in iop.f: fail("the file has no Tsair, which --surface-air needs")
        th0 = f0(iop.series("Tsair"))*(P00/c.ps)**(RD/CP)
        if "qsrf" in iop.f: qs = f0(iop.series("qsrf")); r0 = qs/(1 - qs)
    if not (200 < th0 < 350 and 0 <= r0 < 0.05): fail("no valid air temperature or vapour at the ground")
    with open(a.out/"input_sounding", "w") as f:
        f.write(f"{c.ps/100:.3f} {th0:.4f} {1000*r0:.6g}\n")
        for k in np.flatnonzero(ok): f.write(f"{c.z[k]:.2f} {theta[k]:.4f} {1000*water[k]:.6g} {us[k]:.4f} {vs[k]:.4f}\n")

    fcor = 0.0 if a.geostrophic == "none" else 2*OMEGA*math.sin(math.radians(iop.lat))
    lon = None if iop.lon is None else (iop.lon + 180) % 360 - 180
    nml = [("param1", f"timax = {end:.1f}"), ("param2", f"isnd = 7, snd_thl_qt = {int(liquid)}, icor = 1, lspgrad = 2"), ("param3", f"fcor = {fcor:.6e}")]
    if lon is not None:
        nml.append(("param11", f"ctrlat = {iop.lat:.3f}, ctrlon = {lon:.3f}, year = {start.year}, month = {start.month}, day = {start.day}, "
                               f"hour = {start.hour}, minute = {start.minute}, second = {start.second}"))
    nml += [("param12", f"tsk0 = {sst[0]:.3f}"),
            ("param23", f"do_lsforce_tv = .true., do_lsnudge_tv = {'.true.' if nudge else '.false.'}, do_sst_tv = .true."
                        + (", do_sfcflux_tv = .true." if a.fluxes else ""))]
    if own: nml.append(("cm1k", ", ".join(own)))
    text = f"! {title}\n" + "".join(f" &{g}\n {body},\n /\n" for g, body in nml)
    (a.out/"iop.nml").write_text(text)
    if a.namelist: (a.out/"namelist.input").write_text(a.namelist.read_text().rstrip("\n") + "\n\n" + text)

    top = np.argmin(x["w"][0])
    print(f"{title}\n  {len(t)} times over {end/3600:.2f} h, {len(z)} heights to {z[-1]:.0f} m; sounding to {c.z[ok][-1]:.0f} m")
    print(f"  start: ps {c.ps/100:.1f} hPa, surface {sst[0]:.2f} K (end {sst[-1]:.2f}), lowest level {c.z[0]:.0f} m; largest subsidence {1000*x['w'][0][top]:.2f} mm/s at {z[top]:.0f} m")
    print(f"  advection up to {np.abs(x['dth']).max()*86400:.2f} K/day and {np.abs(x['dqv']).max()*86400e3:.2f} g/kg/day")
    if liquid: print("  the sounding holds theta_l and total water (snd_thl_qt = 1): the start has a cloud")
    if liquid and a.nudge_tq: print("  WARNING: the targets for theta and vapour are the file's, also in the cloud: do not nudge there")
    if a.advection == "horizontal" and a.no_subsidence and "omega" in iop.f and np.nanmax(np.abs(iop.profiles("omega"))) > 0:
        print("  note: the file has a vertical velocity that this run does not use")
    if a.advection == "horizontal" and sinks and "divT3d" in iop.f:
        print("  note: the file also has divT3d, the total advection; do not use both")


if __name__ == "__main__":
    main()
