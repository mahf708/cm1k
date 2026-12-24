"""Half-hour means of DYCOMS-II runs, from cm1out_diag.nc of each run directory.

usage: python3 half_hours.py <directory of runs> > half_hours.csv
h: end of the half hour; lwp, rwp (g/m2, lwp with rain water); cover: columns with cloud water; zi: mean height where total water crosses 8 g/kg (m), at the
end; we: entrainment rate dzi/dt + D zi over the half hour (mm/s); rain at the surface (mm/day); ww: largest horizontal variance of w below zi (m2/s2);
www: third moment of w (m3/s3) at the middle of the mixed layer; frad: jump of the longwave flux from 0.7 zi to the level above zi (W/m2).
"""
import pathlib, sys
import numpy as np
from netCDF4 import Dataset

D = 3.75e-6
print("run,h,lwp,rwp,cover,zi,we,rain,ww,www,frad")
for run in sorted(p.parent for p in pathlib.Path(sys.argv[1]).glob("*/cm1out_diag.nc")):
    with Dataset(run/"cm1out_diag.nc") as d:
        get = lambda n: np.asarray(d[n][:]).reshape(len(d["time"]), -1).astype(float)
        t, zf, zh = np.asarray(d["time"][:], float), np.asarray(d["zf"][:], float), np.asarray(d["zh"][:], float)
        s = {n: get(n)[:, 0] for n in ("lwp", "qcfrac_col", "zir")}
        s["rwp"] = get("rwp")[:, 0] if "rwp" in d.variables else 0*t
        rain = get("rain")[:, 0]*10 if "rain" in d.variables else 0*t      # mm
        ww, www, frad = get("wpwp_zf"), get("wpwpwp_zf"), get("frad")
    for a in np.arange(0, t[-1]-1, 1800.0):
        i = np.where((t > a+1) & (t < a+1801))[0]
        b0, b1 = int(np.argmin(abs(t-a))), i[-1]
        if len(i) == 0 or t[b1] <= t[b0]: continue
        z0, z1 = s["zir"][b0], s["zir"][b1]
        dt = t[b1]-t[b0]
        we = ((z1-z0)/dt+D*0.5*(z0+z1))*1000 if z0 > 0 else np.nan        # the first output is before the first step
        zi = s["zir"][i].mean()
        jump = np.interp(zi+20, zf, frad[i].mean(0))-np.interp(.7*zi, zf, frad[i].mean(0))
        print(run.name, f"{(a+1800)/3600:.1f}", *(f"{x:.4g}" for x in (s["lwp"][i].mean()*1e3, s["rwp"][i].mean()*1e3, s["qcfrac_col"][i].mean(), )), f"{z1:.1f}",
              *(f"{x:.4g}" for x in (we, (rain[b1]-rain[b0])/dt*86400, ww[i].mean(0)[zf < zi].max(), np.interp(.5*zi, zf, www[i].mean(0)), jump)), sep=",")
