"""Write 8-byte copies of RRTMG_LW_DATA and RRTMG_SW_DATA for a double-precision build.
rrtmg_tables_dp.py <dir with the model's files> <out dir>
The files of the model hold big-endian 4-byte reals (and one 4-byte integer, layreffr, in most SW records), one Fortran record per band.
A DP build reads them into 8-byte arrays, runs past the end of the first record and stops. Here every real is promoted exactly, so the
DP build gets the same table values as the SP build. The integers stay 4 bytes (default integers are not changed by -fdefault-real-8)."""
import struct, sys
import numpy as np
NREC = {"LW": 16, "SW": 14}
INT = [2, 2, 2, 2, 1, 2, 2, 17, 161, 16, None, 17, 2, 1]     # SW: position of layreffr in each record (READ lists of module_ra_rrtmg_sw.F, bands 16-29)
src, out = sys.argv[1:3]
for t, n in NREC.items():
    b, p, o, r = open(f"{src}/RRTMG_{t}_DATA", "rb").read(), 0, [], 0
    while p < len(b):
        m, = struct.unpack(">i", b[p:p+4]); rec = b[p+4:p+4+m]; assert struct.unpack(">i", b[p+4+m:p+8+m])[0] == m and m % 4 == 0
        i = INT[r] if t == "SW" else None; v = np.frombuffer(rec, ">f4"); assert np.isfinite(v if i is None else np.delete(v, i)).all()
        if i is None: d = v.astype(">f8").tobytes()
        else:
            k, = struct.unpack(">i", rec[4*i:4*i+4]); assert 1 <= k <= 60, (t, r, k)
            d = v[:i].astype(">f8").tobytes() + rec[4*i:4*i+4] + v[i+1:].astype(">f8").tobytes()
        o.append(struct.pack(">i", len(d)) + d + struct.pack(">i", len(d))); p += m+8; r += 1
    assert r == n, (t, r); open(f"{out}/RRTMG_{t}_DATA", "wb").write(b"".join(o)); print(f"RRTMG_{t}_DATA: {r} records")
