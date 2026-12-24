#!/usr/bin/env python3
"""levels.py [dz] [uniform_to] [top] [levels above] > input_grid_z   (stretch_z = 3: heights of the scalar levels, m)

Layers of dz up to the height uniform_to, then layers that grow by a constant factor up to the top. The defaults are
what the header of cm1-ucla's les_LBA case describes: 50 m up to 15 km, then up to 22 km, 360 levels.
"""
import sys


def levels(dz=50.0, uniform_to=15000.0, top=22000.0, above=60):
    n = round(uniform_to / dz)
    lo, hi = 1.0, 2.0                    # the factor r: dz (r + r^2 + ... + r^above) = top - n dz
    for _ in range(200):
        r = 0.5 * (lo + hi)
        if dz * sum(r**i for i in range(1, above + 1)) < top - n * dz:
            lo = r
        else:
            hi = r
    faces = [k * dz for k in range(n + 1)]
    for i in range(1, above + 1):
        # CM1 finds the faces as 2 zh - (face below): multiples of 1/8 m keep that exact
        faces.append(round(8 * (faces[-1] + dz * r**i)) / 8)
    return [0.5 * (a + b) for a, b in zip(faces, faces[1:])]


if __name__ == "__main__":
    a = [float(x) for x in sys.argv[1:]]
    z = levels(*a[:3], *(int(x) for x in a[3:]))
    if not all(b > a for a, b in zip(z, z[1:])):
        sys.exit("levels.py: the heights do not increase")
    print("\n".join(f"{x:.4f}" for x in z))
