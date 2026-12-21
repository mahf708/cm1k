"""A block of ocean and air, drawn as an inked and gouache-painted diorama.

render(scene, cam) marches rays through a cloud-water box to the first cloud surface, the sea or the cut
side of the water, then paints flat tones, hatching and wobbly ink outlines from those buffers.
Lengths in m, arrays are (z, y, x)."""
import math
import numpy as np
from numba import njit, prange
from scipy.ndimage import gaussian_filter

INK = np.array([31, 42, 68], np.float32)
PAPER = np.array([240, 228, 203], np.float32)
MARIGOLD = np.array([226, 158, 84], np.float32)
AIR, CLOUD, CUT, SEA, SIDE = 0, 1, 2, 3, 4


@njit(inline="always")
def tri(v, x, y, z):
    """Trilinear at cell coordinates, clamped at the edges."""
    nz, ny, nx = v.shape
    x = min(max(x, 0.0), nx - 1.001); y = min(max(y, 0.0), ny - 1.001); z = min(max(z, 0.0), nz - 1.001)
    i, j, k = int(x), int(y), int(z)
    fx, fy, fz = x - i, y - j, z - k
    a = (v[k, j, i] * (1 - fx) + v[k, j, i + 1] * fx) * (1 - fy) + (v[k, j + 1, i] * (1 - fx) + v[k, j + 1, i + 1] * fx) * fy
    b = (v[k + 1, j, i] * (1 - fx) + v[k + 1, j, i + 1] * fx) * (1 - fy) + (v[k + 1, j + 1, i] * (1 - fx) + v[k + 1, j + 1, i + 1] * fx) * fy
    return a * (1 - fz) + b * fz


@njit(parallel=True, fastmath=True)
def sun_depth(f, dx, dz, sun):
    """Path integral of f (per m) from every cell towards the sun; nothing outside the box."""
    nz, ny, nx = f.shape
    out = np.zeros_like(f)
    ox, oy, ds = sun[0] / sun[2] * dz / dx, sun[1] / sun[2] * dz / dx, dz / sun[2]
    for k in range(nz - 2, -1, -1):
        for j in prange(ny):
            for i in range(nx):
                x, y = i + ox, j + oy
                if x < 0 or y < 0 or x >= nx - 1 or y >= ny - 1:
                    continue
                a, b = int(x), int(y)
                fx, fy = x - a, y - b
                w0, w1, w2, w3 = (1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy
                up = out[k + 1, b, a] * w0 + out[k + 1, b, a + 1] * w1 + out[k + 1, b + 1, a] * w2 + out[k + 1, b + 1, a + 1] * w3
                e = f[k + 1, b, a] * w0 + f[k + 1, b, a + 1] * w1 + f[k + 1, b + 1, a] * w2 + f[k + 1, b + 1, a + 1] * w3
                out[k, j, i] = up + 0.5 * (e + f[k, j, i]) * ds
    return out


@njit(parallel=True, fastmath=True)
def march(f, iso, tau, dx, dz, L, depth, cam, fwd, right, up, tan_half, w, h, sun):
    """Buffers: kind, distance, position, normal, optical depth to the sun."""
    nz, ny, nx = f.shape
    ztop = (nz - 1) * dz
    kind = np.zeros((h, w), np.uint8)
    dist = np.full((h, w), 1e9, np.float32)
    pos = np.zeros((h, w, 3), np.float32)
    nrm = np.zeros((h, w, 3), np.float32)
    od = np.zeros((h, w), np.float32)
    step = 0.6 * min(dx, dz)
    for jp in prange(h):
        for ip in range(w):
            a = (2 * (ip + 0.5) / w - 1) * tan_half * w / h
            b = (1 - 2 * (jp + 0.5) / h) * tan_half
            d0 = fwd[0] + a * right[0] + b * up[0]; d1 = fwd[1] + a * right[1] + b * up[1]; d2 = fwd[2] + a * right[2] + b * up[2]
            n = 1 / math.sqrt(d0 * d0 + d1 * d1 + d2 * d2)
            d0 *= n; d1 *= n; d2 *= n
            t0, t1, ax = 0.0, 1e9, 0
            for m in range(3):
                o, d = cam[m], (d0, d1, d2)[m]
                lo, hi = (0.0, L) if m < 2 else (-depth, ztop)
                if abs(d) < 1e-9: d = 1e-9
                u, v = (lo - o) / d, (hi - o) / d
                if u > v: u, v = v, u
                if u > t0: t0, ax = u, m
                if v < t1: t1 = v
            if t1 <= t0: continue
            z0 = cam[2] + t0 * d2
            if z0 < 0:                                   # enters through the cut side of the water
                kind[jp, ip] = SIDE; dist[jp, ip] = t0
                pos[jp, ip, 0] = cam[0] + t0 * d0; pos[jp, ip, 1] = cam[1] + t0 * d1; pos[jp, ip, 2] = z0
                nrm[jp, ip, ax] = -1.0 if (d0, d1, d2)[ax] > 0 else 1.0
                continue
            ts = -cam[2] / d2 if d2 < -1e-9 else 1e9
            tend = min(t1, ts)
            t, prev, hit = t0, 0.0, False
            while t < tend:
                x, y, z = (cam[0] + t * d0) / dx - 0.5, (cam[1] + t * d1) / dx - 0.5, (cam[2] + t * d2) / dz - 0.5
                v = tri(f, x, y, z)
                if v > iso:
                    hit = True
                    break
                prev = v
                # far from cloud the field is exactly zero, so longer steps are safe within the smoothing radius
                t += step if v > 0 else 1.6 * step
            if hit:
                if t == t0:
                    kind[jp, ip] = CUT
                    nrm[jp, ip, ax] = -1.0 if (d0, d1, d2)[ax] > 0 else 1.0
                else:
                    kind[jp, ip] = CLOUD
                    lo, hi = t - 1.6 * step, t
                    for _ in range(7):
                        mid = 0.5 * (lo + hi)
                        if tri(f, (cam[0] + mid * d0) / dx - 0.5, (cam[1] + mid * d1) / dx - 0.5, (cam[2] + mid * d2) / dz - 0.5) > iso: hi = mid
                        else: lo = mid
                    t = hi
                    x, y, z = (cam[0] + t * d0) / dx - 0.5, (cam[1] + t * d1) / dx - 0.5, (cam[2] + t * d2) / dz - 0.5
                    e = 0.9
                    g0 = (tri(f, x - e, y, z) - tri(f, x + e, y, z)) / dx
                    g1 = (tri(f, x, y - e, z) - tri(f, x, y + e, z)) / dx
                    g2 = (tri(f, x, y, z - e) - tri(f, x, y, z + e)) / dz
                    g = 1 / (math.sqrt(g0 * g0 + g1 * g1 + g2 * g2) + 1e-12)
                    nrm[jp, ip, 0] = g0 * g; nrm[jp, ip, 1] = g1 * g; nrm[jp, ip, 2] = g2 * g
                od[jp, ip] = tri(tau, (cam[0] + t * d0 + 1.5 * dx * nrm[jp, ip, 0]) / dx - 0.5, (cam[1] + t * d1 + 1.5 * dx * nrm[jp, ip, 1]) / dx - 0.5,
                                 (cam[2] + t * d2 + 1.5 * dx * nrm[jp, ip, 2]) / dz - 0.5)
            elif ts <= t1:
                t = ts
                kind[jp, ip] = SEA; nrm[jp, ip, 2] = 1.0
                od[jp, ip] = tri(tau, (cam[0] + t * d0) / dx - 0.5, (cam[1] + t * d1) / dx - 0.5, 0.0)
            else:
                continue
            dist[jp, ip] = t
            pos[jp, ip, 0] = cam[0] + t * d0; pos[jp, ip, 1] = cam[1] + t * d1; pos[jp, ip, 2] = cam[2] + t * d2
    return kind, dist, pos, nrm, od


@njit(parallel=True, fastmath=True)
def outlines(kind, dist, nrm, jx, jy, width):
    """Ink where the surface, its distance or its slope jumps. jx, jy: wobble in pixels."""
    h, w = kind.shape
    out = np.zeros((h, w), np.float32)
    for j in prange(h):
        for i in range(w):
            y, x = j + jy[j, i], i + jx[j, i]
            r = width[j, i]
            best = 0.0
            for q in range(4):
                ex, ey = ((1.0, 0.0), (0.0, 1.0), (0.7071, 0.7071), (0.7071, -0.7071))[q]
                a, b = min(max(int(y - r * ey + 0.5), 0), h - 1), min(max(int(x - r * ex + 0.5), 0), w - 1)
                c, d = min(max(int(y + r * ey + 0.5), 0), h - 1), min(max(int(x + r * ex + 0.5), 0), w - 1)
                ka, kb = kind[a, b], kind[c, d]
                if ka != kb:
                    if ka == CLOUD or kb == CLOUD or ka == CUT or kb == CUT: v = 1.0
                    else: v = 0.9
                elif ka == CLOUD:
                    dd = abs(dist[a, b] - dist[c, d])
                    dn = 1 - (nrm[a, b, 0] * nrm[c, d, 0] + nrm[a, b, 1] * nrm[c, d, 1] + nrm[a, b, 2] * nrm[c, d, 2])
                    v = max(min(max((dd - 170) / 160, 0.0), 1.0), 0.75 * min(max((dn - 0.38) / 0.35, 0.0), 1.0))
                elif ka == CUT or ka == SIDE:
                    dn = 1 - (nrm[a, b, 0] * nrm[c, d, 0] + nrm[a, b, 1] * nrm[c, d, 1])
                    v = 1.0 if dn > 0.5 else 0.0
                else: v = 0.0
                if v > best: best = v
            out[j, i] = best
    return out


def smoothstep(a, b, x):
    t = np.clip((x - a) / (b - a), 0, 1)
    return t * t * (3 - 2 * t)


class Paper:
    """Everything that depends on the page size only: grain, wobble and wash noise."""

    def __init__(s, w, h, seed=3):
        s.w, s.h = w, h
        r = np.random.default_rng(seed)
        u = h / 1080
        n = lambda sig: (lambda a: (a / a.std()).astype(np.float32))(gaussian_filter(r.standard_normal((h, w)).astype(np.float32), sig * u, mode="wrap"))
        s.grain, s.fibre, s.wash, s.blot = n(0.7), n(2.2), n(28), n(9)
        s.jx = [n(7) * 1.0 * u + n(26) * 1.3 * u for _ in range(4)]
        s.jy = [n(7) * 1.0 * u + n(26) * 1.3 * u for _ in range(4)]
        s.press = [np.clip(1 + 0.28 * n(20), 0.45, 1.7) for _ in range(4)]
        y, x = np.mgrid[0:h, 0:w].astype(np.float32)
        s.x, s.y, s.u = x, y, u


def camera(L, az, el, dist, look_z, fov, shift=0.0):
    """Turntable camera round the middle of the block; az, el in degrees."""
    a, e = math.radians(az), math.radians(el)
    look = np.array([L / 2, L / 2, look_z])
    d = np.array([math.cos(e) * math.sin(a), math.cos(e) * math.cos(a), math.sin(e)])
    cam = look + dist * d
    f = -d
    rt = np.cross(f, [0, 0, 1.0]); rt /= np.linalg.norm(rt)
    up = np.cross(rt, f)
    return dict(cam=cam + shift * up, f=f, r=rt, u=up, th=math.tan(math.radians(fov) / 2))


def project(c, p, w, h):
    """Pixels (x, y) and distance of points (n, 3)."""
    q = np.asarray(p, float) - c["cam"]
    z = q @ c["f"]
    k = h / 2 / c["th"]
    return w / 2 + q @ c["r"] / z * k, h / 2 - q @ c["u"] / z * k, np.linalg.norm(q, axis=-1)


def tones(x, edges, colours, soft):
    """Flat gouache steps with slightly soft edges."""
    out = np.broadcast_to(np.asarray(colours[0], np.float32), x.shape + (3,)).copy()
    for e, c in zip(edges, colours[1:]):
        t = smoothstep(e - soft, e + soft, x)[..., None]
        out += t * (np.asarray(c, np.float32) - out)
    return out


def paint(pg, c, buf, sun, L, depth, sea_tint=None, boil=0, disc=None, od_scale=1.0):
    """RGB float picture from the buffers. sea_tint(x, y) gives a value from -1 (cold pool) to 1."""
    kind, dist, pos, nrm, od = buf
    u, x, y = pg.u, pg.x, pg.y
    b = boil % 4
    img = np.empty(kind.shape + (3,), np.float32)
    img[:] = PAPER
    if disc is not None:                                 # the big faded sun of a 1970s cover
        cx, cy, rad = disc
        r = np.hypot(x - cx, y - cy) + pg.jx[0] * 0.8
        t = smoothstep(rad + 1.2 * u, rad - 1.2 * u, r) * np.clip(0.86 + 0.05 * pg.wash + 0.05 * pg.blot, 0, 1)
        img += t[..., None] * (MARIGOLD - img)
    n_sun = nrm @ sun.astype(np.float32)
    shadow = np.exp(-od * od_scale)
    # clouds: cream in the light, dusty blue in the shade
    m = (kind == CLOUD) | (kind == CUT)
    light = np.where(kind == CUT, 0.62, (0.5 + 0.5 * n_sun) * (0.38 + 0.62 * shadow) + 0.10 * np.clip(nrm[..., 2], 0, 1))
    light = light + 0.018 * pg.blot + 0.012 * pg.wash
    col = tones(light, (0.26, 0.42, 0.60, 0.80), ((122, 143, 160), (163, 180, 189), (206, 210, 203), (240, 231, 211), (255, 250, 236)), 0.022)
    img[m] = col[m]
    cut = kind == CUT
    img[cut] = np.array([236, 200, 170], np.float32) + 4 * pg.blot[cut][:, None]
    # sea surface: navy wash, paler where the air is cold
    s = kind == SEA
    base = np.broadcast_to(np.array([62, 96, 122], np.float32), (int(s.sum()), 3)).copy()
    if sea_tint is not None:
        v = sea_tint(pos[..., 0][s], pos[..., 1][s])
        cold = np.clip(-v, 0, 1)[:, None]
        lev = (smoothstep(0.16, 0.20, cold) + smoothstep(0.42, 0.46, cold) + smoothstep(0.70, 0.74, cold)) / 3
        base += lev * (np.array([176, 205, 205], np.float32) - base)
        line = np.zeros(kind.shape, np.float32)
        line[s] = v
    base *= (1 - 0.36 * smoothstep(0.35, 0.75, 1 - shadow[s] + 0.03 * pg.blot[s]))[:, None]
    base *= (1 + 0.022 * pg.wash[s] + 0.018 * pg.blot[s])[:, None]
    img[s] = base
    # cut side of the water, darker with depth
    q = kind == SIDE
    dn = np.clip(-pos[..., 2][q] / depth, 0, 1) + 0.02 * pg.blot[q]
    a = tones(dn, (0.22, 0.48, 0.76), ((54, 90, 118), (44, 74, 104), (35, 58, 88), (28, 45, 74)), 0.012)
    a *= np.where(np.abs(nrm[..., 0][q]) > 0.5, 1.10, 0.92)[:, None]
    img[q] = a
    # hatching: two pen directions in the shade
    pen = lambda ang, gap, k: np.abs(((x * math.cos(ang) + y * math.sin(ang) + 1.4 * (pg.jx[b] * math.cos(ang) + pg.jy[b] * math.sin(ang))) / (gap * u) + k) % 1 - 0.5) * 2 * gap * u / 2
    h1, h2 = pen(0.72, 8.5, 0), pen(-0.35, 10.0, 0.3)
    wide = pg.press[b]
    ink = np.zeros(kind.shape, np.float32)
    dark = np.where(kind == CLOUD, smoothstep(0.42, 0.24, light), 0)
    ink = np.maximum(ink, 0.62 * smoothstep(1.05, 0.15, h1 / (u * wide)) * np.clip(dark * 1.4, 0, 1))
    ink = np.maximum(ink, 0.55 * smoothstep(1.05, 0.15, h2 / (u * wide)) * np.where(kind == CLOUD, smoothstep(0.27, 0.14, light), 0))
    ink = np.maximum(ink, 0.5 * smoothstep(1.05, 0.15, h1 / (u * wide)) * np.where(cut, 0.8, 0))
    ink = np.maximum(ink, 0.45 * smoothstep(1.0, 0.2, h1 / (u * wide)) * np.where(s, smoothstep(0.45, 0.75, 1 - shadow), 0))
    e = outlines(kind, dist, nrm, pg.jx[b] * 0.8, pg.jy[b] * 0.8, np.clip(1.25 * u * wide, 0.6, 9))
    e = gaussian_filter(e, 0.55 * u)
    ink = np.maximum(ink, np.clip(e * 1.25, 0, 1) * np.clip(0.88 + 0.1 * pg.fibre, 0, 1))
    if sea_tint is not None:                             # contour lines round the cold pools
        g = np.hypot(*np.gradient(line))
        for lv in (-0.18, -0.44, -0.72):
            t = np.abs(line - lv) / (g + 1e-6)
            ink = np.maximum(ink, 0.75 * smoothstep(1.3 * u, 0.4 * u, t) * (s & (g > 1e-4) & (g < 0.2)))
    img += (ink * 0.93)[..., None] * (INK - img)
    return img


def finish(pg, img, frame=0):
    """Paper grain, a little film grain that changes with time, and darker corners."""
    r = np.roll(pg.grain, (frame * 137 % pg.h, frame * 311 % pg.w), (0, 1))
    v = 1 - 0.10 * smoothstep(0.55, 1.05, np.hypot((pg.x / pg.w - 0.5) * 1.15, pg.y / pg.h - 0.5) * 1.35)
    g = (1 + 0.011 * pg.fibre + 0.008 * pg.grain) * v
    return np.clip(img * g[..., None] + 2.6 * r[..., None], 0, 255).astype(np.uint8)
