"""Ray marcher for cloud fields (numba): perspective camera, sunlight that the clouds
attenuate, periodic domain, navy sea, haze. Lengths in m, z upwards."""
import math
import numpy as np
from numba import njit, prange
from scipy.ndimage import gaussian_filter


@njit(inline="always")
def _at(v, x, y, z, nz, ny, nx):
    """Trilinear, periodic in x and y, zero above and clamped below. x, y, z in cells, centres at integers."""
    if z > nz - 1:
        return 0.0
    if z < 0:
        z = 0.0
    k = int(z); fz = z - k; k1 = min(k + 1, nz - 1)
    xf, yf = math.floor(x), math.floor(y)
    fx, fy = x - xf, y - yf
    i, j = int(xf) % nx, int(yf) % ny
    i1, j1 = (i + 1) % nx, (j + 1) % ny
    a = (v[k, j, i] * (1 - fx) + v[k, j, i1] * fx) * (1 - fy) + (v[k, j1, i] * (1 - fx) + v[k, j1, i1] * fx) * fy
    b = (v[k1, j, i] * (1 - fx) + v[k1, j, i1] * fx) * (1 - fy) + (v[k1, j1, i] * (1 - fx) + v[k1, j1, i1] * fx) * fy
    return a * (1 - fz) + b * fz


@njit(parallel=True, fastmath=True)
def sun_depth(ext, dx, dz, sx, sy, sz):
    """Optical depth from every cell to the sun, layer by layer from the top."""
    nz, ny, nx = ext.shape
    out = np.zeros_like(ext)
    ox, oy = sx / sz * dz / dx, sy / sz * dz / dx      # cells towards the sun per layer
    ds = dz / sz
    for k in range(nz - 2, -1, -1):
        for j in prange(ny):
            for i in range(nx):
                x, y = i + ox, j + oy
                xf, yf = math.floor(x), math.floor(y)
                fx, fy = x - xf, y - yf
                a, b = int(xf) % nx, int(yf) % ny
                a1, b1 = (a + 1) % nx, (b + 1) % ny
                up = (out[k + 1, b, a] * (1 - fx) + out[k + 1, b, a1] * fx) * (1 - fy) + (out[k + 1, b1, a] * (1 - fx) + out[k + 1, b1, a1] * fx) * fy
                e = (ext[k + 1, b, a] * (1 - fx) + ext[k + 1, b, a1] * fx) * (1 - fy) + (ext[k + 1, b1, a] * (1 - fx) + ext[k + 1, b1, a1] * fx) * fy
                out[k, j, i] = up + 0.5 * (e + ext[k, j, i]) * ds
    return out


@njit(inline="always")
def _hg(c, g):
    return (1 - g * g) / (4 * math.pi * (1 + g * g - 2 * g * c) ** 1.5)


@njit(parallel=True, fastmath=True)
def render(ext, rain, tau, shade, top, dx, dz, cam, fwd, right, up, tan_half, w, h, sun, suncol, skycol, horizon, zenith, sea, haze, far, step):
    """Radiance (h, w, 3). ext, rain: extinction of cloud and rain (1/m); tau, shade: optical depth towards the sun and straight up; top: cloudy layers end here (m)."""
    nz, ny, nx = ext.shape
    img = np.zeros((h, w, 3), np.float32)
    for jp in prange(h):
        for ip in range(w):
            a = (2 * (ip + 0.5) / w - 1) * tan_half * w / h
            b = (1 - 2 * (jp + 0.5) / h) * tan_half
            d = fwd + a * right + b * up
            d = d / math.sqrt(d[0] ** 2 + d[1] ** 2 + d[2] ** 2)
            c = d[0] * sun[0] + d[1] * sun[1] + d[2] * sun[2]
            phase = 0.75 * _hg(c, 0.75) + 0.25 * _hg(c, -0.2)
            soft = 0.5 * _hg(c, 0.35) + 0.5 / (4 * math.pi)
            flat = 1.0 / (4 * math.pi)
            # part of the ray inside the cloudy layer
            t0, t1 = 0.0, far
            ground = False
            if d[2] < -1e-5:
                t1 = min(far, -cam[2] / d[2])
                ground = -cam[2] / d[2] <= far
                if cam[2] > top:
                    t0 = (cam[2] - top) / -d[2]
            elif d[2] > 1e-5:
                t1 = min(far, (top - cam[2]) / d[2]) if cam[2] < top else 0.0
            elif cam[2] > top:
                t1 = 0.0
            # noise that does not change with time hides the steps
            s = math.sin(ip * 12.9898 + jp * 78.233) * 43758.5453
            s -= math.floor(s)
            T, r0, r1, r2 = 1.0, 0.0, 0.0, 0.0
            t = t0 + s * step
            hz = 0.0
            while t < t1:
                ds = step * (1 + t / 30000.0)
                x, y, z = (cam[0] + t * d[0]) / dx - 0.5, (cam[1] + t * d[1]) / dx - 0.5, (cam[2] + t * d[2]) / dz - 0.5
                e = _at(ext, x, y, z, nz, ny, nx)
                q = _at(rain, x, y, z, nz, ny, nx)
                if e + q > 2e-6:
                    od = _at(tau, x, y, z, nz, ny, nx)
                    # sunlight of three orders of scattering (Wrenninge's approximation), then light from the sky
                    L = math.exp(-od) * phase + 0.42 * math.exp(-0.25 * od) * soft + 0.10 * math.exp(-0.05 * od) * flat
                    amb = 0.35 + 0.65 * math.exp(-0.12 * _at(shade, x, y, z, nz, ny, nx))
                    dT = math.exp(-(e + q) * ds)
                    hz = math.exp(-(t / haze) ** 2)
                    wgt = T * (1 - dT)
                    el = e / (e + q)
                    for m in range(3):
                        v = 4 * math.pi * L * suncol[m] + amb * skycol[m]
                        v = v * el + (1 - el) * (0.35 * v + 0.25 * skycol[m])
                        v = v * hz + horizon[m] * (1 - hz)
                        if m == 0: r0 += wgt * v
                        elif m == 1: r1 += wgt * v
                        else: r2 += wgt * v
                    T *= dT
                    if T < 0.004:
                        break
                t += ds
            if T >= 0.004:
                if ground:
                    tg = -cam[2] / d[2]
                    x, y = (cam[0] + tg * d[0]) / dx - 0.5, (cam[1] + tg * d[1]) / dx - 0.5
                    sh = math.exp(-0.8 * _at(tau, x, y, 0.0, nz, ny, nx))
                    f = 0.02 + 0.98 * (1 + d[2]) ** 5                       # Fresnel
                    hx, hy, hzv = sun[0] - d[0], sun[1] - d[1], sun[2] - d[2]
                    hn = hzv / math.sqrt(hx * hx + hy * hy + hzv * hzv)
                    tan2 = 1 / (hn * hn) - 1
                    glint = 0.11 * math.exp(-tan2 / 0.045) / (hn ** 4) * sh * min(1.0, 4 * f + 0.1)   # rough sea, wind of about 8 m/s
                    hz = math.exp(-(tg / haze) ** 2)
                    for m in range(3):
                        v = sea[m] * (0.45 + 0.55 * sh) + 0.55 * f * zenith[m] + glint * suncol[m]
                        v = v * hz + horizon[m] * (1 - hz)
                        if m == 0: r0 += T * v
                        elif m == 1: r1 += T * v
                        else: r2 += T * v
                else:
                    u = max(d[2], 0.0) ** 0.5
                    for m in range(3):
                        v = horizon[m] * (1 - u) + zenith[m] * u
                        if m == 0: r0 += T * v
                        elif m == 1: r1 += T * v
                        else: r2 += T * v
            img[jp, ip, 0], img[jp, ip, 1], img[jp, ip, 2] = r0, r1, r2
    return img


def extinction(lwc, re):
    """Visible extinction (1/m) of liquid water lwc (kg/m3) in drops of effective radius re (m)."""
    return (1.5 * lwc / (1000.0 * re)).astype(np.float32)


def scene(qc, qr, rho, dx, dz, cam, look, fov=40.0, size=(1920, 1080), sun_el=32.0, sun_az=250.0, haze=40e3, far=70e3, step=None, rain_gain=1.0, ss=1, smooth=0.0):
    """8-bit picture of cloud water qc and rain qr (kg/kg, z y x). cam and look in m; sun_az clockwise from north (+y)."""
    r = rho[:, None, None].astype(np.float32)
    ext, rain = extinction(qc * r, 12e-6), extinction(qr * r, 400e-6) * np.float32(rain_gain)
    ext[ext < 1e-5] = 0
    if smooth:
        ext, rain = (gaussian_filter(a, (smooth * dx / dz, smooth, smooth), mode=("nearest", "wrap", "wrap")) for a in (ext, rain))
    top = min((np.nonzero((ext + rain).reshape(len(rho), -1).max(1) > 1e-6)[0].max(initial=0) + 2), len(rho)) * dz
    el, az = math.radians(sun_el), math.radians(sun_az)
    sun = np.array([math.cos(el) * math.sin(az), math.cos(el) * math.cos(az), math.sin(el)])
    tau = sun_depth(ext + rain, dx, dz, *sun)
    shade = sun_depth(ext + rain, dx, dz, 0.0, 0.0, 1.0)
    cam, look = np.array(cam, float), np.array(look, float)
    f = look - cam; f /= np.linalg.norm(f)
    rt = np.cross(f, [0, 0, 1.0]); rt /= np.linalg.norm(rt)
    up = np.cross(rt, f)
    w, h = size[0] * ss, size[1] * ss
    img = render(ext, rain, tau, shade, top, dx, dz, cam, f, rt, up, math.tan(math.radians(fov) / 2), w, h, sun,
                 np.array([1.12, 0.93, 0.70]) * 1.55, np.array([0.15, 0.21, 0.29]), np.array([0.74, 0.67, 0.58]), np.array([0.11, 0.23, 0.38]),
                 np.array([0.006, 0.024, 0.055]), haze, far, step or dz)
    if ss > 1:
        img = img.reshape(size[1], ss, size[0], ss, 3).mean((1, 3))
    img = img * 0.78
    img = img * (2.51 * img + 0.03) / (img * (2.43 * img + 0.59) + 0.14)      # film curve (Narkowicz)
    img = np.clip(img, 0, 1) ** (1 / 2.1)
    img = np.clip(img * np.array([1.015, 1.0, 0.955]), 0, 1)
    noise = np.random.default_rng(0).random(img.shape[:2])[..., None]          # hides the steps of 8-bit colour in the sky
    return np.minimum(img * 255 + noise, 255).astype(np.uint8)
