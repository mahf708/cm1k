"""Shared parts of the gallery scripts: colours, text, cloud optics, films."""
import os, subprocess
import numpy as np
from PIL import Image, ImageDraw, ImageFont
import matplotlib

IVORY, PAPER, NAVY, INK = (245, 239, 223), (250, 246, 236), (16, 40, 63), (38, 48, 60)
DUST, SIENNA, MUTED = (121, 153, 170), (185, 102, 72), (120, 122, 118)
RE, G = 12e-6, 0.85     # effective radius of cloud drops (m), asymmetry parameter


def font(size, style="regular"):
    name = {"regular": "STIXGeneral.ttf", "bold": "STIXGeneralBol.ttf", "italic": "STIXGeneralItalic.ttf"}[style]
    return ImageFont.truetype(os.path.join(matplotlib.get_data_path(), "fonts/ttf", name), size)


def ramp(*stops):
    """Colour table from (position, rgb) stops; returns f(x in 0..1) -> rgb float array."""
    p = np.array([s[0] for s in stops], float)
    c = np.array([s[1] for s in stops], float)
    t = np.linspace(0, 1, 1024)
    table = np.stack([np.interp(t, p, c[:, k]) for k in range(3)], 1).astype(np.float32)
    return lambda x: table[np.clip(np.nan_to_num(x) * 1023, 0, 1023).astype(int)]


SEA = np.array((15, 38, 62), np.float32)
CLOUD = ramp((0, (15, 38, 62)), (0.25, (84, 113, 136)), (0.55, (184, 192, 192)), (0.8, (238, 232, 216)), (1, (255, 251, 240)))
# cold and dry to warm and moist
DIVERGE = ramp((0, (16, 40, 63)), (0.25, (82, 119, 143)), (0.5, (243, 237, 222)), (0.75, (205, 146, 112)), (1, (138, 62, 42)))
WIND = ramp((0, (24, 58, 88)), (0.3, (122, 154, 172)), (0.5, (247, 242, 230)), (0.7, (217, 158, 122)), (1, (150, 66, 44)))


def optical_depth(cwp):
    """Cloud water path in kg/m2 to visible optical depth."""
    return 1.5 * cwp / (1000.0 * RE)


def albedo(cwp):
    """Two-stream albedo of a cloud over a black sea (conservative scattering)."""
    t = (1 - G) * optical_depth(cwp)
    return t / (t + 2 / np.sqrt(3))


def shift(a, dy, dx):
    """Periodic shift by a fraction of a cell."""
    iy, ix = int(np.floor(dy)), int(np.floor(dx))
    fy, fx = dy - iy, dx - ix
    r = lambda p, q: np.roll(a, (iy + p, ix + q), (0, 1))
    return (1 - fy) * ((1 - fx) * r(0, 0) + fx * r(0, 1)) + fy * ((1 - fx) * r(1, 0) + fx * r(1, 1))


def seen_from_above(cwp, ctop, cbase, dx, elevation=38.0, azimuth=305.0):
    """Cloud albedo from above over a navy sea, lit by a low sun.

    Albedo is physical (optical_depth, albedo). The shadow is geometry: each
    column between cbase and ctop blocks the sun by its optical depth. The relief
    of the cloud tops is a plain slope shading. Returns float rgb 0..255.
    """
    el, az = np.radians(elevation), np.radians(azimuth)
    sx, sy = np.sin(az), np.cos(az)                 # towards the sun; x to the east (right), y to the north
    per_m = 1 / np.tan(el) / dx                     # cells of shadow per metre of height
    a = albedo(cwp)
    tau = optical_depth(cwp)
    dz = max(dx * np.tan(el) * 0.7, 40.0)
    path = np.zeros_like(cwp)                       # optical depth between the sea and the sun
    depth = np.maximum(ctop - cbase, dz)
    top = float(ctop.max())
    for z in np.arange(0.5 * dz, top + dz, dz):
        layer = np.where((cbase <= z) & (z < np.maximum(ctop, cbase + dz)) & (ctop > 0), tau * dz / depth, 0)
        if layer.any():
            path += shift(layer, -z * per_m * sy, -z * per_m * sx)
    light = 0.42 + 0.58 * np.exp(-0.35 * path)      # forward scattering and sky light soften the shadow
    # relief: slope of the cloud top towards the sun
    h = ctop
    for _ in range(2):
        h = 0.5 * h + 0.125 * (np.roll(h, 1, 0) + np.roll(h, -1, 0) + np.roll(h, 1, 1) + np.roll(h, -1, 1))
    gy, gx = (np.roll(h, -1, 0) - np.roll(h, 1, 0)) / (2 * dx), (np.roll(h, -1, 1) - np.roll(h, 1, 1)) / (2 * dx)
    n = 1 / np.sqrt(1 + 0.35 * (gx ** 2 + gy ** 2))
    lit = n * (np.sin(el) + 0.6 * np.cos(el) * -(gx * sx + gy * sy)) / np.sin(el)
    relief = np.clip(0.80 + 0.20 * lit, 0.55, 1.12)
    sea = SEA * light[..., None]
    veil = CLOUD(np.clip(a / 0.72, 0, 1) * relief) 
    w = np.clip(a / 0.12, 0, 1)[..., None]          # thin cloud: the shaded sea shows through
    return np.clip((1 - w) * (sea + (CLOUD(a / 0.72) - SEA)) + w * veil, 0, 255)


def picture(rgb, size):
    """Array with y upwards to an image of size x size."""
    im = Image.fromarray(np.clip(rgb[::-1], 0, 255).astype(np.uint8))
    return im if im.size == (size, size) else im.resize((size, size), Image.LANCZOS if size < im.size[0] else Image.BICUBIC)


def scale_bar(draw, x, y, length, label, color=IVORY, size=26, edge=None):
    if edge:
        draw.line((x - 3, y, x + length + 3, y), fill=edge, width=9)
    draw.line((x, y, x + length, y), fill=color, width=3)
    for q in (x, x + length):
        draw.line((q, y - 6, q, y + 6), fill=color, width=3)
    draw.text((x + length / 2, y - 12), label, font=font(size), fill=color, anchor="mb", stroke_width=3 if edge else 0, stroke_fill=edge)


def clock(seconds):
    m = int(round(seconds / 60))
    return f"{m // 60:d} h {m % 60:02d} min"


class Film:
    """H.264 film from PIL images."""
    def __init__(self, path, size, fps=24, crf=18):
        ff = os.environ.get("FFMPEG", "ffmpeg")
        self.path = path
        self.p = subprocess.Popen([ff, "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{size[0]}x{size[1]}", "-r", str(fps), "-i", "-",
                                   "-c:v", "libx264", "-preset", "slow", "-crf", str(crf), "-pix_fmt", "yuv420p", "-movflags", "+faststart", path], stdin=subprocess.PIPE)

    def add(self, im):
        self.p.stdin.write(im.convert("RGB").tobytes())

    def close(self):
        self.p.stdin.close()
        if self.p.wait():
            raise RuntimeError("ffmpeg failed for " + self.path)
