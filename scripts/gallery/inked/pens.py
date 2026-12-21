"""Pen work on top of the painted block: rulers, letters, rain, boats, a whale, balloons (cairo)."""
import math
import cairo
import numpy as np
import inkblock as B

INK = (31 / 255, 42 / 255, 68 / 255)
CREAM = (1.0, 0.98, 0.925)


class Pens:
    def __init__(s, w, h, cam, dist, boil=0):
        s.w, s.h, s.c, s.dist, s.u, s.b = w, h, cam, dist, h / 1080, boil % 4
        s.surf = cairo.ImageSurface(cairo.FORMAT_ARGB32, w, h)
        s.x = cairo.Context(s.surf)
        s.x.set_line_cap(cairo.LINE_CAP_ROUND); s.x.set_line_join(cairo.LINE_JOIN_ROUND)

    def at(s, p):
        return B.project(s.c, np.atleast_2d(p), s.w, s.h)

    def seen(s, X, Y, t, slack=60.0):
        i, j = np.clip(X.astype(int), 0, s.w - 1), np.clip(Y.astype(int), 0, s.h - 1)
        return (t < s.dist[j, i] + slack) & (X >= 0) & (Y >= 0) & (X < s.w) & (Y < s.h)

    def wob(s, X, Y, a=0.9):
        """Slow pen wobble in pixels that changes with the boil."""
        k = s.b * 1.7
        return X + a * s.u * np.sin(Y / (23 * s.u) + k) + 0.5 * a * s.u * np.sin(X / (11 * s.u) + 2 * k), Y + a * s.u * np.sin(X / (27 * s.u) + 1.3 * k)

    def line(s, p, q, width=1.6, col=INK, alpha=0.9, dash=None, hide=True, n=None, slack=60.0):
        p, q = np.asarray(p, float), np.asarray(q, float)
        n = n or max(8, int(np.linalg.norm(q - p) / 60))
        P = p + np.linspace(0, 1, n)[:, None] * (q - p)
        s.path(P, width, col, alpha, dash, hide, slack)

    def path(s, P, width=1.6, col=INK, alpha=0.9, dash=None, hide=True, slack=60.0):
        X, Y, t = s.at(P)
        ok = s.seen(X, Y, t, slack) if hide else np.ones(len(X), bool)
        X, Y = s.wob(X, Y)
        x = s.x
        x.set_source_rgba(*col, alpha); x.set_line_width(width * s.u)
        x.set_dash([d * s.u for d in dash] if dash else [])
        down = False
        for a, b, o in zip(X, Y, ok):
            if o and down: x.line_to(a, b)
            elif o: x.move_to(a, b)
            down = o
        x.stroke(); x.set_dash([])

    def text(s, X, Y, msg, size=26, font="Patrick Hand", col=INK, alpha=0.95, anchor="l", angle=0.0, halo=True):
        x = s.x
        x.save()
        x.select_font_face(font); x.set_font_size(size * s.u)
        e = x.text_extents(msg)
        x.translate(X, Y); x.rotate(angle)
        x.move_to({"l": 0, "m": -e.x_advance / 2, "r": -e.x_advance}[anchor], 0)
        x.text_path(msg)
        if halo:
            x.set_source_rgba(0.94, 0.894, 0.796, 0.75); x.set_line_width(5 * s.u); x.stroke_preserve()
        x.set_source_rgba(*col, alpha); x.fill(); x.restore()

    def edge_text(s, p, q, msg, size=26, off=30, **k):
        """Letters along the edge p-q of the block, moved off to the outside of the page."""
        X, Y, _ = s.at([p, q])
        if X[0] > X[1]: X, Y = X[::-1], Y[::-1]
        a = math.atan2(Y[1] - Y[0], X[1] - X[0])
        s.text(X.mean() - off * s.u * math.sin(a), Y.mean() + off * s.u * math.cos(a), msg, size, anchor="m", angle=a, **k)

    def ruler(s, L, heights, az, step=1000):
        """Height ruler on the corner of the block that stands at the right-hand end of the view."""
        cs = [(0, 0), (L, 0), (L, L), (0, L)]
        X = [s.at((*c, 0))[0][0] for c in cs]
        c = cs[int(np.argmax(X))]
        top = heights[-1]
        s.line((*c, 0), (*c, top), 1.7)
        for z in heights:
            x, y, t = s.at((*c, z))
            s.x.set_source_rgba(*INK, 0.9); s.x.set_line_width(1.7 * s.u)
            s.x.move_to(x[0] - 1 * s.u, y[0]); s.x.line_to(x[0] + 11 * s.u, y[0]); s.x.stroke()
            if z: s.text(x[0] + 18 * s.u, y[0] + 8 * s.u, f"{z // 1000} km" if z % 1000 == 0 else f"{z} m", 24)

    def boat(s, p, size, t, heel=0.0):
        """A paper boat, drawn upright on the page. size in px at 1080 lines."""
        X, Y, d = s.at(p)
        if not s.seen(X, Y - 6 * s.u, d, 400)[0]: return
        x = s.x; x.save(); x.translate(X[0], Y[0] + 1.2 * s.u * math.sin(t * 2.1)); x.rotate(0.07 * math.sin(t * 1.6) + heel); x.scale(size * s.u, size * s.u)
        hull = [(-1, -0.42), (-0.55, 0.08), (0.55, 0.08), (1, -0.42), (0.36, -0.30), (0, -1.05), (-0.36, -0.30)]
        x.move_to(*hull[0]); [x.line_to(*q) for q in hull[1:]]; x.close_path()
        x.set_source_rgba(*CREAM, 1); x.fill_preserve(); x.set_source_rgba(*INK, 1); x.set_line_width(1.5 / size); x.stroke()
        x.move_to(0, -1.05); x.line_to(0.36, -0.30); x.line_to(0, -0.24); x.close_path(); x.set_source_rgba(0.80, 0.40, 0.27, 0.95); x.fill_preserve(); x.set_source_rgba(*INK, 1); x.stroke()
        x.move_to(-0.36, -0.30); x.line_to(0, -0.24); x.line_to(0.36, -0.30); x.stroke()
        x.move_to(-1.0, 0.22); x.curve_to(-0.6, 0.12, -0.3, 0.32, 0.0, 0.22); x.curve_to(0.3, 0.12, 0.6, 0.32, 1.0, 0.22); x.set_source_rgba(*CREAM, 0.8); x.stroke()
        x.restore()

    def whale(s, X, Y, size, t, flip=1, angle=0.0):
        """A small whale in the cut side of the water, cream line on navy."""
        x = s.x; x.save(); x.translate(X, Y); x.rotate(angle); x.scale(flip * size * s.u, size * s.u)
        w = 0.10 * math.sin(t * 1.9)
        x.move_to(-1.0, 0.0)
        x.curve_to(-1.0, -0.42, -0.25, -0.50, 0.25, -0.24); x.curve_to(0.55, -0.10, 0.75, -0.06, 0.95, -0.05 + w)
        x.curve_to(1.05, -0.24 + w, 1.18, -0.30 + w, 1.34, -0.30 + w); x.curve_to(1.28, -0.12 + w, 1.24, 0.0 + w, 1.16, 0.03 + w)
        x.curve_to(1.26, 0.10 + w, 1.30, 0.20 + w, 1.30, 0.28 + w); x.curve_to(1.12, 0.26 + w, 1.0, 0.18 + w, 0.93, 0.07 + w)
        x.curve_to(0.55, 0.22, 0.1, 0.34, -0.45, 0.32); x.curve_to(-0.85, 0.30, -1.0, 0.18, -1.0, 0.0); x.close_path()
        x.set_source_rgba(0.42, 0.55, 0.65, 1); x.fill_preserve(); x.set_source_rgba(*CREAM, 0.95); x.set_line_width(1.5 / size); x.stroke()
        x.move_to(-0.97, 0.10); x.curve_to(-0.7, 0.18, -0.55, 0.12, -0.42, 0.04); x.stroke()
        x.arc(-0.52, -0.08, 0.035, 0, 7); x.set_source_rgba(*CREAM, 1); x.fill()
        x.move_to(-0.2, 0.18); x.curve_to(-0.05, 0.40, 0.12, 0.46, 0.24, 0.44); x.curve_to(0.2, 0.32, 0.12, 0.2, 0.05, 0.16); x.set_source_rgba(0.42, 0.55, 0.65, 1); x.fill_preserve(); x.set_source_rgba(*CREAM, 0.95); x.stroke()
        x.restore()

    def side_spot(s, L, z, frac):
        """A point on the longest visible cut side of the water: page position, slope and room."""
        best = None
        cs = [(0, 0), (L, 0), (L, L), (0, L)]
        for a, b in zip(cs, cs[1:] + cs[:1]):
            p = np.array([a[0] + frac * (b[0] - a[0]), a[1] + frac * (b[1] - a[1]), z])
            n = np.array([(a[1] + b[1]) / 2 - L / 2, (a[0] + b[0]) / 2 - L / 2])
            X, Y, t = s.at([p, (*a, z), (*b, z)])
            if not s.seen(X[:1], Y[:1], t[:1], 80)[0]: continue
            wide = abs(X[1] - X[2])
            if best is None or wide > best[0]:
                q, r = (1, 2) if X[1] < X[2] else (2, 1)
                best = (wide, X[0], Y[0], math.atan2(Y[r] - Y[q], X[r] - X[q]))
        return best

    def onto(s, img):
        a = np.ndarray((s.h, s.w, 4), np.uint8, s.surf.get_data())
        s.surf.flush()
        al = a[..., 3:4].astype(np.float32) / 255
        return img * (1 - al) + a[..., 2::-1].astype(np.float32)
