"""The six feature icons of the landing page, 24x24, drawn with the family's brush (GIDEON's icons.py construction).

Ink for the drawing, madder (acc) for the one stroke that carries the meaning, mesh for an axis. Written by bundle.py
as docs/public/icons/<name>.svg and <name>-dark.svg.
"""
import math
from brush import stroke, dot, arc, Layer


def P(L, kind, x, y, s, role, seed, op=None):
    if kind == "stone":
        L.add(role, dot(x, y, s, seed=seed, squash=0.78, angle=0.3, rough=0.12), op)
    elif kind == "ring":
        a0 = (seed % 7) * 0.9
        L.add(role, stroke(arc(x, y, s * 0.82, a0, a0 + 2 * math.pi * 0.86, 24), s * 0.55, seed=seed, step=0.12,
                           rise=0.1, tail=0.3, tail_min=0.25), op)


def S(L, pts, w, role, seed, op=None, **kw):
    kw.setdefault("step", 0.18)
    kw.setdefault("tail_min", 0.3)
    L.add(role, stroke(pts, w, seed=seed, **kw), op)


# the titles of the features, in the order of docs/index.md; NAMES are the files
ICONS = ["The exact solution as the reference", "Bitwise against a frozen reference", "Called from inside your loops",
         "Layered for any gas", "Verified in a scheme", "Three compilers, CPU and GPU"]
NAMES = ["exact", "bitwise", "loops", "layers", "scheme", "cpu-gpu"]


def icon(i, wm=1.0):
    L = Layer()
    sd = 37 * i + 11
    if i == 0:  # the Riemann fan in the x-t plane: rarefaction, contact, shock (madder)
        S(L, [(2.5, 19.6), (21.5, 19.4)], 1.0 * wm, "mesh", sd, rise=0.05, tail_min=0.4)
        for k, (x, y) in enumerate(((2.6, 9.0), (4.4, 6.4), (6.8, 4.6))):
            S(L, [(11.6, 19.0), (x, y)], 1.0 * wm, "ink", sd + 1 + k, rise=0.05, tail_min=0.2)
        S(L, [(12.0, 19.0), (14.4, 4.2)], 1.3 * wm, "ink", sd + 5, rise=0.05, tail_min=0.25)
        S(L, [(12.4, 19.0), (20.6, 5.0)], 2.0 * wm, "acc", sd + 6, rise=0.05, press=0.3, tail_min=0.3)
    elif i == 1:  # the same bits twice: 1 0 1 1 in ink, the same in madder
        for row, (y, role) in enumerate(((7.2, "ink"), (16.8, "acc"))):
            for k, (x, bit) in enumerate(((4.6, 1), (9.5, 0), (14.5, 1), (19.4, 1))):
                if bit:
                    S(L, [(x, y - 3.2), (x, y + 3.2)], 1.6 * wm, role, sd + 10 * row + k, rise=0.05, tail_min=0.5)
                else:  # a zero: an open ellipse as tall as the ones
                    a0 = math.radians(-100)
                    oval = [(x + 1.7 * math.cos(a0 + t), y + 2.9 * math.sin(a0 + t))
                            for t in (2 * math.pi * 0.9 * j / 27 for j in range(28))]
                    S(L, oval, 1.2 * wm, role, sd + 10 * row + k, step=0.12, rise=0.1, tail=0.3, tail_min=0.35)
    elif i == 2:  # a loop around one kernel
        S(L, arc(12, 12, 8.0, math.radians(-50), math.radians(245), 30), 1.6 * wm, "ink", sd, rise=0.05,
          tail_min=0.5)
        ex, ey = 12 + 8.0 * math.cos(math.radians(245)), 12 + 8.0 * math.sin(math.radians(245))
        S(L, [(ex - 3.0, ey + 0.4), (ex, ey), (ex + 0.4, ey + 3.0)], 1.3 * wm, "ink", sd + 1, rise=0.05,
          tail_min=0.5)
        P(L, "stone", 12, 12, 2.4, "acc", sd + 2)
    elif i == 3:  # three layers: core, speeds, entry points (madder) on top
        S(L, [(2.8, 18.6), (21.2, 18.4)], 2.0 * wm, "ink", sd, rise=0.05, press=0.3, tail_min=0.5)
        S(L, [(5.4, 12.2), (18.6, 12.0)], 2.0 * wm, "ink", sd + 1, rise=0.05, press=0.3, tail_min=0.5)
        S(L, [(8.2, 5.8), (15.8, 5.6)], 2.0 * wm, "acc", sd + 2, rise=0.05, press=0.3, tail_min=0.5)
    elif i == 4:  # a shock tube: the exact profile in ink, the scheme's cells in madder
        prof = [(2.5, 6.5), (7.5, 6.5), (11.0, 11.5), (15.0, 11.5), (15.0, 17.5), (21.5, 17.5)]
        for q in range(len(prof) - 1):
            S(L, [prof[q], prof[q + 1]], 1.1 * wm, "ink", sd + q, rise=0.05, tail=0.15, tail_min=0.55)
        for k, (x, y) in enumerate(((4.0, 8.6), (7.0, 8.6), (10.0, 12.2), (13.0, 13.6), (16.3, 16.0), (19.5, 15.6))):
            P(L, "stone", x, y, 1.15, "acc", sd + 20 + k)
    elif i == 5:  # a chip with its pins
        for a, b in (((6, 6), (18, 6)), ((18, 6), (18, 18)), ((18, 18), (6, 18)), ((6, 18), (6, 6))):
            S(L, [a, b], 1.5 * wm, "ink", sd + int(a[0] + b[1]), rise=0.05, tail_min=0.6)
        for y in (9, 12, 15):
            S(L, [(2, y), (4.6, y)], 1.0 * wm, "ink", sd + y, tail_min=0.5)
            S(L, [(19.4, y), (22, y)], 1.0 * wm, "ink", sd + y + 50, tail_min=0.5)
        P(L, "stone", 12, 12, 2.0, "acc", sd + 99)
    return L
