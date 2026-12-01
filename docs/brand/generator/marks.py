"""RUTH's mark, Aze · Akane: two paddies, the ridge between them, water crossing it in madder. 64x64 viewBox.

The Sumi family's grammar (SETH, SELAH, GIDEON, ADAM): ink strokes on a sumi-dashed AMR ground, one accent, a carved
seal lower right. The picture is the Riemann problem: two states (the paddies, their water at two levels), the face
between them (the ridge, aze 畦), and the flux across it (the water that crosses the ridge, in akane 茜, madder). The
AMR ground refines where the water crosses: the mesh is finest at the face.

`amr_dashed` and the seal's construction are GIDEON's (docs/brand/generator/marks.py there); the brush is the family's
(`brush.py`, verbatim).
"""
import math, random
import numpy as np
from brush import stroke, dot, Layer

AMR_OPS = (0.186, 0.384, 0.62)


def amr_dashed(L, r1, r2, seed=11):
    """Sumi-dashed AMR ground (GIDEON's): every cell edge its own brush dash, nodes left bare. Three levels:
    h=16 faint, h=8 in r1, h=4 in r2, darker as they refine."""
    rng = random.Random(seed)
    def dash(p, q, w, op, dry):
        prof = lambda t: (0.55 + 0.45 * np.clip(t / 0.18, 0, 1)) * (1 + 0.25 * np.exp(-((t - 0.1) / 0.08) ** 2)) * (1 - 0.75 * np.clip((t - 0.7) / 0.3, 0, 1))
        mx, my = (p[0] + q[0]) / 2, (p[1] + q[1]) / 2
        nx, ny = -(q[1] - p[1]), q[0] - p[0]
        ln = math.hypot(nx, ny) + 1e-9
        b = rng.uniform(-0.18, 0.18)
        m = (mx + nx / ln * b, my + ny / ln * b)
        L.add("mesh", stroke([p, m, q], w, seed=rng.randint(0, 10**6), step=0.3, profile=prof, wobble=0.12,
                             bristles=3 if dry else 1, kasure=dry), op)
    def edges(h, a0, b0, a1, b1, skip, per, gap, w, op, dry, horizontal):
        lines = [v for v in range((b0 if horizontal else a0), (b1 if horizontal else a1) + 1, h) if v not in skip]
        lo, hi = (a0, a1) if horizontal else (b0, b1)
        for v in lines:
            if v <= 0 or v >= 64:
                continue
            for s in range(lo, hi, h):
                seg = h / per
                for k in range(per):
                    u0 = s + k * seg + gap * rng.uniform(0.7, 1.3)
                    u1 = s + (k + 1) * seg - gap * rng.uniform(0.7, 1.3)
                    if rng.random() < 0.5:
                        u0, u1 = u1, u0
                    j = rng.uniform(-0.12, 0.12)
                    if horizontal:
                        dash((u0, v + j), (u1, v - j), w, op, dry)
                    else:
                        dash((v + j, u0), (v - j, u1), w, op, dry)
    for hz in (True, False):
        edges(16, 0, 0, 64, 64, set(), 2, 1.0, 0.7, AMR_OPS[0], 0.25, hz)
    a0, b0, a1, b1 = r1
    for hz in (True, False):
        edges(8, a0, b0, a1, b1, {v for v in range(0, 65, 16)}, 1, 0.8, 0.6, AMR_OPS[1], 0.0, hz)
    a0, b0, a1, b1 = r2
    for hz in (True, False):
        edges(4, a0, b0, a1, b1, {v for v in range(0, 65, 8)}, 1, 0.6, 0.5, AMR_OPS[2], 0.0, hz)


def seal(L, x=52.7, y=53.6, s=9.3, seed=3):
    """Carved seal, lower right: a square in the accent with a rectilinear R cut out (evenodd: the square, the R as a
    hole, the R's counter filled again)."""
    rng = random.Random(seed)
    j = lambda: rng.uniform(-0.18, 0.18)
    outer = [(x + j(), y + j()), (x + s + j(), y - 0.12 + j()), (x + s + 0.1 + j(), y + s + j()), (x + j() - 0.05, y + s + 0.1 + j())]
    r = [(0.22, 0.2), (0.70, 0.2), (0.80, 0.29), (0.80, 0.45), (0.70, 0.54), (0.63, 0.54), (0.82, 0.8), (0.65, 0.8),
         (0.47, 0.54), (0.38, 0.54), (0.38, 0.8), (0.22, 0.8)]
    counter = [(0.38, 0.33), (0.64, 0.33), (0.64, 0.42), (0.38, 0.42)]
    jj = lambda u, v: (x + u * s + rng.uniform(-.06, .06), y + v * s + rng.uniform(-.06, .06))
    L.add("acc", [np.array(outer), np.array([jj(u, v) for u, v in r]), np.array([jj(u, v) for u, v in counter])], None,
          evenodd=True)


# the geometry shared by the full mark and the small one
RIDGE = [(30.6, 6.5), (32.4, 20.0), (31.4, 34.0), (33.2, 47.0), (32.2, 58.5)]        # the aze, top to bottom
WATER = [(9.0, 30.5), (20.0, 32.0), (29.0, 34.2), (34.5, 36.4), (44.0, 39.4), (55.5, 40.6)]  # left to right, a fall


def ridge_profile(t):
    return (0.5 + 0.5 * np.clip(t / 0.06, 0, 1)) * (1 + 0.18 * np.sin(np.pi * t * 2.2)) * (1 - 0.6 * np.clip((t - 0.9) / 0.1, 0, 1))


def mark_aze():
    """The full mark: the ground refined at the crossing, the paddies' water lines at two levels (the left one higher:
    the dam-break problem), the ridge in one wet stroke, the madder water over it, the seal."""
    L = Layer()
    amr_dashed(L, (16, 16, 48, 48), (24, 24, 40, 40))
    # the left paddy: three water lines, the level high
    for k, (y, x0, x1) in enumerate(((17.5, 6.5, 26.0), (23.8, 8.5, 25.5), (44.5, 7.0, 25.0))):
        L.add("ink", stroke([(x0, y), ((x0 + x1) / 2, y - 0.5), (x1, y + 0.2)], 1.7 - 0.15 * k, seed=1500 + k, step=0.3,
                            rise=0.08, tail=0.3, tail_min=0.2, press=0.25, bristles=2, kasure=0.2))
    # the right paddy: its water lower
    for k, (y, x0, x1) in enumerate(((27.0, 38.0, 57.0), (48.5, 39.0, 55.5), (54.5, 38.5, 49.0))):
        L.add("ink", stroke([(x0, y), ((x0 + x1) / 2, y + 0.5), (x1, y - 0.2)], 1.7 - 0.15 * k, seed=1600 + k, step=0.3,
                            rise=0.08, tail=0.3, tail_min=0.2, press=0.25, bristles=2, kasure=0.2))
    # the ridge, the face: one loaded stroke, dry at its end
    L.add("ink", stroke(RIDGE, 5.4, seed=1200, step=0.3, profile=ridge_profile, wobble=0.07, bristles=7, kasure=0.3))
    # the water that crosses it: the flux, in madder
    L.add("acc", stroke(WATER, 2.5, seed=1300, step=0.3, rise=0.06, tail=0.4, tail_min=0.12, press=0.3, bristles=3,
                        kasure=0.12))
    # two drops where it spills over the ridge
    L.add("acc", dot(36.6, 41.4, 0.75, seed=1401, squash=0.8, rough=0.15, tail=0.3, angle=math.radians(70)))
    L.add("acc", dot(38.4, 44.6, 0.5, seed=1402, squash=0.8, rough=0.15, tail=0.3, angle=math.radians(70)))
    seal(L)
    return L


def mark_small():
    """Navbar and favicon: the ridge and the water only, strokes thickened for 16-32 px."""
    L = Layer()
    L.add("ink", stroke(RIDGE, 7.4, seed=1200, step=0.3, profile=ridge_profile, wobble=0.04))
    L.add("acc", stroke(WATER, 4.4, seed=1300, step=0.3, rise=0.05, tail=0.35, tail_min=0.3, press=0.3))
    return L
