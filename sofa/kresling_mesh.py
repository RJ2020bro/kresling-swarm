"""Tetrahedral mesh of a closed, thick-walled Kresling unit (pure NumPy, no SOFA needed).

The outer surface is a stack of Kresling storeys (n-gon rings, each turned by `twist` relative to the one below,
alternating direction so the unit stays straight) closed by flat end caps. The inner surface has the same topology,
shrunk by the wall thickness, so every outer triangle pairs with an inner one; each pair is a prism, split into three
tetrahedra with a vertex-order rule that keeps neighbouring prisms conforming. The inner surface is the sealed cavity
that holds the liquid core.

Units: millimetres.
"""
from __future__ import annotations

import numpy as np


def _rings(n, R, H, storeys, twist, z0=0.0):
    pts, rings = [], []
    for s in range(storeys + 1):
        ang = 2 * np.pi * np.arange(n) / n + (twist if s % 2 else 0.0)
        z = z0 + H * s / storeys
        rings.append(list(range(len(pts), len(pts) + n)))
        pts += [(R * np.cos(a), R * np.sin(a), z) for a in ang]
    return pts, rings


def surface(n=6, R=5.0, H=15.0, storeys=3, twist=None):
    """Closed coarse surface: vertices, triangles (outward), and a tag per triangle (0 side, 1 bottom cap, 2 top cap)."""
    twist = np.pi / n * 1.15 if twist is None else twist
    pts, rings = _rings(n, R, H, storeys, twist)
    tris, tags = [], []
    for s in range(storeys):
        lo, hi = rings[s], rings[s + 1]
        up = s % 2 == 0       # which way the upper ring is turned
        for i in range(n):
            a, b = lo[i], lo[(i + 1) % n]
            c, d = hi[i], hi[(i + 1) % n]
            if up:
                tris += [(a, b, d), (a, d, c)]
            else:
                tris += [(a, b, c), (b, d, c)]
            tags += [0, 0]
    cb = len(pts); pts.append((0.0, 0.0, 0.0))
    ct = len(pts); pts.append((0.0, 0.0, H))
    for i in range(n):
        tris.append((cb, rings[0][(i + 1) % n], rings[0][i])); tags.append(1)
        tris.append((ct, rings[-1][i], rings[-1][(i + 1) % n])); tags.append(2)
    P = np.array(pts, float)
    T = np.array(tris, int)
    # make every triangle face outward (away from the axis for side, -z / +z for caps)
    for k, (i, j, l) in enumerate(T):
        nrm = np.cross(P[j] - P[i], P[l] - P[i])
        c = P[[i, j, l]].mean(0)
        ref = np.array([c[0], c[1], 0.0]) if tags[k] == 0 else np.array([0, 0, -1.0 if tags[k] == 1 else 1.0])
        if nrm @ ref < 0:
            T[k] = (i, l, j)
    return P, T, np.array(tags)


def subdivide(P, T, tags, k):
    """Split every triangle into k*k, sharing edge points between neighbours."""
    P = [tuple(p) for p in P]
    index = {}

    def point(i, j, l, a, b):  # barycentric (a, b, k-a-b) over vertices i, j, l
        c = k - a - b
        key = tuple(sorted((v, w) for v, w in ((i, a), (j, b), (l, c)) if w))
        if key not in index:
            x = (np.array(P[i]) * a + np.array(P[j]) * b + np.array(P[l]) * c) / k
            index[key] = len(newP); newP.append(tuple(x))
        return index[key]

    newP = list(P)
    for v in range(len(P)):
        index[((v, k),)] = v
    newT, newtags = [], []
    for (i, j, l), tg in zip(T, tags):
        g = {}
        for a in range(k + 1):
            for b in range(k + 1 - a):
                g[a, b] = point(i, j, l, a, b)
        for a in range(k):
            for b in range(k - a):
                newT.append((g[a + 1, b], g[a, b + 1], g[a, b])); newtags.append(tg)
                if a + b < k - 1:
                    newT.append((g[a + 1, b], g[a + 1, b + 1], g[a, b + 1])); newtags.append(tg)
    return np.array(newP), np.array(newT), np.array(newtags)


def unit_mesh(n=6, R=5.0, H=15.0, storeys=3, wall=0.3, k=3, twist=None):
    """Returns dict: points, tets, outer/inner triangles and their tags, and index sets for loading/fixing."""
    P0, T0, g0 = surface(n, R, H, storeys, twist)
    Po, To, go = subdivide(P0, T0, g0, k)
    # inner surface: same topology, shrunk radially and axially by the wall thickness (caps stay flat)
    Pi = Po.copy()
    Pi[:, :2] = Po[:, :2] * ((R - wall) / R)
    Pi[:, 2] = wall + Po[:, 2] * (H - 2 * wall) / H
    N = len(Po)
    pts = np.vstack([Po, Pi])
    tets = []
    for tri in To:
        b = sorted(tri)                     # global order a < b < c
        a_, b_, c_ = b
        A, B, C = a_ + N, b_ + N, c_ + N
        tets += [(a_, b_, c_, A), (b_, c_, A, B), (c_, A, B, C)]
    tets = np.array(tets)
    # orient every tet positively
    v = np.einsum("ij,ij->i", np.cross(pts[tets[:, 1]] - pts[tets[:, 0]], pts[tets[:, 2]] - pts[tets[:, 0]]), pts[tets[:, 3]] - pts[tets[:, 0]])
    neg = v < 0
    tets[neg, 2], tets[neg, 3] = tets[neg, 3].copy(), tets[neg, 2].copy()
    return dict(points=pts, tets=tets, outer=To, inner=To + N, tags=go, n_surface=N,
                side_outer=np.unique(To[go == 0]),
                bottom=np.unique(np.r_[To[go == 1].ravel(), To[go == 1].ravel() + N]),
                top=np.unique(np.r_[To[go == 2].ravel(), To[go == 2].ravel() + N]), R=R, H=H, wall=wall)


def enclosed_volume(points, tris):
    p = points[tris]
    return np.einsum("ij,ij->i", p[:, 0], np.cross(p[:, 1], p[:, 2])).sum() / 6.0


def tet_volumes(points, tets):
    p = points[tets]
    return np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0]) / 6.0
