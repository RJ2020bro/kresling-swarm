"""Linear bar-and-hinge model of a capped Kresling cell (after Liu & Paulino's MERLIN formulation).

Geometry: a stack of Kresling cells; each ring is a regular n-gon of circumradius R, twisted by
phi and lifted by H from the one below. Side panels are triangulated by the verticals and the
diagonals; each end is closed by a cap (a fan of triangles to a centre node) standing for a thin
sealing membrane, so the cap's bars are soft (`cap_bar_factor`) - it holds the fluid but does not
brace the ring. (With rigid caps the closed surface is a triangulated convex polyhedron and is
already rigid, so a core could add nothing.)

Stiffness: every edge is an axial bar (EA / L); every interior edge is a rotational hinge
(k * L, k per unit length). Cap hinges are stiffer by `cap_factor` (the caps are plates, not
folds). The fluid core enters through the enclosed volume V(x): an incompressible core adds the
constraint dV = 0; a compressible one adds (B / V) * grad V grad V^T, B the bulk modulus.

All quantities are non-dimensional: R = 1 and EA = 1, so `kappa` = k / EA is a length (in
units of R). For a sheet of thickness t, kappa ~ t^2 / (12 L*) — thin sheets have tiny kappa.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


def _dihedral(xi, xj, xk, xl):
    """Signed dihedral angle across the edge j-k between triangles (i, j, k) and (j, k, l)."""
    b0, b1, b2 = xi - xj, xk - xj, xl - xk
    n1, n2 = np.cross(b0, b1), np.cross(b1, b2)
    m1 = np.cross(n1, b1 / np.linalg.norm(b1))
    return np.arctan2(np.dot(m1, n2), np.dot(n1, n2))


def _num_grad(f, x, h=1e-7):
    g = np.zeros_like(x)
    for a in range(x.size):
        d = np.zeros_like(x)
        d.flat[a] = h
        g.flat[a] = (f(x + d) - f(x - d)) / (2 * h)
    return g


@dataclass
class KreslingCell:
    """A capped stack of `cells` Kresling cells (cells + 1 rings), each ring twisted by phi."""
    n: int = 6
    phi: float | None = None  # twist per cell (rad); default 1.15 * pi/n
    H: float = 0.6            # height of one cell / R
    kappa: float = 1e-3       # hinge stiffness per length / EA (in units of R)
    cap_factor: float = 1.0       # cap hinge stiffness relative to fold hinges
    cap_bar_factor: float = 1e-3  # cap in-plane (membrane) stiffness relative to the frame bars
    cells: int = 2
    nodes: np.ndarray = field(init=False)
    bars: list = field(init=False)
    tris: list = field(init=False)

    def __post_init__(self):
        n, m = self.n, self.cells
        if self.phi is None:
            self.phi = np.pi / n * 1.15
        a = 2 * np.pi * np.arange(n) / n
        rings = [np.c_[np.cos(a + r * self.phi), np.sin(a + r * self.phi), np.full(n, r * self.H)]
                 for r in range(m + 1)]
        self.nodes = np.vstack(rings + [[[0, 0, 0]], [[0, 0, m * self.H]]])
        node = lambda r, i: r * n + i % n  # noqa: E731
        cb, ct = (m + 1) * n, (m + 1) * n + 1
        self.ring_nodes = [[node(r, i) for i in range(n)] for r in range(m + 1)]
        tris = []
        for r in range(m):  # outward-oriented side triangles
            for i in range(n):
                tris.append((node(r, i), node(r, i + 1), node(r + 1, i)))
                tris.append((node(r, i + 1), node(r + 1, i + 1), node(r + 1, i)))
        for i in range(n):
            tris.append((cb, node(0, i + 1), node(0, i)))
            tris.append((ct, node(m, i), node(m, i + 1)))
        self.tris = tris
        edges = {}
        for t in tris:
            for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                edges.setdefault(tuple(sorted(e)), []).append(t)
        self.bars = list(edges)
        self._hinges = []
        for (j, k), ts in edges.items():
            if len(ts) != 2:
                raise ValueError("surface is not closed")
            i = [v for v in ts[0] if v not in (j, k)][0]
            l = [v for v in ts[1] if v not in (j, k)][0]
            cap = cb in (i, j, k, l) or ct in (i, j, k, l)
            self._hinges.append((i, j, k, l, cap))

    # ---- geometry -------------------------------------------------------------------
    def volume(self, x=None):
        X = (self.nodes if x is None else x).reshape(-1, 3)
        return sum(np.dot(X[a], np.cross(X[b], X[c])) for a, b, c in self.tris) / 6.0

    # ---- stiffness ------------------------------------------------------------------
    def stiffness(self, thickness_scale: float = 1.0):
        """Global stiffness. `thickness_scale` s scales bars by s and hinges by s^3 (sheet thickness)."""
        X = self.nodes
        N = len(X) * 3
        K = np.zeros((N, N))
        caps = {len(X) - 2, len(X) - 1}
        for a, b in self.bars:
            d = X[b] - X[a]
            L = np.linalg.norm(d)
            e = np.zeros(N)
            e[3 * a:3 * a + 3], e[3 * b:3 * b + 3] = -d / L, d / L
            f = self.cap_bar_factor if (a in caps or b in caps) else 1.0
            K += f * thickness_scale * (1.0 / L) * np.outer(e, e)
        x0 = X.ravel()
        for i, j, k, l, cap in self._hinges:
            L = np.linalg.norm(X[k] - X[j])
            kh = self.kappa * L * (self.cap_factor if cap else 1.0) * thickness_scale**3
            idx = np.r_[3 * i:3 * i + 3, 3 * j:3 * j + 3, 3 * k:3 * k + 3, 3 * l:3 * l + 3]

            def f(y, idx=idx):
                z = x0.copy()
                z[idx] = y
                Z = z.reshape(-1, 3)
                return _dihedral(Z[i], Z[j], Z[k], Z[l])

            g = np.zeros(N)
            g[idx] = _num_grad(f, x0[idx])
            K += kh * np.outer(g, g)
        return K

    def volume_gradient(self):
        return _num_grad(lambda y: self.volume(y), self.nodes.ravel().copy())

    def load(self, kind: str = "uniform"):
        """Unit inward forces on the middle ring.

        "pinch": two opposite nodes (a diametral, plate-like squeeze, as a vessel wall or a
        crimping test applies unevenly); "uniform": every node of the middle ring.
        Returns (F, loaded node ids); both loads are self-equilibrated.
        """
        ring = self.ring_nodes[self.cells // 2]
        ids = [ring[0], ring[self.n // 2]] if kind == "pinch" else list(ring)
        if kind == "pinch" and self.n % 2:
            raise ValueError("pinch needs an even n")
        F = np.zeros(self.nodes.size)
        for v in ids:
            r = self.nodes[v].copy()
            r[2] = 0
            F[3 * v:3 * v + 3] = -r / np.linalg.norm(r)
        return F, ids


def radial_stiffness(cell: KreslingCell, core: str = "none", bulk: float = 0.0,
                     thickness_scale: float = 1.0, load: str = "uniform", return_u: bool = False):
    """Radial stiffness of the middle ring = total inward force / mean inward displacement
    of the loaded nodes.

    core: "none" (empty or vented), "compressible" (bulk modulus `bulk`, in units of EA/R^2),
    or "incompressible" (volume held fixed by a Lagrange multiplier).
    """
    K = cell.stiffness(thickness_scale)
    F, ids = cell.load(load)
    N = K.shape[0]
    K = K + 1e-10 * np.trace(K) / N * np.eye(N)  # removes the six rigid-body modes; load is self-equilibrated
    g = cell.volume_gradient()
    if core == "compressible":
        K = K + bulk / cell.volume() * np.outer(g, g)
    if core == "incompressible":
        A = np.block([[K, g[:, None]], [g[None, :], np.zeros((1, 1))]])
        u = np.linalg.solve(A, np.r_[F, 0.0])[:N]
    elif core in ("none", "compressible"):
        u = np.linalg.solve(K, F)
    else:
        raise ValueError(core)
    ur = F @ u / len(ids)  # mean inward displacement of the loaded nodes
    k = len(ids) / ur      # total inward force / mean inward displacement
    return (k, u) if return_u else k
