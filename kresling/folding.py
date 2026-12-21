"""Large-deformation (folding) path of one capped Kresling cell, with and without a fluid core.

The n-fold symmetric state of one cell is (rb, rt, psi, h): bottom and top ring radii, relative
twist and height. For each prescribed height h the other three are found by minimising the
bar-and-hinge energy of the full cell (same bars and hinges as `KreslingCell`, measured from its
stress-free reference). An incompressible core adds the constraint V = V0. The axial force is
F = -dE/dh (positive = resisting compression).

This is where the core acts: a Kresling cell is bistable, and folding it shrinks its volume, so
the empty cell softens and snaps through, while the filled cell has nowhere to put the liquid.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize

from .model import KreslingCell, _dihedral


def _nodes(n, rb, rt, psi, h):
    a = 2 * np.pi * np.arange(n) / n
    bot = np.c_[rb * np.cos(a), rb * np.sin(a), np.zeros(n)]
    top = np.c_[rt * np.cos(a + psi), rt * np.sin(a + psi), np.full(n, h)]
    return np.vstack([bot, top, [[0, 0, 0]], [[0, 0, h]]])


class FoldingCell:
    def __init__(self, n=6, phi=None, H=0.6, kappa=1e-3, cap_factor=1.0, cap_bar_factor=1e-3):
        self.ref = KreslingCell(n=n, phi=phi, H=H, kappa=kappa, cap_factor=cap_factor,
                                cap_bar_factor=cap_bar_factor, cells=1)
        self.n, self.phi0, self.H0 = n, self.ref.phi, H
        X0 = self.ref.nodes
        caps = {len(X0) - 2, len(X0) - 1}
        self.bars = [(a, b, np.linalg.norm(X0[b] - X0[a]),
                      cap_bar_factor if (a in caps or b in caps) else 1.0) for a, b in self.ref.bars]
        self.hinges = [(i, j, k, l, np.linalg.norm(X0[k] - X0[j]) * kappa * (cap_factor if cap else 1.0),
                        _dihedral(X0[i], X0[j], X0[k], X0[l])) for i, j, k, l, cap in self.ref._hinges]
        self.V0 = self.ref.volume()

    def energy(self, rb, rt, psi, h, thickness=1.0):
        """Elastic energy. `thickness` s scales bars by s and hinges by s^3 (an eroding sheet)."""
        X = _nodes(self.n, rb, rt, psi, h)
        E = 0.0
        for a, b, L0, f in self.bars:
            E += 0.5 * thickness * f / L0 * (np.linalg.norm(X[b] - X[a]) - L0) ** 2
        for i, j, k, l, kh, t0 in self.hinges:
            d = _dihedral(X[i], X[j], X[k], X[l]) - t0
            d = (d + np.pi) % (2 * np.pi) - np.pi
            E += 0.5 * thickness**3 * kh * d * d
        return E

    def volume(self, rb, rt, psi, h):
        return self.ref.volume(_nodes(self.n, rb, rt, psi, h).ravel())

    def relax(self, h, core="none", x0=None, bulk=0.0, thickness=1.0):
        """core: "none", "compressible" (bulk modulus `bulk` in units of EA/R^2; energy
        0.5 * bulk * dV^2 / V0) or "incompressible" (V = V0 exactly)."""
        x0 = np.array([1.0, 1.0, self.phi0]) if x0 is None else x0

        def f(x):
            E = self.energy(x[0], x[1], x[2], h, thickness)
            if core == "compressible":
                E += 0.5 * bulk * (self.volume(x[0], x[1], x[2], h) - self.V0) ** 2 / self.V0
            return E

        cons = []
        if core == "incompressible":
            cons = [{"type": "eq", "fun": lambda x: (self.volume(x[0], x[1], x[2], h) - self.V0) / self.V0}]
        r = minimize(f, x0, method="SLSQP", constraints=cons,
                     bounds=[(0.2, 5), (0.2, 5), (-np.pi, np.pi)], options={"ftol": 1e-14, "maxiter": 500})
        return r.x, r.fun, r.success

    def path(self, heights, core="none", bulk=0.0, thickness=1.0):
        """Quasi-static compression path. Returns states (n_h x 3), energies, axial forces."""
        xs, Es, x = [], [], None
        for h in heights:
            x, E, ok = self.relax(h, core, x, bulk, thickness)
            xs.append(x)
            Es.append(E)
        Es = np.array(Es)
        F = -np.gradient(Es, heights)  # compression goes to smaller h: F > 0 resists it
        return np.array(xs), Es, F
