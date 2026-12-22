"""Rerun (December 2026): the board's load case, a 10% RADIAL squeeze, in the open bar-and-hinge model.

The original SOFA twin reported 0.841 N with a liquid core vs about 0.05 N dry at 10% deformation (17x).
The open model's axial-folding result needs about 54% axial compression for 17x. This script asks what
the radial load case gives, and what it depends on:

  1. Axial restraint k_a: how strongly the unit's ends are held (end caps, neighbouring units, a scaffold ring).
     A squeezed liquid-filled cell keeps its volume by getting longer; if nothing stops that, the core helps little.
  2. Fill quality: a compressible core (bulk modulus B in units of EA/R^2, lower B = air bubbles) and the
     core pressure it carries, p = B (V0 - V) / V0, which is what a pressure sensor in a prototype would read.

Writes experiments/results/radial_rerun.csv, radial_pressure.csv and paper/figures/fig4_radial_rerun.png.
Units are model units (forces in EA, lengths in ring radius R); ratios are unit-free and are what compare
with the board.
"""
import os, sys
import numpy as np, pandas as pd
from scipy.optimize import minimize
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from kresling.folding import FoldingCell

cell = FoldingCell(n=6, kappa=1e-3)
RS = np.linspace(1.0, 0.88, 25)          # ring radius, 1 = rest; 0.9 = 10% radial squeeze
I10 = int(np.argmin(abs(RS - 0.9)))


def squeeze(core="none", ka=0.0, bulk=0.0):
    """Quasi-static radial squeeze of both rings. Returns radial force-like -dE/dr, core pressure, length."""
    E, P, H, x = [], [], [], None
    for r in RS:
        x0 = np.array([cell.phi0, cell.H0]) if x is None else x

        def f(y):
            e = cell.energy(r, r, y[0], y[1]) + 0.5 * ka * (y[1] - cell.H0) ** 2
            if core == "compressible":
                e += 0.5 * bulk * (cell.volume(r, r, y[0], y[1]) - cell.V0) ** 2 / cell.V0
            return e
        cons = [{"type": "eq", "fun": lambda y: (cell.volume(r, r, y[0], y[1]) - cell.V0) / cell.V0}] if core == "incompressible" else []
        res = minimize(f, x0, method="SLSQP", constraints=cons, bounds=[(-np.pi, np.pi), (0.05, 3)],
                       options={"ftol": 1e-15, "maxiter": 800})
        x = res.x
        E.append(res.fun); H.append(x[1])
        V = cell.volume(r, r, x[0], x[1])
        P.append(bulk * (cell.V0 - V) / cell.V0 if core == "compressible" else np.nan)
    return -np.gradient(np.array(E), RS), np.array(P), np.array(H)


if __name__ == "__main__":
    rows = []
    for ka in (0, 1, 3, 10, 30, 100, 300):
        fe, _, he = squeeze("none", ka)
        fc, _, hc = squeeze("incompressible", ka)
        rows.append(dict(k_axial=ka, f_empty_10pct=fe[I10], f_core_10pct=fc[I10], ratio_10pct=fc[I10] / fe[I10],
                         length_change_core_pct=100 * (hc[I10] / cell.H0 - 1)))
    R = pd.DataFrame(rows)
    os.makedirs(REPO + "/experiments/results", exist_ok=True)
    R.to_csv(REPO + "/experiments/results/radial_rerun.csv", index=False)
    print(R.round(3).to_string(index=False))
    # k_a that reproduces the board's 17x, by log interpolation
    ka17 = float(np.exp(np.interp(np.log(17), np.log(R.ratio_10pct[1:]), np.log(R.k_axial[1:]))))
    print(f"axial restraint needed for the board's 17x at 10% radial: k_a ~ {ka17:.0f} EA/R")

    prow = []
    KA = 100.0
    fe, _, _ = squeeze("none", KA)
    for B in (0.1, 0.3, 1, 3, 10, 30, 100, 1000):
        fc, p, _ = squeeze("compressible", KA, B)
        prow.append(dict(bulk=B, k_axial=KA, core_pressure_10pct=p[I10], f_core_10pct=fc[I10], ratio_10pct=fc[I10] / fe[I10]))
    fi, _, _ = squeeze("incompressible", KA)
    Pq = pd.DataFrame(prow)
    Pq.to_csv(REPO + "/experiments/results/radial_pressure.csv", index=False)
    print(Pq.round(4).to_string(index=False))
    print(f"incompressible limit at k_a={KA:g}: ratio {fi[I10] / fe[I10]:.1f}")

    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight"})
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.6))
    ax[0].semilogx(R.k_axial[1:], R.ratio_10pct[1:], "o-", color="#1f6fb4")
    ax[0].axhline(17, color="#c2571a", ls=":", lw=1); ax[0].text(1.1, 18.5, "board's SOFA result (17x)", fontsize=7, color="#a04512")
    ax[0].axhline(R.ratio_10pct[0], color="#8c8c8c", ls="--", lw=1); ax[0].text(1.1, R.ratio_10pct[0] + 0.8, "ends free", fontsize=7, color="#666666")
    ax[0].set_xlabel("Axial restraint on the unit's ends, k_a (EA/R)"); ax[0].set_ylabel("Core / empty force at 10% squeeze")
    ax[0].set_title("The core only stiffens a unit that can't lengthen", loc="left")
    ax[1].plot(Pq.core_pressure_10pct, Pq.ratio_10pct, "o-", color="#1f6fb4")
    ax[1].set_xlabel("Core pressure at 10% squeeze (B·ΔV/V0, EA/R²)"); ax[1].set_ylabel("Core / empty force")
    ax[1].set_title(f"Force follows core pressure (k_a = {KA:g})", loc="left")
    for a in ax: a.margins(0.05)
    fig.tight_layout()
    # Shows: radial rerun: (a) core/empty force ratio at 10% radial squeeze vs axial end restraint; (b) ratio vs core pressure as fill quality varies.
    # Methods:
    # 1. One hexagonal Kresling cell (bar-and-hinge, hinge/bar 1e-3); both rings squeezed to 88% radius in 25 steps.
    # 2. Twist and length relax to minimum energy; an axial spring k_a resists lengthening; liquid core holds volume fixed (a) or has bulk modulus B (b).
    # 3. Force = -dE/dr; ratio taken at 10% squeeze. Core pressure = B (V0 - V)/V0.
    os.makedirs(REPO + "/paper/figures", exist_ok=True)
    fig.savefig(REPO + "/paper/figures/fig4_radial_rerun.png"); plt.close(fig)
