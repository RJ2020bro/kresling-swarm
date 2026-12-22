"""Run the SOFA rebuild of the original load case and write results + figure.

  source sofa/env.sh && python sofa/run_sofa.py            # full sweep (a few minutes)
  python sofa/run_sofa.py --quick                          # smoke test used by CI-style checks

For each case the total inward radial force on the side wall is ramped in equal steps; each step is solved to
equilibrium (quasi-static). The ramp stops at 10% mean radial deformation, when the solution jumps (buckling or
element inversion), or at the force cap. Forces are reported for E = 1 MPa; with linear-elastic corotational
tetrahedra the equilibrium depends only on F / E, so all forces scale exactly with E and core/dry ratios do not
depend on it. The dry unit is then calibrated to the board (0.05 N at 10%) by choosing E.
"""
from __future__ import annotations

import argparse, json, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from kresling_mesh import unit_mesh
import scene


def ramp(mesh, core, ends, fmax, steps, settle):
    import Sofa, Sofa.Simulation
    from kresling_mesh import enclosed_volume
    root = Sofa.Core.Node("root"); h = scene.build(root, mesh, core, ends, E=1.0); Sofa.Simulation.init(root)
    side, rad, P0 = h["side"], h["rad"], mesh["points"]
    r0 = np.hypot(P0[side, 0], P0[side, 1]).mean(); L0 = P0[mesh["top"], 2].mean() - P0[mesh["bottom"], 2].mean()
    V0 = enclosed_volume(P0, mesh["inner"]); rows = [dict(force_N=0.0, deformation=0.0, length_change=0.0, cavity_volume_change=0.0, converged=True)]
    for F in np.linspace(fmax / steps, fmax, steps):
        h["load"].forces.value = (-(F / len(side)) * np.c_[rad, np.zeros(len(side))]).tolist()
        prev, ok = None, False
        for _ in range(settle):
            Sofa.Simulation.animate(root, root.dt.value)
            x = h["unit"].dofs.position.array().copy()
            if not np.isfinite(x).all(): break
            if prev is not None and np.abs(x - prev).max() < 1e-8 * mesh["R"]: ok = True; break
            prev = x
        if not np.isfinite(x).all(): break
        d = 1 - np.hypot(x[side, 0], x[side, 1]).mean() / r0
        if d < rows[-1]["deformation"] - 1e-9 or d > rows[-1]["deformation"] + 0.03:  # jump: buckled / inverted
            rows.append(dict(force_N=F, deformation=d, length_change=np.nan, cavity_volume_change=np.nan, converged=False)); break
        rows.append(dict(force_N=F, deformation=d, converged=ok,
                         length_change=(x[mesh["top"], 2].mean() - x[mesh["bottom"], 2].mean()) / L0 - 1,
                         cavity_volume_change=enclosed_volume(x, mesh["inner"]) / V0 - 1))
        if d >= 0.10: break
    Sofa.Simulation.unload(root)
    return pd.DataFrame(rows)


def force_at(df, d):
    g = df[df.converged]
    if g.deformation.max() < d: return np.nan
    return float(np.interp(d, g.deformation, g.force_N))


def critical(mesh, core, ends, fmax, steps, settle):
    """Two passes: a coarse ramp brackets the instability, a fine ramp to the bracket's top resolves it.
    Returns (fine curve, last stable force, first unstable force or nan if none up to fmax / 10% deformation)."""
    df = ramp(mesh, core, ends, fmax, steps, settle)
    if df.converged.all():
        return df, float(df.force_N.iloc[-1]), np.nan
    top = float(df.force_N.iloc[-1])
    df = ramp(mesh, core, ends, top, steps, settle)
    if df.converged.all():          # the fine ramp got through: instability sits between its top and the coarse step
        return df, top, np.nan
    return df, float(df[df.converged].force_N.iloc[-1]), float(df.force_N.iloc[-1])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--quick", action="store_true"); ap.add_argument("--out", default=os.path.join(os.path.dirname(HERE), "experiments", "results", "sofa"))
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    if a.quick:
        cases = [dict(storeys=3, wall=0.3, k=2)]; ends_list = ["free"]; steps, settle = 10, 150
    else:
        cases = [dict(storeys=3, wall=0.3, k=3), dict(storeys=3, wall=0.3, k=4),      # mesh convergence
                 dict(storeys=3, wall=0.2, k=3), dict(storeys=3, wall=0.5, k=3),      # wall thickness
                 dict(storeys=1, wall=0.3, k=4)]                                      # one tall storey
        ends_list = ["free", "held"]; steps, settle = 30, 400
    summary, curves = [], []
    for c in cases:
        m = unit_mesh(storeys=c["storeys"], wall=c["wall"], k=c["k"])
        for ends in ends_list:
            res, row = {}, dict(**c, ends=ends, tets=len(m["tets"]))
            for core in (False, True):
                fmax = 4.0 if not core else (12.0 if ends == "free" else 60.0)
                df, f_ok, f_bad = critical(m, core, ends, fmax, steps, settle)
                df["core"], df["ends"] = core, ends
                for kk, vv in c.items(): df[kk] = vv
                curves.append(df); res[core] = df
                tag = "core" if core else "dry"
                row[f"F_{tag}_stable_max"] = f_ok; row[f"F_{tag}_unstable"] = f_bad
                row[f"max_def_{tag}"] = df[df.converged].deformation.max()
                g = df[df.converged]
                row[f"stiffness_{tag}_N_per_pct"] = float(np.polyfit(100 * g.deformation[:4], g.force_N[:4], 1)[0]) if len(g) >= 4 else np.nan
                row[f"F_{tag}_10pct"] = force_at(df, 0.10)
            row["stiffness_ratio"] = row["stiffness_core_N_per_pct"] / row["stiffness_dry_N_per_pct"]
            row["instability_ratio"] = row["F_core_stable_max"] / row["F_dry_stable_max"]
            gc = res[True][res[True].converged]
            row["core_length_change_at_max"] = gc.length_change.iloc[-1]
            row["core_volume_change_max"] = gc.cavity_volume_change.abs().max()
            summary.append(row); print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
    S = pd.DataFrame(summary); C = pd.concat(curves)
    S.to_csv(os.path.join(a.out, "summary.csv"), index=False); C.to_csv(os.path.join(a.out, "curves.csv"), index=False)
    base = S[(S.storeys == 3) & (S.wall == 0.3) & (S.k == S.k.max()) & (S.ends == "free")].iloc[0] if not a.quick else S.iloc[0]
    # the board's dry skeleton buckled at ~0.05 N: choose E so the dry unit's instability load is 0.05 N
    Ecal = 0.05 / base["F_dry_stable_max"]
    json.dump(dict(E_MPa_dry_buckles_at_0p05N=Ecal, note="all forces in summary.csv are for E = 1 MPa; multiply by E (MPa)"),
              open(os.path.join(a.out, "calibration.json"), "w"), indent=1)
    print("E that puts the dry unit's instability at the board's 0.05 N:", Ecal, "MPa")


if __name__ == "__main__":
    main()
