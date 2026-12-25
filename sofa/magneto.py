"""Original-size unit (4 mm wide, 2 mm folded) with magnetic pre-pressurization of the oil core, then a radial squeeze.

The original design (OCSEF 2026 write-up, Jan 6 2026) pressurizes the soybean-oil core by contracting the Kresling
with an external field ("magnetic-induced fluid pressurization"). Here the field's net effect on the unit is an
axial contraction force F_act on the top cap. With the cavity volume held fixed, F_act raises core pressure before
the radial load is applied. For each F_act the radial load is ramped until the wall loses stability (same bracketing
as run_sofa.py). Forces are for E = 1 MPa and scale with E.

  source sofa/env.sh && python sofa/magneto.py
"""
import os, sys, time
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import Sofa, Sofa.Simulation
from kresling_mesh import unit_mesh, enclosed_volume
import scene


def ramp(mesh, core, f_act, fmax, steps=30, settle=400, pre_steps=10):
    root = Sofa.Core.Node("root"); h = scene.build(root, mesh, core, "free", E=1.0)
    top = np.intersect1d(mesh["top"], mesh["outer_ids"])
    act = h["unit"].addObject("ConstantForceField", name="act", indices=top.tolist(), forces=np.zeros((len(top), 3)).tolist())
    Sofa.Simulation.init(root)
    side, rad, P0 = h["side"], h["rad"], mesh["points"]
    r0 = np.hypot(P0[side, 0], P0[side, 1]).mean(); V0 = enclosed_volume(P0, mesh["inner"])

    def settle_now():
        prev = None
        for _ in range(settle):
            Sofa.Simulation.animate(root, root.dt.value)
            x = h["unit"].dofs.position.array().copy()
            if not np.isfinite(x).all(): return x, False
            if prev is not None and np.abs(x - prev).max() < 1e-8 * mesh["R"]: return x, True
            prev = x
        return x, True

    pre_ok, p_core = True, 0.0
    for a in np.linspace(f_act / pre_steps, f_act, pre_steps) if f_act > 0 else []:
        act.forces.value = np.tile([0, 0, -a / len(top)], (len(top), 1)).tolist()
        x, ok = settle_now()
        if not ok: pre_ok = False; break
    x = h["unit"].dofs.position.array().copy()
    if core and f_act > 0:
        p_core = float(np.asarray(root.unit.cavity.spc.pressure.value).ravel()[0]) if hasattr(root.unit.cavity.spc, "pressure") else np.nan
    d_pre = 1 - np.hypot(x[side, 0], x[side, 1]).mean() / r0
    rows = [dict(force_N=0.0, deformation=d_pre, converged=pre_ok)]
    if pre_ok:
        for F in np.linspace(fmax / steps, fmax, steps):
            h["load"].forces.value = (-(F / len(side)) * np.c_[rad, np.zeros(len(side))]).tolist()
            x, ok = settle_now()
            if not np.isfinite(x).all(): break
            d = 1 - np.hypot(x[side, 0], x[side, 1]).mean() / r0
            if d < rows[-1]["deformation"] - 1e-9 or d > rows[-1]["deformation"] + 0.03:
                rows.append(dict(force_N=F, deformation=d, converged=False)); break
            rows.append(dict(force_N=F, deformation=d, converged=ok,
                             vol=enclosed_volume(x, mesh["inner"]) / V0 - 1))
            if d >= 0.10: break
    Sofa.Simulation.unload(root)
    return pd.DataFrame(rows), p_core, pre_ok


def critical(mesh, core, f_act, fmax):
    """Returns (force at 10% radial squeeze or nan, first unstable force or nan, core pressure, preload ok)."""
    df, p, ok = ramp(mesh, core, f_act, fmax)
    if not ok: return np.nan, np.nan, p, False
    top = float(df.force_N.iloc[-1])
    if len(df) <= 4:                      # too coarse: refine to the last step
        df, p, ok = ramp(mesh, core, f_act, top)
    g = df[df.converged]
    f10 = float(np.interp(0.10, g.deformation, g.force_N)) if g.deformation.max() >= 0.10 else np.nan
    bad = np.nan if df.converged.all() else float(df.force_N.iloc[-1])
    return f10, bad, p, True


if __name__ == "__main__":
    wall = float(os.environ.get("WALL", 0.15)); k = int(os.environ.get("K", 4))
    m = unit_mesh(R=2.0, H=2.0, storeys=1, wall=wall, k=k)
    m["outer_ids"] = np.arange(len(m["points"]) // 2)
    out = os.path.join(os.path.dirname(HERE), "experiments", "results", "sofa", f"magneto_w{wall}_k{k}.csv")
    rows = []
    dry0 = None
    for core in (False, True):
        for frac in (0.0, 0.1, 0.5, 1.0, 2.0, 4.0):
            if dry0 is None and frac > 0: continue
            f_act = frac * (dry0 if dry0 else 0.0)
            t0 = time.time()
            ok_f, bad_f, p, pre_ok = critical(m, core, f_act, 0.4 if not core else 8.0)
            if dry0 is None and not core: dry0 = ok_f if np.isfinite(ok_f) else bad_f
            rows.append(dict(wall=wall, k=k, tets=len(m["tets"]), core=core, preload_over_dry_F10=frac, preload_N=f_act,
                             F_at_10pct=ok_f, F_unstable=bad_f, preload_ok=pre_ok, seconds=round(time.time() - t0, 1)))
            print(rows[-1], flush=True); pd.DataFrame(rows).to_csv(out, index=False)
