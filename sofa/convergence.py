"""Mesh convergence of the wall's instability load, dry and with the liquid core (ends free, 3 storeys, 0.3 mm wall).

  source sofa/env.sh && python sofa/convergence.py [--k 3 4 5 6 7]

Writes experiments/results/sofa/convergence.csv. Same ramp and bracketing as run_sofa.py; forces are for E = 1 MPa.
"""
import argparse, os, sys, time
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from kresling_mesh import unit_mesh
from run_sofa import critical

ap = argparse.ArgumentParser(); ap.add_argument("--k", type=int, nargs="+", default=[3, 4, 5, 6, 7])
ap.add_argument("--ends", default="free")
a = ap.parse_args()
out = os.path.join(os.path.dirname(HERE), "experiments", "results", "sofa", f"convergence_{a.ends}.csv")
rows = []
for k in a.k:
    m = unit_mesh(storeys=3, wall=0.3, k=k)
    for core in (False, True):
        t0 = time.time()
        fmax = 4.0 if not core else 12.0
        df, f_ok, f_bad = critical(m, core, a.ends, fmax, 30, 400)
        g = df[df.converged]
        k_lin = float(np.polyfit(100 * g.deformation[:4], g.force_N[:4], 1)[0]) if len(g) >= 4 else np.nan
        rows.append(dict(k=k, tets=len(m["tets"]), core=core, ends=a.ends, F_stable_max=f_ok, F_unstable=f_bad,
                         stiffness_N_per_pct=k_lin, max_def=g.deformation.max(), seconds=round(time.time() - t0, 1)))
        print(rows[-1], flush=True)
        pd.DataFrame(rows).to_csv(out, index=False)
