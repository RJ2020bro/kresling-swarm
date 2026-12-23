"""Original-size unit (4 mm wide, 2 mm folded height, one storey): dry vs liquid core, free vs held ends.
Same ramp and bracketing as run_sofa.py; forces at E = 1 MPa. Writes experiments/results/sofa/original_size.csv.
  source sofa/env.sh && python sofa/original_size.py
"""
import os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from kresling_mesh import unit_mesh
from run_sofa import critical, force_at

rows = []
for wall in (0.1, 0.15, 0.2):
    m = unit_mesh(R=2.0, H=2.0, storeys=1, wall=wall, k=4)
    for ends in ("free", "held"):
        row = dict(wall=wall, ends=ends, tets=len(m["tets"]))
        for core in (False, True):
            fmax = 0.4 if not core else (2.0 if ends == "free" else 20.0)
            df, f_ok, f_bad = critical(m, core, ends, fmax, 30, 400)
            g = df[df.converged]; t = "core" if core else "dry"
            row[f"F_{t}_stable_max"] = f_ok; row[f"F_{t}_unstable"] = f_bad
            row[f"stiff_{t}"] = float(np.polyfit(100 * g.deformation[:4], g.force_N[:4], 1)[0]) if len(g) >= 4 else np.nan
            row[f"F_{t}_10pct"] = force_at(df, 0.10)
        row["stiffness_ratio"] = row["stiff_core"] / row["stiff_dry"]
        row["instability_ratio"] = row["F_core_stable_max"] / row["F_dry_stable_max"]
        rows.append(row); print(row, flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(os.path.dirname(HERE), "experiments", "results", "sofa", "original_size.csv"), index=False)
