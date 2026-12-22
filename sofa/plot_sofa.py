"""Figure 5 from the SOFA sweep (experiments/results/sofa/*.csv). Runs with plain Python, no SOFA needed."""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.ticker

R = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "experiments", "results", "sofa")
S = pd.read_csv(os.path.join(R, "summary.csv")); C = pd.read_csv(os.path.join(R, "curves.csv"))
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight"})
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5))
base = C[(C.storeys == 3) & (C.wall == 0.3) & (C.k == 4) & C.converged]
for (core, ends), g in base.groupby(["core", "ends"]):
    ax[0].plot(100 * g.deformation, g.force_N, ls="-" if core else "--", marker="o" if ends == "held" else None, ms=2.5,
               color="#1f6fb4" if core else "#8c8c8c", label=f"{'liquid core' if core else 'dry'}, ends {ends}")
ax[0].set_xlabel("Mean radial deformation (%)"); ax[0].set_ylabel("Total radial force (N, E = 1 MPa)")
ax[0].set_title("a  Force-deformation, base unit", loc="left"); ax[0].legend(fontsize=6, frameon=False)
lab = [f"{r.storeys}st, {r.wall}mm, k{r.k}" for r in S[S.ends == "free"].itertuples()]
x = np.arange(len(lab))
for j, (ends, col) in enumerate((("free", "#8c8c8c"), ("held", "#1f6fb4"))):
    v = S[S.ends == ends].stiffness_ratio.values
    ax[1].bar(x + (j - 0.5) * 0.38, v, 0.38, color=col, label=f"ends {ends}")
ax[1].set_yscale("log"); ax[1].set_xticks(x); ax[1].set_xticklabels(lab, rotation=35, ha="right", fontsize=6)
ax[1].axhline(17, color="#c2571a", ls=":", lw=1); ax[1].text(-0.4, 19, "board 17x", fontsize=6, color="#a04512")
ax[1].set_ylabel("Core / dry stiffness"); ax[1].set_title("b  Core stiffens the unit", loc="left")
ax[1].yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}")); ax[1].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax[1].set_yticks([1, 2, 5, 10, 20, 50, 100]); ax[1].set_ylim(1, 120)
for j, (ends, col) in enumerate((("free", "#8c8c8c"), ("held", "#1f6fb4"))):
    v = S[S.ends == ends].instability_ratio.values
    ax[2].bar(x + (j - 0.5) * 0.38, v, 0.38, color=col, label=f"ends {ends}")
ax[2].axhline(1, color="#333333", lw=0.8); ax[2].set_ylim(0, 1.4)
ax[2].set_xticks(x); ax[2].set_xticklabels(lab, rotation=35, ha="right", fontsize=6)
ax[2].set_ylabel("Core / dry instability load"); ax[2].set_title("c  ...but not its buckling", loc="left"); ax[2].legend(fontsize=6, frameon=False, ncol=2, loc="upper center", title="b and c:", title_fontsize=6)
fig.tight_layout()
# Shows: SOFA rebuild: (a) force vs radial deformation for dry/core, free/held ends; (b) core/dry stiffness ratio across mesh, wall and storey cases; (c) core/dry instability-load ratio.
# Methods:
# 1. SOFA v24.06, corotational tetrahedral FEM (E = 1 MPa, nu = 0.45) of a closed thick-walled Kresling unit, 10 mm x 15 mm.
# 2. Core: SoftRobots SurfacePressureConstraint holding cavity volume constant. Inward radial load on the side wall, ramped quasi-statically.
# 3. Stiffness = slope of the first four load steps; instability = last load before the solution jumps.
fig.savefig(os.path.join(os.path.dirname(R), "..", "..", "paper", "figures", "fig5_sofa_rebuild.png")); plt.close(fig)
print("saved")
