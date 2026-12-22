"""Reproduce the sweeps and figures in the paper.
Run from the repo root: python experiments/run_experiments.py
"""

import sys, os, numpy as np, pandas as pd, time
from pathlib import Path
REPO = str(Path(__file__).resolve().parents[1])
sys.path.insert(0, REPO)
from kresling import KreslingCell, radial_stiffness
from kresling.folding import FoldingCell
out = REPO + "/experiments/results"; os.makedirs(out, exist_ok=True)
t0 = time.time()
# 1. small-strain (linear) stiffness, 2-cell stack, three loads
rows = []
for kap in (1e-4, 1e-3, 1e-2):
    c = KreslingCell(n=6, kappa=kap)
    for load in ("uniform", "pinch"):
        k0 = radial_stiffness(c, "none", load=load); k1 = radial_stiffness(c, "incompressible", load=load)
        rows.append(dict(kappa=kap, load=load, k_empty=k0, k_core=k1, ratio=k1/k0))
lin = pd.DataFrame(rows); lin.to_csv(out + "/linear_stiffness.csv", index=False); print(lin.round(4).to_string(index=False))
# 2. folding paths
hs = np.linspace(0.6, 0.18, 43)
paths = []
def run(tag, cell, core, **kw):
    X, E, F = cell.path(hs, core, **kw)
    for h, x, e, f in zip(hs, X, E, F):
        paths.append(dict(tag=tag, core=core, h=h, compression=1 - h/0.6, rb=x[0], rt=x[1], psi=x[2], E=e, F=f, **{k: v for k, v in kw.items()}))
base = FoldingCell(n=6, kappa=1e-3)
for core in ("none", "incompressible"): run("base", base, core)
for kap in (1e-4, 1e-2):
    c = FoldingCell(n=6, kappa=kap)
    for core in ("none", "incompressible"): run(f"kappa={kap:g}", c, core)
for n in (5, 8):
    c = FoldingCell(n=n, kappa=1e-3)
    for core in ("none", "incompressible"): run(f"n={n}", c, core)
for B in (0.01, 0.1, 1, 10, 100):
    run(f"bulk={B:g}", base, "compressible", bulk=B)
for s in (0.75, 0.5, 0.25):
    for core in ("none", "incompressible"): run(f"thickness={s:g}", base, core, thickness=s)
P = pd.DataFrame(paths); P.to_csv(out + "/folding_paths.csv", index=False)
print(f"{time.time()-t0:.0f}s, {len(P)} rows")
b = P[P.tag == "base"].pivot(index="compression", columns="core", values="F")
b["ratio"] = b.incompressible / b.none
print(b.iloc[::6].round(3).to_string())
for tag in P.tag.unique():
    for core in P[P.tag == tag].core.unique():
        f = P[(P.tag == tag) & (P.core == core)]
        print(tag, core, "peak F %.3f at compression %.2f; F at 30%% %.3f, at 50%% %.3f" % (f.F.max(), f.compression.iloc[f.F.values.argmax()],
              np.interp(0.3, f.compression, f.F), np.interp(0.5, f.compression, f.F)))

import os, sys
if True:  # plain matplotlib styling; helpers are no-ops here
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
import numpy as np, pandas as pd, matplotlib.pyplot as plt
R = REPO
sys.path.insert(0, R)
from kresling.folding import FoldingCell, _nodes
P = pd.read_csv(R + "/experiments/results/folding_paths.csv")
os.chdir(REPO + "/paper"); os.makedirs("figures", exist_ok=True)
apply_figure_style(sizes=(9, 8, 7))
CE, CC = "#8c8c8c", "#1f6fb4"
# ---- Figure 1: geometry at rest and at 50% compression
c = FoldingCell(n=6, kappa=1e-3)
def draw(ax, rb, rt, psi, h, title, col):
    X = _nodes(6, rb, rt, psi, h)
    for a, b in c.ref.bars:
        if a >= 12 or b >= 12: continue
        ax.plot(*X[[a, b]].T, color=col, lw=1.2)
    ax.set_title(title, fontsize=8)
    ax.set_xlim(-1.8, 1.8); ax.set_ylim(-1.8, 1.8); ax.set_zlim(0, 0.65)
    ax.set_box_aspect((1, 1, 0.36)); ax.view_init(elev=18, azim=-60); ax.set_axis_off()
b = P[P.tag == "base"]
s50 = {core: b[(b.core == core)].iloc[(b[b.core == core].compression - 0.5).abs().values.argmin()] for core in ("none", "incompressible")}
print({k: (round(v.rb, 3), round(v.rt, 3), round(v.psi, 3), round(v.h, 3)) for k, v in s50.items()})
fig = plt.figure(figsize=(7.2, 2.4))
for i, (args, t, col) in enumerate([((1, 1, c.phi0, 0.6), "Reference cell", "#333333"),
        ((s50["none"].rb, s50["none"].rt, s50["none"].psi, s50["none"].h), "50% compressed, empty", CE),
        ((s50["incompressible"].rb, s50["incompressible"].rt, s50["incompressible"].psi, s50["incompressible"].h), "50% compressed, liquid core", CC)]):
    ax = fig.add_subplot(1, 3, i + 1, projection="3d"); draw(ax, *args, t, col)
# Shows: Kresling cell geometry: three 3D wireframes; reference cell, empty cell and liquid-filled cell at 50% axial compression. The filled cell bulges outward (ring radius 1.31 vs about 1) instead of folding.
# Methods:
# 1. One Kresling cell, hexagonal rings of radius 1, height 0.6, twist 1.15 x pi/6 (my pick), bar-and-hinge model, hinge/bar ratio 1e-3.
# 2. Compressed to half height; ring radii and twist found by minimising elastic energy at that height.
# 3. Liquid core: enclosed volume held at its reference value. Caps (sealing membranes) are not drawn.
fig.savefig("figures/fig1_geometry.png"); check_figure(fig, "figures/fig1_geometry.png", final_width_in=7.2, min_pt=7); plt.close(fig)

# ---- Figure 2: force along the folding path, empty vs liquid core
bb = P[P.tag == "base"].pivot(index="compression", columns="core", values="F")
e, f = bb["none"], bb["incompressible"]
ratio = f / e
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
ax = axes[0]
ax.plot(e.index * 100, e.values, color=CE, lw=1.8, ls="--", label="empty")
ax.plot(f.index * 100, f.values, color=CC, lw=1.8, label="liquid core")
ax.set_yscale("log"); ax.set_xlabel("Axial compression (%)"); ax.set_ylabel("Axial force (EA units)")
ax.set_title("Force needed to compress one cell")
ax.annotate("empty cell peaks,\nthen gives way", xy=(47, e.max()), xytext=(45, 0.12), fontsize=7, color="#555555", arrowprops=dict(arrowstyle="-", color="#888888", lw=0.7))
ax.legend(loc="upper left", fontsize=7)
ax = axes[1]
ax.plot(ratio.index[1:] * 100, ratio.values[1:], color="#333333", lw=1.8)
ax.axhline(17, color="#c2571a", lw=1, ls=":")
ax.text(2, 19.5, "17x (the SOFA twin's 1,600% rise)", fontsize=7, color="#a04512")
ax.set_yscale("log"); ax.set_xlabel("Axial compression (%)"); ax.set_ylabel("Core / empty force ratio")
ax.set_title("How much the core helps")
for a_ in axes: a_.margins(x=0.03)
panel_letter(axes[0], "a"); panel_letter(axes[1], "b")
fig.tight_layout()
# Shows: Kresling cell under axial compression: line plots, compression across, force up (log), empty vs liquid-filled. Empty force peaks at 47% and falls; filled force keeps rising; their ratio passes 17x at 54% compression.
# Changed: moved the annotation off the liquid-core line; corrected the 17x crossing to 54%.
# Methods:
# 1. One hexagonal Kresling cell, bar-and-hinge model, hinge/bar ratio 1e-3, compressed from 0 to 70% in 43 steps.
# 2. At each height the ring radii and twist minimise elastic energy (SLSQP); liquid core holds the enclosed volume fixed.
# 3. Axial force = minus the derivative of the minimised energy with respect to height.
# 4. Panel b divides the two forces at each compression; the dotted line is the 17-fold rise reported by the original SOFA digital twin (at 10% radial deformation).
fig.savefig("figures/fig2_force_ratio.png"); check_figure(fig, "figures/fig2_force_ratio.png", final_width_in=7.2, min_pt=7); plt.close(fig)

# ---- Figure 3: force at 50% compression, bulk-modulus sweep and design / erosion cases
def at50(tag, core):
    q = P[(P.tag == tag) & (P.core == core)]
    return float(q.F.values[(q.compression - 0.5).abs().values.argmin()])
Bs = [0.01, 0.1, 1, 10, 100]
F50 = [at50(f"bulk={B:g}", "compressible") for B in Bs]
fi, fe = at50("base", "incompressible"), at50("base", "none")
rows = [(name, at50(tag, "none"), at50(tag, "incompressible")) for name, tag in [
    ("base (n=6, \u03ba=1e-3)", "base"), ("\u03ba=1e-4", "kappa=0.0001"), ("\u03ba=1e-2", "kappa=0.01"), ("n=5", "n=5"), ("n=8", "n=8"),
    ("sheet 75%", "thickness=0.75"), ("sheet 50%", "thickness=0.5"), ("sheet 25%", "thickness=0.25")]]
R_ = pd.DataFrame(rows, columns=["case", "f_empty", "f_core"]); R_["ratio"] = R_.f_core / R_.f_empty
print(R_.round(3).to_string(index=False))
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
ax = axes[0]
ax.semilogx(Bs, F50, "o-", color=CC, ms=4, label="compressible core")
ax.axhline(fi, color=CC, ls=":", lw=1); ax.axhline(fe, color=CE, ls="--", lw=1)
ax.text(0.011, fi * 0.9, "incompressible limit", fontsize=7, color=CC, va="top")
ax.text(15, fe + 0.5, "empty", fontsize=7, color="#666666")
ax.set_xlabel("Core bulk modulus, B R\u00b2/EA"); ax.set_ylabel("Force at 50% compression")
ax.set_title("A soft core does nothing")
ax = axes[1]
y = np.arange(len(R_))[::-1]
ax.barh(y + 0.18, R_.f_core, height=0.36, color=CC, label="liquid core")
ax.barh(y - 0.18, R_.f_empty, height=0.36, color=CE, hatch="///", edgecolor="white", label="empty")
for yy, r_ in zip(y, R_.ratio): ax.text(12.6, yy, f"{r_:.0f}x", va="center", fontsize=7)
ax.set_xlim(0, 14)
ax.set_yticks(y); ax.set_yticklabels(R_.case); ax.set_xlabel("Force at 50% compression")
ax.set_title("Design and erosion sensitivity"); ax.legend(loc="lower right", fontsize=7)
panel_letter(axes[0], "a"); panel_letter(axes[1], "b")
fig.tight_layout()
# Shows: Core stiffening: (a) force at 50% compression vs core bulk modulus, (b) bars for 8 design and erosion cases, empty vs liquid core. Needs B R^2/EA of about 10 or more; the core gives 10-19x in every case.
# Changed: empty-cell bars now drawn (they were zero by a column-name error); ratio labels added; 'empty' label moved off the data.
# Methods:
# 1. Same cell and compression path as Figure 2; force read at 50% compression.
# 2. Panel a: compressible core adds 0.5 B (V - V0)^2 / V0 to the energy, B swept 0.01-100 in units of EA/R^2.
# 3. Panel b: hinge/bar ratio kappa 1e-4 to 1e-2, 5- or 8-sided rings, and a thinned sheet (bars scale with thickness, hinges with thickness cubed).
fig.savefig("figures/fig3_bulk_sensitivity.png"); check_figure(fig, "figures/fig3_bulk_sensitivity.png", final_width_in=7.2, min_pt=7); plt.close(fig)
R_.to_csv(R + "/experiments/results/sensitivity_at_50pct.csv", index=False)
