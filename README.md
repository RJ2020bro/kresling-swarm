# Kresling swarm

[![CI](https://github.com/RJ2020bro/kresling-swarm/actions/workflows/ci.yml/badge.svg)](https://github.com/RJ2020bro/kresling-swarm/actions/workflows/ci.yml) ![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)

Mechanics of a bioresorbable Kresling origami microrobot for intravascular work: why a liquid core makes a soft, dissolvable frame hold its shape.

The original project (OCSEF 2026, Biomedical Engineering Honorable Mention) was a SOFA finite-element digital twin: adding a constant-volume (soybean oil) core to a 10 mm silk-fibroin Kresling unit raised its simulated radial blocking force from about 0.05 N to 0.841 N (about 1,600%), and a vectorized 100-unit swarm controller ran at 18 ms per frame (from 142 ms) against EchoNet-Dynamic heart motion at up to 180 BPM. These are simulation results; no physical specimen has been tested yet. This repository is the follow-up computational study. It asks *how* the core does that, what limits it, and what it means for a device that has to keep working while it dissolves.

## What is here

| Path | What it is |
|---|---|
| `kresling/model.py` | Linear bar-and-hinge model of a capped Kresling stack, with an empty, compressible or incompressible core (volume constraint by Lagrange multiplier) |
| `kresling/folding.py` | Large-deformation folding path of one cell: energy minimisation at each height, with the same core options and an erosion (sheet-thickness) parameter |
| `experiments/` | The scripts that produce every figure and table in the paper |
| `paper/` | The research overview |
| `tests/` | Unit tests: volume, volume gradient, core limits, first-order volume preservation of a pinch, collapse blocking |


## SOFA rebuild of the original scene (December 2026)

The original SOFA files were lost, so `sofa/` rebuilds the scene from the board: SOFA v24.06 with SoftRobots, a closed,
thick-walled Kresling unit 10 mm wide and 15 mm tall meshed in tetrahedra (`sofa/kresling_mesh.py`), corotational FEM,
and the liquid core as a SoftRobots `SurfacePressureConstraint` holding the cavity volume fixed. An inward radial load on
the side wall is ramped quasi-statically. Ten cases cover mesh refinement, wall thickness (0.2 to 0.5 mm), one vs three
storeys, and free vs axially held ends (Figure 5; data in `experiments/results/sofa/`).

| Result | Value |
|---|---|
| Core / dry stiffness, ends free | 2.2 to 2.7 in every case (the open model gives 2.2) |
| Core / dry stiffness, ends held | 31 to 70 (58 → 70 with mesh refinement, so a lower bound) |
| Core / dry load at which the wall loses stability | 0.90 to 1.04: the core does not delay buckling |
| Cavity volume change with the core | below 1e-15 (constraint held exactly) |

Two findings. First, SOFA confirms the open model: the core's gain depends on what stops the unit lengthening, about 2x
with free ends and well above the board's 17x with held ends. Second, and new: in this rebuild the wall buckles locally
(at the free rim, by a mode that keeps the volume) at the same load with or without the core. If the dry unit is made
to buckle at the board's 0.05 N (E ≈ 0.083 MPa), the filled unit buckles there too, so the board's 0.841 N at 10% is not
reproduced. Possible reasons: the original mesh may have been too coarse to represent local buckling, the load may have
been applied differently, or the ends were held. The buckling load is not yet mesh-converged (0.72 → 0.60 N at E = 1 MPa
from 1,296 to 2,304 tetrahedra). A physical test of buckling with and without a core is the cheapest way to settle it
(`protocol/DATA-COLLECTION.md`).

Run it: download the SOFA v24.06 Linux release, set `SOFA_ROOT` and `PYTHON310_HOME`, `source sofa/env.sh`, then
`python sofa/run_sofa.py` (full sweep, about 10 minutes) and `python sofa/plot_sofa.py`. CI runs a quick version weekly
(`.github/workflows/sofa.yml`).

![SOFA rebuild](paper/figures/fig5_sofa_rebuild.png)

### Mesh convergence (December 23)

`sofa/convergence.py` reruns the free-end, three-storey, 0.3 mm case at five mesh sizes (SOFA simulation, forces at E = 1 MPa;
data in `experiments/results/sofa/convergence_free.csv`).

| Tetrahedra | Dry instability load (N) | Core instability load (N) | Core / dry, instability | Core / dry, stiffness |
|---|---|---|---|---|
| 1,296 | 0.72 | 0.75 | 1.04 | 2.24 |
| 2,304 | 0.60 | 0.61 | 1.02 | 2.26 |
| 3,600 | 0.51 | 0.51 | 0.99 | 2.22 |
| 5,184 | 0.46 | 0.45 | 0.98 | 2.16 |
| 7,056 | 0.41 | 0.40 | 0.98 | 2.13 |

The absolute buckling load is still falling at 7,056 tetrahedra (the wall has one element through its thickness, which is
too stiff in bending), so it is not a converged number. The ratios are stable: with free ends the core does not raise the
load at which the wall buckles (0.98 to 1.04 at every mesh), and it roughly doubles small-load stiffness (2.1 to 2.3).
Refining the mesh moves the result further from the board's 0.841 N, not toward it. A bench test is still the deciding step.

### Reconstruction of the original design (December 23)

The original SOFA files and Onshape model are gone, so this rebuilds the unit from the OCSEF write-up (Jan 6 2026),
the presentation script and the project slides. It is a reconstruction, not the original model. SOFA simulation only.

Taken from the documents: 4.0 mm diameter, 2.0 mm folded height (a 4 x 2 mm cylinder is exactly the 25.13 mm³ `v_init`
in the slide code), silk fibroin wall with an iron-oxide magnetic outer layer, sealed soybean-oil core (K = 1.5 GPa,
volume penalty P = -K dV/V0), field below 50 mT, dry skeleton buckling at 0.051 N, reported 0.841 N and +1,652%.
Assumed here: one storey, hexagonal Kresling, wall 0.10 / 0.15 / 0.20 mm, Poisson 0.45, the magnetic layer's mechanical
effect folded into the wall, and the field's net action as an axial contraction force on the top cap. With E near
0.35 MPa against K = 1.5 GPa the penalty is effectively incompressible, so the core is modelled as fixed volume.

`sofa/original_size.py` (`experiments/results/sofa/original_size.csv`):

| Wall (mm) | Ends | Core / dry, small-load stiffness | Core / dry, buckling load |
|---|---|---|---|
| 0.10 | free | 1.26 | 1.03 |
| 0.10 | held | 27.3 | 0.86 |
| 0.15 | free | 1.22 | 0.99 |
| 0.15 | held | 25.2 | 0.93 |
| 0.20 | free | 1.18 | 1.00 |
| 0.20 | held | 21.8 | 0.89 |

`sofa/magneto.py` (`experiments/results/sofa/magneto_w0.15_k4.csv`): contracting the unit first with an axial force of
0.1 to 2 times the dry buckling load raises core pressure (0.004 to 0.017 MPa at E = 1 MPa) but leaves the radial
buckling load unchanged within the 6% ramp step, dry or filled. A rough estimate of what 50 mT can do on an iron-oxide
silk shell this size (magnetization about 30 kA/m, an assumption) is a few millinewtons, about 0.1 of the dry buckling
load.

Reading: at the original size the core gives a stiffness gain of the board's order (about 17x reported, 22 to 27x here)
only when the ends are held, and in no case does it delay buckling. If the board's 0.841 N came from scaling the dry
failure load (0.051 N) by a stiffness gain, that would give a number of this size, but it is a force the unit would not
carry before buckling in this model. This is a hypothesis about how the number arose; the original scripts that would
settle it are lost. A bench test with and without a core remains the deciding step.

## December 2026 rerun: the board's own load case

The original SOFA twin squeezed the unit 10% radially; the open model above compresses it axially. `experiments/radial_rerun.py`
runs the radial case. A liquid-filled unit squeezed 10% keeps its volume by getting about 23% longer, so the core's effect
depends on what resists that lengthening: about 2.2x with free ends, rising to the board's 17x only when the ends are held
with an axial restraint of about 86 EA/R (Figure 4a). The force also tracks core pressure almost linearly, so an air bubble
in the fill loses most of the gain (Figure 4b). This explains the gap between the twin (17x at 10%) and the open axial model
(17x at about 54%), and it makes end restraint and fill quality the two things a physical test must measure.
A bench protocol and data templates are in `protocol/DATA-COLLECTION.md`.

![Radial rerun](paper/figures/fig4_radial_rerun.png)

## Quick start

`make open` rebuilds Figures 1 to 4, `make sofa` the SOFA results, and `make test` checks every number in this README
against its result file. [FIGURES.md](FIGURES.md) maps each figure and number to its command, script and data file.

```bash
pip install -e '.[dev]'
pytest -q
python -c "from kresling.folding import FoldingCell; import numpy as np; c = FoldingCell(); print(c.path(np.linspace(0.6, 0.3, 7), 'incompressible')[2])"
```

## Model in one paragraph

Each ring of the Kresling stack is a regular n-gon; the side panels are triangulated by verticals and diagonals. Every edge is an axial bar (stiffness EA/L) and every fold is a rotational hinge (stiffness k per unit length). The ends are closed by thin sealing membranes, which hold the liquid but do not brace the rings. Quantities are non-dimensional (ring radius R = 1, EA = 1), so the hinge-to-bar ratio kappa = k/EA carries the sheet thickness (kappa scales as t^2). A liquid core enters only through the enclosed volume.


## Data and code availability
All code, meshes and result files are in this repository under the MIT licence. Every number in this README is a
simulation result read from `experiments/results/`; `FIGURES.md` maps each figure and number to its command and file, and
`tests/test_headline.py` checks them. The original 2025 SOFA files were lost; `sofa/` is a documented reconstruction. No
physical test data exists yet; `protocol/DATA-COLLECTION.md` describes the bench test that would supply it.

## Limitations

- Every number here is a finite-element simulation. No physical unit has been tested yet; a bench test with and without the core is the next step.
- The model is a reconstruction. The original files were lost, and wall thickness was not recorded, so it is varied from 0.10 to 0.20 mm.
- The original project reported a 0.841 N blocking force. This rebuild does not reproduce it as a load the unit can carry.
- The absolute buckling load is not mesh-converged; ratios between cases are more reliable than absolute forces.
- Degradation of silk and leakage of the oil core over time are not modelled.

## License

MIT
