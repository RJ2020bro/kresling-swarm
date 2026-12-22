# Kresling swarm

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

```bash
pip install -e '.[dev]'
pytest -q
python -c "from kresling.folding import FoldingCell; import numpy as np; c = FoldingCell(); print(c.path(np.linspace(0.6, 0.3, 7), 'incompressible')[2])"
```

## Model in one paragraph

Each ring of the Kresling stack is a regular n-gon; the side panels are triangulated by verticals and diagonals. Every edge is an axial bar (stiffness EA/L) and every fold is a rotational hinge (stiffness k per unit length). The ends are closed by thin sealing membranes, which hold the liquid but do not brace the rings. Quantities are non-dimensional (ring radius R = 1, EA = 1), so the hinge-to-bar ratio kappa = k/EA carries the sheet thickness (kappa scales as t^2). A liquid core enters only through the enclosed volume.

## License

MIT
