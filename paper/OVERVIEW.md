# A liquid core stiffens a Kresling origami cell by blocking its collapse, not by stiffening its walls

**Ryan Jian** · Troy High School, Fullerton, CA
Research overview, December 2026. Code: github.com/RJ2020bro/kresling-swarm

## Summary

Devices placed inside blood vessels usually have to be removed later, which means a second procedure. A swarm of small robots made from materials the body absorbs could do the job and then dissolve. The problem is that resorbable materials are soft, and a device in a vessel has to push back against the wall.

My original project (November 2025 to March 2026, advised by Mrs. Hanyin Silavong) was entirely computational. I designed a Kresling origami unit 10 mm across and 15 mm tall in Onshape, with a silk fibroin shell and a magnetic outer layer, and tested it as a finite-element digital twin in the SOFA framework (v22.12, with the SoftRobots plugin). The hollow "dry" skeleton buckled under a simulated systolic load of about 0.05 N. Adding a constant-volume constraint to the inner cavity, standing in for an incompressible soybean oil core, raised the simulated radial blocking force at a 10% deformation threshold to 0.841 N, about 1,600% (17 times) higher. I then simulated a swarm of 100 units moving through a vessel whose wall motion came from the Stanford EchoNet-Dynamic echocardiography dataset at heart rates up to 180 beats per minute. Rewriting the swarm controller as one vectorized NumPy matrix cut the time per frame from 142 ms to 18 ms, fast enough to keep up with the heart, and a PID controller held the swarm's centre of mass within 0.145 mm of its target path over 100 simulated trials. The project received an Honorable Mention in Biomedical Engineering at the 2026 Orange County Science and Engineering Fair.

None of those numbers come from a physical specimen; they are simulation results. They also left a question the simulation could not answer by itself: *why* does a liquid make a folded shell so much stiffer, and how much should we trust the size of the effect? This follow-up builds a simpler, fully open mechanical model of one cell to find out. The answer is specific:

1. **At small deformations the core does almost nothing.** It changes the cell's stiffness by less than 1.2%.
2. **The core works by blocking collapse.** An empty cell resists compression up to a peak at about 47% compression and then gives way by folding inward. A filled cell cannot fold inward without changing its volume, so it keeps stiffening instead.
3. **In this model the 17× ratio appears only at about 54% axial compression**, and the gain grows past it. The SOFA twin reported the same ratio at a 10% radial deformation threshold. The two models load the cell differently (axial here, radial in SOFA) and treat the panels differently (springs here, solid finite elements there), so they disagree on where the gain appears. That disagreement is the main thing a physical test now has to settle.
4. **The fluid has to be nearly incompressible.** A core with dissolved gas bubbles loses most of the benefit.
5. **The benefit survives thinning of the walls.** If the shell erodes to a quarter of its thickness, the filled cell is still about 10 times stronger than an empty one of the same thickness.

## 1. Background

A Kresling pattern is a twisted origami tube. Compressing it makes the panels rotate and fold, so the tube shortens and twists at the same time ([Guest & Pellegrino 1994](https://doi.org/10.1115/1.2901553)). This makes it easy to fold small and expand inside the body, but it also means the structure is soft along the folding path.

Origami structures can be modelled as a network of bars (the panel edges) and hinges (the folds), which captures both stretching and folding at low cost ([Liu & Paulino 2017](https://doi.org/10.1098/rspa.2017.0348)). My original project used a finite-element digital twin in SOFA ([Faure et al. 2012](https://doi.org/10.1007/8415_2012_125)), driven by cardiac wall motion from the Stanford EchoNet-Dynamic dataset ([Ouyang et al. 2020](https://doi.org/10.1038/s41586-020-2145-8)). The new model here is simpler and fully open, so that the mechanism can be isolated and checked independently of the SOFA setup.

Why this matters: a blocked artery is usually reopened with a permanent metal stent, which stays in the vessel for life and can cause re-narrowing or clotting years later. Bioresorbable scaffolds were meant to fix that, but the best-known one (Abbott's Absorb) was withdrawn in 2017 after higher clot rates, partly because its struts had to be thick to be strong enough. A structure that is soft while it travels, stiffens only once in place, and then dissolves would avoid both problems. The open question this project addresses is whether a liquid core can supply that stiffness without thick walls.

## 2. Model

![Geometry](figures/fig1_geometry.png)

**Figure 1. One six-sided Kresling cell.** Left: the cell at rest. Middle: an empty cell at 50% compression folds inward. Right: a filled cell at the same compression bulges outward instead, because it must keep its volume.

**Geometry.** Top and bottom rings are regular polygons (6 sides by default) of radius 1, twisted relative to each other and joined by triangular side panels. All lengths are scaled to the ring radius, so results are dimensionless.

**Mechanics.** Each panel edge is a spring (axial stiffness *EA* = 1). Each fold is a rotational spring of stiffness κ per unit length (κ = 10⁻³ by default, so folding is much easier than stretching, as in a thin sheet). The end caps are soft sealing membranes.

**Core.** Three cases:

- *empty*: no core;
- *incompressible*: the enclosed volume cannot change (enforced exactly with a constraint);
- *compressible*: the core resists volume change with bulk modulus *B*, reported as the dimensionless number *B̂* = *B R²/EA*.

**Two analyses.**

- *Small-strain stiffness*: the linear response to a small squeeze, either uniform around the middle ring or a pinch at two opposite points.
- *Large compression*: the cell is shortened step by step from 0% to 70%. At each step the shape (ring radii and twist) settles to the lowest-energy state, assuming the cell stays symmetric. The axial force is the slope of energy against height.

**Checks.** Automated tests confirm that the volume formula matches a prism when untwisted, that the volume gradient matches a numerical derivative, that a rigid core gives the expected limit, that a pinch at constant volume is allowed, and that the core blocks the folding collapse. All 6 tests pass.

## 3. Results

**Small strains: no effect.** For a uniform squeeze the core changes stiffness by 0.01%, 0.12% and 1.2% at κ = 10⁻⁴, 10⁻³ and 10⁻². For a pinch the change is under 0.1%. A pinch can reshape the ring without changing its volume, so a liquid cannot resist it. This rules out the simple idea that "liquid fills the space and makes it stiff".

![Force and ratio](figures/fig2_force_ratio.png)

**Figure 2. Large compression. (a)** Force needed to compress one cell, empty and filled (log scale). The empty cell peaks at 1.13 (in units of *EA*) at about 47% compression and then gives way. The filled cell keeps getting stiffer: 3.3 at 30%, 11.7 at 50% and 52 at 70%. **(b)** Ratio of filled to empty force. It is 1.6 at the start, 3.4 at 30% and 13 at 50%. It reaches 17, the gain the SOFA twin reported at 10% radial deformation, only at about 54% axial compression.

**Why.** Folding a Kresling cell flat requires its enclosed volume to shrink. An empty cell can do that, so past a point the cheapest way to shorten it is to fold inward and the force drops. A filled cell cannot lose volume, so its rings have to expand outward (radius 1.41 at 50% compression, compared with 1.09 for the empty cell) and its panels have to stretch. Stretching is far stiffer than folding, so the force keeps rising. The core does not stiffen the walls; it takes away the easy way to collapse.

![Bulk and sensitivity](figures/fig3_bulk_sensitivity.png)

**Figure 3. (a)** Force at 50% compression against how incompressible the core is. A soft core (*B̂* ≤ 0.1) gives 1.0 to 1.06, barely above the empty cell's 0.90. The benefit appears around *B̂* ≈ 1 (force 2.2) and approaches the incompressible limit (11.7) by *B̂* ≈ 100 (11.1). **(b)** The advantage at 50% compression for different designs and wall thicknesses.

| Case | Empty | Filled | Ratio |
|---|---|---|---|
| Base (6 sides, κ = 10⁻³) | 0.90 | 11.7 | 13× |
| Softer folds (κ = 10⁻⁴) | 0.86 | 11.7 | 14× |
| Stiffer folds (κ = 10⁻²) | 1.14 | 12.0 | 11× |
| 5 sides | 0.66 | 12.3 | 19× |
| 8 sides | 0.99 | 11.4 | 12× |
| Wall at 75% thickness | 0.66 | 8.8 | 13× |
| Wall at 50% thickness | 0.56 | 5.9 | 11× |
| Wall at 25% thickness | 0.28 | 2.9 | 11× |

*Table 1. Force at 50% compression (units of EA). Thinner walls were modelled by scaling stretching stiffness with thickness and folding stiffness with thickness cubed, as for a thin plate.*

**What this means for design.**

- *Fill without gas.* A liquid's effective stiffness drops sharply with even a small amount of trapped gas, because gas is far more compressible than oil. The model says the benefit needs *B̂* of at least about 10, so a bubble-free fill matters more than the choice of liquid.
- *Fewer sides help.* A 5-sided cell gains 19× and an 8-sided cell 12×.
- *Erosion is survivable.* As a resorbable wall thins, both forces fall roughly in proportion and the ratio stays between 10× and 13×. The filled cell keeps its advantage while it degrades.

### The board's own load case: a 10% radial squeeze (December 2026 rerun)

![Radial rerun](figures/fig4_radial_rerun.png)

**Figure 4. (a)** Core-to-empty force ratio at a 10% radial squeeze against how strongly the unit's ends are held. **(b)** The same ratio against core pressure as the fill gets softer (lower bulk modulus, as with an air bubble), with the ends held at *k*ₐ = 100.

The original SOFA twin squeezed the unit radially, so I ran that case in the open model too. A liquid-filled unit squeezed 10% keeps its volume by getting about 23% longer. With free ends that costs little, and the core raises the force only 2.2-fold. The gain reaches the twin's 17-fold only when the ends are restrained with an axial stiffness of about 86 *EA*/*R*, and it keeps climbing beyond that (53-fold at 300). The force also rises almost linearly with core pressure, so a fill with a bubble keeps little of the effect (1.4-fold at *B̂* = 1). This reconciles the two models: the twin's 17-fold at 10% implies its unit's ends were effectively held, which a real unit would get from end caps and neighbouring units. How much restraint a real unit gets is the first thing to measure; a bench protocol is in the repository (`protocol/DATA-COLLECTION.md`).

### The original scene, rebuilt in SOFA (December 2026)

![SOFA rebuild](figures/fig5_sofa_rebuild.png)

**Figure 5. (a)** Force against radial deformation for the base unit (three storeys, 0.3 mm wall), dry and filled, ends free and held. **(b)** How much stiffer the core makes the unit, across ten cases. **(c)** The load at which the wall loses stability, core relative to dry.

Because the original SOFA files were lost, I rebuilt the scene in SOFA v24.06 with the SoftRobots plugin: a closed, thick-walled Kresling unit 10 mm wide and 15 mm tall, corotational finite elements, and the liquid core as a constraint that holds the cavity volume fixed. An inward radial load on the side wall was ramped slowly, across ten cases that vary mesh density, wall thickness (0.2 to 0.5 mm), number of storeys and end conditions.

SOFA agrees with the open model on the main point. With free ends the core makes the unit 2.2 to 2.7 times stiffer in every case, close to the open model's 2.2. With the ends held it makes the unit 31 to 70 times stiffer, well above the board's 17. The new result is about buckling: the wall dents inward locally, near the free rim, at the same load with or without the core (ratio 0.90 to 1.04), because the dent does not need to change the enclosed volume. If the dry unit is set to buckle at the board's 0.05 N, the filled unit buckles there too, so this rebuild does not reproduce 0.841 N at 10% deformation. The original mesh may have been too coarse to show local buckling, or the load may have been applied differently; the buckling load here is also not yet mesh-converged (it fell 17% when the mesh was refined). Whether a liquid core delays buckling in a real unit is the single most useful thing a bench test can measure.

## 4. Limitations

- The model is quasi-static and uses simple springs. It does not include fluid flow, viscosity, leakage, or the chemistry of degradation.
- Shapes are assumed to stay symmetric. Real cells may buckle unevenly, which would lower the empty cell's peak.
- The model is dimensionless and has not been fitted to any physical specimen; neither has the SOFA twin. It explains the mechanism and the size of the effect; it does not predict the 0.841 N value.
- Axial compression was modelled. The SOFA twin reported radial blocking force, and loading in a real vessel is mixed and cyclic.
- One geometry family was studied in depth.

## 5. Next steps

1. **Build and test physical cells.** Print or fold empty and oil-filled cells at the 10 mm scale, measure their force curves in axial and radial compression, and fit *EA* and κ. This is the first test of either model against a real object, and it decides whether the gain appears near 10% or near 50% deformation.
2. **Test the gas prediction.** Fill cells with degassed and deliberately aerated oil and compare.
3. **Degradation over time.** Hold cells in a saline or plasma substitute at body temperature and measure force weekly, to test whether the ratio holds as the wall erodes, as the model predicts.
4. **Radial and cyclic loading** in a soft tube that mimics a vessel, including pulsing pressure.
5. **Asymmetric collapse** in a full finite-element model, to check the symmetric assumption.

## Code and data

The model (`kresling/`), tests, the script that reruns every sweep and figure (`experiments/run_experiments.py`), and all results as CSV files are in the repository, with an AI-assistance disclosure (`AI_DISCLOSURE.md`).

## References

Faure, F., et al. (2012). SOFA: A multi-model framework for interactive physical simulation. In Y. Payan (Ed.), *Soft tissue biomechanical modeling for computer assisted surgery* (pp. 283–321). Springer. https://doi.org/10.1007/8415_2012_125

Guest, S. D., & Pellegrino, S. (1994). The folding of triangulated cylinders, Part I: Geometric considerations. *Journal of Applied Mechanics, 61*(4), 773–777. https://doi.org/10.1115/1.2901553

Liu, K., & Paulino, G. H. (2017). Nonlinear mechanics of non-rigid origami: An efficient computational approach. *Proceedings of the Royal Society A, 473*, 20170348. https://doi.org/10.1098/rspa.2017.0348

Ouyang, D., et al. (2020). Video-based AI for beat-to-beat assessment of cardiac function. *Nature, 580*, 252–256. https://doi.org/10.1038/s41586-020-2145-8
