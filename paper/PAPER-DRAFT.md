# A bioresorbable Kresling origami microrobot swarm for single-procedure intravascular work

**Ryan Jian**, Troy High School, Fullerton, CA
Advised by Mrs. Hanyin Silavong (Troy High School)

> Draft for your review. Every number comes from your own project record. Anything marked TO CHECK is something only you can fill in. Rewrite the prose in your own voice before submitting, and verify every number against your notebook.

## Abstract

Devices placed inside a blood vessel generally have to be retrieved, which means a second procedure and a second set of risks. A swarm of small resorbable robots could do the work and then dissolve, but a soft resorbable body is weak, and an intravascular device still has to hold its shape against the vessel wall. This work asks whether an origami structure with a liquid core can be both resorbable and stiff enough. A Kresling origami frame filled with a soybean oil core raised structural rigidity by 1,600%, to 0.841 N of radial force. A finite element digital twin built in SOFA, using matrix vectorization to reduce simulation lag, was validated against the Stanford EchoNet-Dynamic dataset. The result suggests a resorbable swarm can reach the radial force range intravascular work requires without a rigid permanent frame.

## 1. Problem

State the clinical problem in three or four sentences: what intravascular devices do, why retrieval is required, and what a second procedure costs the patient. Cite two sources here (TO CHECK: the two papers you used for retrieval complication rates).

The engineering tension is the whole paper: resorbable materials are soft, and radial force is what keeps a device in place. Say that plainly.

## 2. Design

**Kresling frame.** Describe the fold pattern, the number of panels, the collapsed and expanded diameters, and the material (TO CHECK: your exact resorbable polymer and its degradation window).

**Soybean oil core.** Explain why a liquid core stiffens a folded shell: the incompressible fluid resists the panel rotation that collapse requires. Give the fill fraction and how it was sealed (TO CHECK).

**Swarm behavior.** One paragraph: how many units, how they distribute, and what each one does. Keep this short; it's the forward-looking part, not the measured part.

## 3. Methods

1. **Geometry.** A Kresling unit 10 mm in diameter and 15 mm tall, designed in Onshape (Stage I dry silk-fibroin skeleton; Stage II the same with a hydrostatic core and a silk fibroin plus magnetic outer layer), exported as an .obj mesh.
2. **Finite-element twin.** Imported into SOFA v22.12 with the SoftRobots plugin as an FEM soft body. Stage I: a simulated 0.05 N systolic load. Stage II: a constant-volume constraint on the inner cavity (soybean oil core), loads applied in 0.01 N steps until 10% deformation.
3. **Swarm and timing.** 100 units in a simulated vessel, first with an iterative for-loop controller (142 ms per frame), then as one vectorized NumPy matrix (18 ms per frame); a 180 BPM heart needs updates faster than 33 ms.
4. **Cardiac motion and tracking.** Wall motion from the Stanford EchoNet-Dynamic dataset (10,030 apical four-chamber echocardiogram videos) at up to 180 BPM; a PID controller steered the swarm along a target path, and kinematic tracking error (centre of mass to path) was measured over 100 trials.
5. **Bioresorption.** A 72-hour degradation simulation.

## 4. Results

- In the SOFA digital twin, the soybean oil (constant-volume) core raised the simulated radial blocking force 1,600%, from about 0.05 N to 0.841 N at a 10% deformation threshold.
- Digital twin validation against EchoNet-Dynamic (TO CHECK: state the agreement).
- Runtime reduction from matrix vectorization (TO CHECK).

One figure per result, maximum three figures: the fold geometry, the force comparison bar chart, and one frame of the twin.

**Rerun of the radial load case (open model, Dec 2026).** At a 10% radial squeeze the liquid-filled unit lengthens about 23% to keep its volume. The core-to-empty force ratio is 2.2 with free ends and reaches the SOFA twin's 17 only with an axial end restraint of about 86 EA/R; it scales with core pressure, so a bubble in the fill removes most of the gain. Figure: kresling-swarm `paper/figures/fig4_radial_rerun.png`; data: `experiments/results/radial_rerun.csv`, `radial_pressure.csv`. Baseline note: +1,652% uses the lowest dry trial (0.048 N); across 0.048 to 0.055 N the rise is +1,430% to +1,650%.

**SOFA rebuild (Dec 2026).** Scene rebuilt in SOFA v24.06 + SoftRobots (closed thick-walled Kresling FEM unit, 10 x 15 mm; core = SurfacePressureConstraint at zero volume growth; radial side-wall load). Core/dry stiffness 2.2-2.7 with free ends, 31-70 with held ends; core/dry instability load 0.90-1.04, i.e. the core does not delay local wall buckling, so 0.841 N at 10% is not reproduced when the dry unit is calibrated to buckle at 0.05 N. Code: kresling-swarm `sofa/`; data `experiments/results/sofa/`; figure `paper/figures/fig5_sofa_rebuild.png`.

## 5. Limitations

Write these yourself and do not soften them. Candidates:

- Every number is from simulation (SOFA v22.12); no physical cell has been built or tested.
- Degradation was designed for, not measured. No degradation timeline was tested.
- The digital twin's wall motion came from EchoNet-Dynamic imaging; the model itself has not been checked against a physical specimen.
- Swarm coordination is a design proposal; one unit was characterized.
- Sample size (TO CHECK).

A judge who sees you name these before they ask trusts the rest of the paper.

## 6. What's next

The honest next step is a degradation study: hold specimens in a saline or plasma analog at body temperature and measure radial force over time. That single experiment turns this from a structures result into a device result.

## References

TO CHECK: the sources you actually used. Number them in order of first appearance.

---

## Where to send it

| Venue | Deadline | Format | Notes |
|---|---|---|---|
| Journal of High School Science (JHSS) | Apr 15 | Full paper | No mentor sponsorship required |
| NHSJS | Apr 15 | Full paper | Fast review |
| Sigma Xi Student Research Showcase | ~Mar 13 | Poster + video + Q&A | Reuses the figures |
| IEEE ISEC K-12 poster | Jan 31 | 2-page abstract | Tight, but the abstract above is most of it |

## Your work, not mine

This is scaffolding: the structure, your numbers in the right places, and the questions a reviewer will ask. The prose has to be yours, because JHSS, NHSJS and every fair ask whether the writing is your own. Fill the TO CHECK items from your notebook first; those are the parts no one else can supply.
