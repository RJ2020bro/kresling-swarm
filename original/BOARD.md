# The original project, as recorded on the OCSEF 2026 board

The digital files from the original project (November 2025 to March 2026) were lost. This is a transcription of the
printed science-fair board, made in December 2026 from photographs, so that the project's design, procedure and
results are on record. Every number here is a **simulation result** (SOFA finite-element digital twin and Python
controllers). No physical prototype was built or tested.

Advisor: Mrs. Hanyin Silavong. Result: Honorable Mention, Biomedical Engineering, Orange County Science and Engineering Fair 2026.

## Problem: the compliance gap
Tools for heart and vessel surgery are either too stiff (they can damage delicate tissue) or too soft to do mechanical
work. The project proposed a bioresorbable, magneto-active soft robotic swarm for autonomous microsurgery inside blood
vessels: Kresling origami units with an incompressible liquid core, flexible while navigating and rigid enough to hold
an artery open, then absorbed by the body so no retrieval surgery is needed.

## Success criteria and constraints (from the board)
- Radial blocking force of about 0.84 N, enough to hold an artery open.
- Kinematic tracking error below 0.5 mm (target about 0.145 mm).
- Fully bioresorbable; absorbed about 72 hours after the procedure (simulated).
- No part wider than 10 mm (endoluminal use).
- Physics updated in under 33 ms per frame, to stay in sync with a heart at 180 BPM.
- Ordinary computers only; biocompatible polymers only; one academic year, purely computational.

## Design
- Kresling origami unit, 10 mm diameter, 15 mm tall, designed in Onshape and exported as an .obj mesh.
- Stage I: dry, hollow silk fibroin skeleton.
- Stage II: the same skeleton with a soybean oil hydrostatic core (modelled as a constant-volume constraint on the
  inner cavity) and a silk fibroin plus magnetic outer layer.
- Swarm modes: "moving" (soft, fluid, flexible, units spread out) and "scaffold" (units reconfigure into a ring that
  supports a collapsing artery).

## Materials and software
Laptop workstation (32 GB RAM), 4K monitor, 2 Chromebooks. SOFA v22.12 with the SoftRobots plugin; Onshape; VS Code;
Python 3.10; NumPy 1.24; PyTorch 2.1 (pathfinding and cardiac motion prediction); SciPy; Matplotlib. Data: Stanford
EchoNet-Dynamic (7.04 GB, 10,030 apical four-chamber echocardiography videos; wall velocities up to 180 BPM).

## Procedure (17 steps, condensed)
1-3. Set up Python 3.10 and SOFA v22.12; install NumPy, Matplotlib, SciPy; download EchoNet-Dynamic.
4. Design the Kresling unit (10 mm x 15 mm) in Onshape; export .obj.
5. Import into SOFA as an FEM soft body.
6-7. Load the dry skeleton with a simulated 0.05 N systolic load. Finding: it buckled at about 0.05 N.
8. Add a constant-volume "hydrostatic core" constraint to the inner cavity (incompressible fluid fill).
9. Re-apply load in 0.01 N steps until 10% deformation. Finding: 0.841 N, about 1,600% higher.
10. Compare with Stage I.
11-12. Instantiate 100 units in the vessel simulation with an iterative for-loop controller. Finding: 142 ms per frame,
    too slow for real-time cardiac tracking.
13-14. Replace the loop with NumPy vectorization (the swarm as one matrix). Finding: 18 ms per frame, in sync with a
    180 BPM heart.
15. Program a target path through the vessel; steer the swarm's magneto-active movement with a PID controller.
16. Measure kinematic tracking error (swarm centre of mass to target path) across 100 trials.
17. Compare blocking force and tracking error with the chosen safety benchmarks.

## Results reported on the board
| Quantity | Value |
|---|---|
| Dry skeleton (Stage I) buckling load | about 0.05 N (0.051 N on the revision page; 0.048 to 0.055 N across v1 trials) |
| With liquid core | 0.841 N at the 10% deformation threshold (about 1,600%; "1,652%" and "0.061 N to 0.845 N, Stage I to Stage III" on the retest page) |
| Core pressure | rose roughly linearly with actuation, 0 to about 18.8 mmHg |
| Time per frame, 100 units | 142 ms (for-loop) to 18 ms (vectorized), an 87.3% reduction |
| Average GPU latency (initial trial) | 4.08 ms; "stable 4 ms" on the retest page |
| Kinematic tracking error | 0.145 mm (initial trials: mean 0.150 mm, SD 0.155 mm); 71% margin against a 0.5 mm threshold |
| Bioresorption | simulated over 72 hours |

## Things to reconcile before reusing these numbers
- 1,600% vs 1,652%, 0.841 N vs 0.845 N, and a 0.05 N vs 0.061 N baseline appear on different pages. Pick one set
  (0.0495 N to 0.841 N is exactly 17 times, i.e. +1,600%) and say which stage it describes.
  Resolved arithmetic (Dec 2026): 0.841 / 0.048 = 17.52, which is exactly "+1,652%", so that figure uses the lowest
  v1 baseline trial. Against the full baseline range 0.048-0.055 N the rise is +1,430% to +1,650%; against 0.051 N
  it is +1,550%. The 0.061 N to 0.845 N pair is a different (retest) stage and gives +1,285%; don't mix it in.
- The board ties the 0.841 N target to "Society of Thoracic Surgeons safety standards". STS guidelines are not
  known to set a radial-force number for intravascular devices, and the target equals the result to three digits.
  Unless the exact source can be cited, describe 0.84 N as the project's own design target, not an STS standard.
- The board says the solution was "proved" and "validated". Since everything is simulated, "the simulation showed"
  is the accurate wording.
