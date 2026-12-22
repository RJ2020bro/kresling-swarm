# Collecting new data on the liquid-core Kresling unit

The December 2026 rerun (`experiments/radial_rerun.py`, Figure 4) changes what needs to be measured. When a
liquid-filled unit is squeezed 10% radially, it keeps its volume by getting about 23% longer. Its stiffness then
depends almost entirely on what stops it lengthening:

- ends free: the core adds only about 2.2x;
- ends held about as stiffly as the board's SOFA setup must have held them: about 17x (the board's 0.841 N vs ~0.05 N);
- the force rises in step with core pressure, so a bubble in the fill (a soft core) loses most of the effect.

So the open question for a physical test is no longer "does the core help" but "how much axial restraint does a
real unit get from its end caps and neighbours, and how much does the force track core pressure". Both are cheap to
measure. Two tracks below: rerun the simulation with logging, and a bench test.

## Track A: rerun the SOFA twin with full logging

The scene is rebuilt in `sofa/` and runs headless (`python sofa/run_sofa.py`); it already writes every row below to
`experiments/results/sofa/curves.csv`. Use the template only for runs done in another SOFA setup.

For each run record one row in `data/sofa_runs.csv` (template in `protocol/templates/`):

| Column | What |
|---|---|
| run_id | A1, A2, ... |
| stage | dry / core |
| end_condition | free / one end fixed / both ends fixed |
| load_axis | radial / axial |
| load_step_N | load increment (the board used 0.01 N) |
| deformation_pct, force_N | the whole force-deformation curve, not one point (one row per step, or a separate CSV per run) |
| core_pressure_mmHg | read from the constant-volume constraint's Lagrange multiplier |
| length_change_pct | how much longer the unit got |
| mesh_elements, youngs_modulus_MPa, poisson | so the run can be repeated |

Minimum set: dry and core x free and both-ends-fixed x radial, plus one axial run each. Eight runs. Three repeats of
the dry radial run settle the baseline (the board shows 0.048 to 0.055 N).

## Track B: bench test with a scale model (no lab needed, about $40)

**Build.** Fold Kresling units from 160 gsm paper or cut them from 0.2 mm PET sheet, scaled up to about 40 mm
diameter so a kitchen-scale force reading is meaningful. Seal a thin balloon or nitrile finger cot inside as the core.
Fill one set with water (incompressible), one with water plus a 1 mL air bubble (soft core), and leave one empty.
Make 3 units of each, 9 in total.

**Equipment.** Digital kitchen scale (0.1 g resolution), a flat rigid plate, calipers, a ruler fixed upright, a
blood-pressure cuff gauge or an aquarium pressure gauge teed into the core through a needle and tubing (optional, for
core pressure), two small clamps for the end conditions.

**Procedure, per unit.**
1. Measure diameter and height at rest (calipers, 3 readings).
2. Lay the unit on its side on the scale, zero it, and press the plate down in 1 mm steps until the diameter is 10%
   smaller. Record force (g x 0.00981 = N) and height at each step.
3. Repeat with the ends free and with both ends clamped to a rigid frame.
4. With the pressure gauge fitted, record core pressure at each step.
5. Three repeats per unit; rest 2 minutes between repeats.

**Data sheet.** `protocol/templates/bench_runs.csv`: unit_id, core (empty/water/bubble), end_condition, repeat,
step, diameter_mm, height_mm, force_N, core_pressure_mmHg.

**Also record the buckling load.** Keep pressing until the wall suddenly dents or folds inward and note the force just before. The SOFA rebuild predicts the core does NOT raise this load (it stiffens the unit, but the wall still dents locally), which is the opposite of what the board implies, so this one measurement decides between them.

**Analysis.** For each unit and end condition, the force at 10% squeeze and the buckling force. Report the core/empty ratio as median and
range over repeats for: ends free vs clamped, water vs bubble. Predictions from the rerun, written down before
measuring: clamped water much higher than free water; free water about 2x empty; bubble well below water; force
rising with pressure; buckling force about the same with and without water.

**Why this is worth doing.** It is the first physical check of the project's central claim, it needs no lab or
human subjects (fine for OCSEF without new approvals), and every outcome is publishable in the paper: a match
supports the twin, and a mismatch shows which boundary condition the twin got wrong.

## What to write until the data exists

"In simulation, a liquid core raised the force needed for a 10% radial squeeze 17-fold (0.841 N vs about 0.05 N),
with the unit's ends held. An open re-analysis shows that this depends on how strongly the ends are restrained: with
free ends the gain is about 2-fold." Use the 0.048 to 0.055 N baseline range when giving a percentage
(+1,430% to +1,650%), or say 17-fold with 0.0495 N, and drop "1,652%" unless it is stated to use the lowest baseline.
