# Figures and numbers: where each one comes from

Every figure has one command (`make <target>`), and every number in the README is read from a file under
`experiments/results/`. `tests/test_headline.py` fails if a README table and its file disagree. All results are simulation.

| Figure or table | Command | Data file | Script |
|---|---|---|---|
| Fig. 1 geometry and folding paths | `make fig1` | `experiments/results/folding_paths.csv` | `experiments/run_experiments.py` |
| Fig. 2 core/empty force ratio | `make fig2` | `experiments/results/folding_paths.csv`, `linear_stiffness.csv` | `experiments/run_experiments.py` |
| Fig. 3 bulk-modulus sensitivity | `make fig3` | `experiments/results/sensitivity_at_50pct.csv` | `experiments/run_experiments.py` |
| Fig. 4 radial 10% squeeze | `make fig4` | `experiments/results/radial_rerun.csv`, `radial_pressure.csv` | `experiments/radial_rerun.py` |
| Fig. 5 SOFA rebuild (ten cases) | `make fig5` | `experiments/results/sofa/summary.csv`, `curves.csv`, `calibration.json` | `sofa/run_sofa.py`, `sofa/plot_sofa.py` |
| Table: mesh convergence | `make convergence` | `experiments/results/sofa/convergence_free.csv` | `sofa/convergence.py` |
| Table: original-size reconstruction | `make original` | `experiments/results/sofa/original_size.csv` | `sofa/original_size.py` |
| Magnetic pre-contraction | `make magneto` | `experiments/results/sofa/magneto_w0.15_k4.csv` | `sofa/magneto.py` |

## Headline numbers

| Number | Value | File and column |
|---|---|---|
| Core/dry stiffness, original size, ends held | 21.8 to 27.3 | `sofa/original_size.csv`, `stiffness_ratio` where `ends = held` |
| Core/dry stiffness, original size, ends free | 1.18 to 1.26 | same file, `ends = free` |
| Core/dry buckling load, original size | 0.86 to 1.03 | same file, `instability_ratio` |
| Core/dry stiffness, 10 mm rebuild, ends free / held | 2.2 to 2.7 / 31 to 70 | `sofa/summary.csv`, `stiffness_ratio` |
| Dry buckling load vs mesh, E = 1 MPa | 0.72 N to 0.41 N, not converged | `sofa/convergence_free.csv`, `F_stable_max` |
| Radial 10% squeeze, free ends | 2.2x, unit 23.5% longer | `radial_rerun.csv`, row `k_axial = 0` |

Safe summary wording: "about 17x stiffer in simulation with the ends held; the core does not delay buckling".
The board's 0.841 N is not reproduced by any model here, and a bench test is the deciding step (`protocol/DATA-COLLECTION.md`).
