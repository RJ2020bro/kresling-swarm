"""Every number in the README's SOFA tables, recomputed from the committed result files.

No SOFA install is needed: these tests read experiments/results/. They fail if a table in the README
and the file it came from ever disagree. All values are simulation results.
"""
import csv
from pathlib import Path

R = Path(__file__).resolve().parents[1] / "experiments" / "results"


def rows(name):
    with open(R / name, newline="") as f:
        return list(csv.DictReader(f))


def span(vals, nd=2):
    return round(min(vals), nd), round(max(vals), nd)


def test_original_size_reconstruction():
    # "22 to 27x with ends held, about 1.2x free, buckling ratio 0.86 to 1.03"
    o = rows("sofa/original_size.csv")
    held = [float(r["stiffness_ratio"]) for r in o if r["ends"] == "held"]
    free = [float(r["stiffness_ratio"]) for r in o if r["ends"] == "free"]
    buck = [float(r["instability_ratio"]) for r in o]
    assert span(held, 1) == (21.8, 27.3)
    assert span(free) == (1.18, 1.26)
    assert span(buck) == (0.86, 1.03)
    assert max(buck) < 1.05          # the core never delays buckling


def test_rebuild_summary_table():
    s = rows("sofa/summary.csv")
    free = [float(r["stiffness_ratio"]) for r in s if r["ends"] == "free"]
    held = [float(r["stiffness_ratio"]) for r in s if r["ends"] == "held"]
    inst = [float(r["instability_ratio"]) for r in s]
    assert span(free, 1) == (2.2, 2.7)
    assert round(min(held)) == 31 and round(max(held)) == 70
    assert span(inst) == (0.91, 1.04)
    assert max(abs(float(r["core_volume_change_max"])) for r in s) < 1e-14


def test_mesh_convergence_table():
    c = rows("sofa/convergence_free.csv")
    by = {}
    for r in c:
        by.setdefault(int(r["tets"]), {})[r["core"] == "True"] = r
    tets = sorted(by)
    assert tets == [1296, 2304, 3600, 5184, 7056]
    dry = [float(by[t][False]["F_stable_max"]) for t in tets]
    assert dry == sorted(dry, reverse=True)            # buckling load still falling: not converged
    assert round(dry[0], 2) == 0.72 and round(dry[-1], 2) == 0.41
    for t in tets:
        ratio = float(by[t][True]["F_unstable"]) / float(by[t][False]["F_unstable"])
        assert 0.97 <= ratio <= 1.05


def test_radial_rerun_free_ends():
    r = rows("radial_rerun.csv")
    free = next(x for x in r if float(x["k_axial"]) == 0)
    assert round(float(free["ratio_10pct"]), 1) == 2.2
    assert 23 <= float(free["length_change_core_pct"]) <= 24   # "about 23% longer"
