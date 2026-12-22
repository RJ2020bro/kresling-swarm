"""The SOFA mesh is valid without SOFA: closed, conforming, positively oriented, right volumes."""
import os, sys
from collections import Counter
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "sofa"))
from kresling_mesh import unit_mesh, enclosed_volume, tet_volumes


def faces(tets):
    c = Counter()
    for t in tets:
        for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            c[tuple(sorted(t[list(f)]))] += 1
    return c


def test_mesh_is_conforming_and_closed():
    for storeys, k in ((1, 2), (3, 3)):
        m = unit_mesh(storeys=storeys, k=k)
        c = faces(m["tets"])
        assert max(c.values()) == 2                       # no face shared by three tets
        assert sum(v == 1 for v in c.values()) == 2 * len(m["outer"])   # boundary = outer + inner surface


def test_volumes():
    m = unit_mesh(wall=0.3, k=3)
    P = m["points"]
    v = tet_volumes(P, m["tets"])
    assert (v > 0).all()
    vo, vi = enclosed_volume(P, m["outer"]), enclosed_volume(P, m["inner"])
    assert vo > vi > 0
    assert abs((vo - vi) - v.sum()) < 1e-6 * vo           # tets fill exactly the wall


def test_size_matches_board():
    m = unit_mesh()
    P = m["points"]
    assert abs(np.hypot(P[:, 0], P[:, 1]).max() - 5.0) < 1e-9   # 10 mm diameter
    assert abs(P[:, 2].max() - 15.0) < 1e-9                       # 15 mm tall
