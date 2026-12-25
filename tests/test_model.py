import numpy as np
import pytest

from kresling import KreslingCell, radial_stiffness


def test_untwisted_cell_volume_is_the_prism():
    c = KreslingCell(n=6, H=0.6, phi=0.0, cells=1)
    assert c.volume() == pytest.approx(1.5 * np.sqrt(3) * 0.6)


def test_volume_gradient_is_consistent():
    c = KreslingCell(n=5)
    g = c.volume_gradient()
    d = np.random.default_rng(0).normal(size=g.size) * 1e-6
    V1 = c.volume(c.nodes.ravel() + d)
    assert V1 - c.volume() == pytest.approx(g @ d, rel=1e-4)


def test_core_order_and_small_strain_gain_is_small():
    c = KreslingCell(n=6, kappa=1e-3)
    k0 = radial_stiffness(c, "none")
    k1 = radial_stiffness(c, "compressible", bulk=1e-2)
    k2 = radial_stiffness(c, "incompressible")
    assert 0 < k0 <= k1 <= k2
    assert k2 / k0 < 1.1  # ring hoop bars already carry a uniform squeeze


def test_rigid_core_limit():
    c = KreslingCell(n=6, kappa=1e-3)
    k2 = radial_stiffness(c, "incompressible")
    k_big = radial_stiffness(c, "compressible", bulk=1e6)
    assert k_big == pytest.approx(k2, rel=1e-3)


def test_pinch_is_volume_preserving_to_first_order():
    c = KreslingCell(n=6, kappa=1e-3)
    k0 = radial_stiffness(c, "none", load="pinch")
    k2 = radial_stiffness(c, "incompressible", load="pinch")
    assert k2 == pytest.approx(k0, rel=0.05)


def test_core_blocks_folding_collapse():
    from kresling.folding import FoldingCell
    c = FoldingCell(n=6, kappa=1e-3)
    hs = np.linspace(0.6, 0.2, 21)
    _, _, f0 = c.path(hs, "none")
    _, _, f1 = c.path(hs, "incompressible")
    assert f0.argmax() < len(hs) - 1      # the empty cell peaks and then softens
    assert np.all(np.diff(f1[1:-1]) > 0)  # the filled cell keeps stiffening
    assert f1[-2] / f0[-2] > 10


def test_vectorised_folding_energy_matches_loop():
    """FoldingCell.energy is vectorised; it must equal the plain sum over bars and hinges."""
    import numpy as np

    from kresling.folding import FoldingCell, _nodes
    from kresling.model import _dihedral

    c = FoldingCell(n=6, kappa=1e-3)
    rng = np.random.default_rng(0)
    for _ in range(25):
        rb, rt = rng.uniform(0.5, 1.5, 2)
        psi, h, th = rng.uniform(-1, 1), rng.uniform(0.1, 0.8), rng.uniform(0.5, 1)
        X = _nodes(c.n, rb, rt, psi, h)
        E = sum(0.5 * th * f / L0 * (np.linalg.norm(X[b] - X[a]) - L0) ** 2 for a, b, L0, f in c.bars)
        for i, j, k, l, kh, t0 in c.hinges:
            d = (_dihedral(X[i], X[j], X[k], X[l]) - t0 + np.pi) % (2 * np.pi) - np.pi
            E += 0.5 * th**3 * kh * d * d
        assert abs(c.energy(rb, rt, psi, h, th) - E) <= 1e-12 * max(1.0, abs(E))
