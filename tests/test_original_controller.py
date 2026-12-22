"""The reconstructed swarm controller: the vectorized update must equal the for-loop update, run faster, and keep
the swarm's centre of mass on its path."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "original"))
import swarm_controller as S  # noqa: E402


def test_vectorized_equals_loop():
    p, v = S.init_swarm(100, 1)
    p[:5] = p[0] + 1e-4 * np.arange(5)[:, None]          # force some unit-unit contacts
    p[5, 1] = S.VESSEL_R                                   # and one wall contact
    a, b = S.step_loop(p.copy(), v.copy(), np.zeros(3), 0.01), S.step_vec(p.copy(), v.copy(), np.zeros(3), 0.01)
    assert np.allclose(a[0], b[0], atol=1e-15) and np.allclose(a[1], b[1], atol=1e-12)


def test_vectorized_is_faster():
    assert S.time_per_frame(S.step_vec, frames=10) < S.time_per_frame(S.step_loop, frames=3) / 5


def test_tracking_under_threshold():
    assert S.tracking_trial(0, seconds=1.0) < 0.5e-3
