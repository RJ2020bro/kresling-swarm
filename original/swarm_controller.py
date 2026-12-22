"""Reconstruction of the original project's swarm controller (the files were lost; see BOARD.md).

What it rebuilds is the method on the board, not its exact numbers:
  * 100 units in a straight vessel whose wall pulses with a heart rhythm (default 180 BPM);
  * a per-unit for-loop update versus the same update written as one NumPy matrix operation (board steps 11-14);
  * a PID controller that steers the swarm's centre of mass along a target path, with the error measured as the
    distance from the centre of mass to the path over repeated trials (board steps 15-16).

The physics here is deliberately simple (point units, viscous drag, a pulsatile radial wall force, magnetic steering
as a bounded force on every unit). It shows why vectorizing matters and how the tracking error is defined. It is not
the SOFA finite-element twin, and its timings and errors will differ from the board's.

  python original/swarm_controller.py            # timing comparison + 100 tracking trials
"""
import time

import numpy as np

DT = 1e-3            # s
VESSEL_R = 2.0e-3    # m (4 mm lumen)
UNIT_R = 0.5e-3      # m, contact radius between units


def wall_offset(t, bpm=180.0, amp=0.15e-3):
    """Radial wall displacement of a pulsing vessel (m)."""
    return amp * np.sin(2 * np.pi * bpm / 60.0 * t)


def step_loop(pos, vel, target, t, k_mag=400.0, drag=40.0):
    """Reference update, one unit at a time (the original for-loop controller)."""
    n = len(pos)
    acc = np.zeros_like(pos)
    for i in range(n):
        acc[i] = k_mag * (target - pos[i]) - drag * vel[i]
        r = np.hypot(pos[i, 1], pos[i, 2])
        lim = VESSEL_R + wall_offset(t) - UNIT_R
        if r > lim:                                   # wall pushes the unit back in
            acc[i, 1:] -= 50.0 * (r - lim) * pos[i, 1:] / r
        for j in range(n):                            # unit-unit repulsion
            if i == j:
                continue
            d = pos[i] - pos[j]
            dist = np.sqrt(d @ d)
            if 0 < dist < 2 * UNIT_R:
                acc[i] += 20.0 * (2 * UNIT_R - dist) * d / dist
    vel = vel + DT * acc
    return pos + DT * vel, vel


def step_vec(pos, vel, target, t, k_mag=400.0, drag=40.0):
    """The same update as one matrix operation over all units (the vectorized controller)."""
    acc = k_mag * (target - pos) - drag * vel
    r = np.hypot(pos[:, 1], pos[:, 2])
    lim = VESSEL_R + wall_offset(t) - UNIT_R
    out = r > lim
    if out.any():
        acc[out, 1:] -= 50.0 * ((r[out] - lim) / r[out])[:, None] * pos[out, 1:]
    d = pos[:, None, :] - pos[None, :, :]
    dist = np.sqrt((d ** 2).sum(-1))
    np.fill_diagonal(dist, np.inf)
    close = dist < 2 * UNIT_R
    if close.any():
        w = np.where(close, 20.0 * (2 * UNIT_R - dist) / np.where(close, dist, 1.0), 0.0)
        acc += (w[:, :, None] * d).sum(1)
    vel = vel + DT * acc
    return pos + DT * vel, vel


def init_swarm(n=100, seed=0):
    rng = np.random.default_rng(seed)
    pos = np.column_stack([rng.uniform(-1e-3, 1e-3, n), rng.uniform(-1e-3, 1e-3, n), rng.uniform(-1e-3, 1e-3, n)])
    return pos, np.zeros_like(pos)


def path(t, speed=2e-3):
    """Target path: forward along the vessel axis with a gentle lateral S-curve (m)."""
    return np.array([speed * t, 0.4e-3 * np.sin(2 * np.pi * 0.5 * t), 0.0])


class PID:
    def __init__(self, kp=60.0, ki=20.0, kd=8.0):
        self.kp, self.ki, self.kd = kp, ki, kd
        self.i = np.zeros(3)
        self.prev = None

    def __call__(self, err, dt):
        self.i += err * dt
        d = np.zeros(3) if self.prev is None else (err - self.prev) / dt
        self.prev = err
        return self.kp * err + self.ki * self.i + self.kd * d


def tracking_trial(seed, seconds=2.0, n=100, noise=2e-4):
    """One trial: the PID sets where the swarm is pulled each step; returns mean |centre of mass - path| (m)."""
    rng = np.random.default_rng(seed)
    pos, vel = init_swarm(n, seed)
    pid = PID()
    errs = []
    for k in range(int(seconds / DT)):
        t = k * DT
        goal = path(t)
        com = pos.mean(0)
        cmd = goal + np.clip(pid(goal - com, DT), -1e-3, 1e-3)          # bounded magnetic steering target
        pos, vel = step_vec(pos, vel, cmd, t)
        pos += noise * DT * rng.standard_normal(pos.shape)              # blood-flow disturbance
        if t > 0.5:                                                     # ignore the start-up transient
            errs.append(np.linalg.norm(pos.mean(0) - path(t + DT)))
    return float(np.mean(errs))


def time_per_frame(step, n=100, frames=20):
    pos, vel = init_swarm(n)
    t0 = time.perf_counter()
    for k in range(frames):
        pos, vel = step(pos, vel, np.zeros(3), k * DT)
    return (time.perf_counter() - t0) / frames


if __name__ == "__main__":
    loop_ms, vec_ms = 1e3 * time_per_frame(step_loop), 1e3 * time_per_frame(step_vec)
    print(f"time per frame, 100 units: for-loop {loop_ms:.1f} ms, vectorized {vec_ms:.2f} ms "
          f"({100 * (1 - vec_ms / loop_ms):.1f}% less); a 180 BPM heart needs < 33 ms")
    errs = np.array([tracking_trial(s) for s in range(100)]) * 1e3
    print(f"tracking error over 100 trials: mean {errs.mean():.3f} mm, SD {errs.std(ddof=1):.3f} mm, "
          f"max {errs.max():.3f} mm (threshold 0.5 mm)")
