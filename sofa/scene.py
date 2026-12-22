"""SOFA scene: one thick-walled Kresling unit, dry or with a sealed incompressible core, squeezed radially.

Rebuilds the original project's load case (board steps 5-9) as far as the board describes it: FEM soft body,
constant-volume constraint on the inner cavity (SoftRobots SurfacePressureConstraint, volume growth held at 0),
inward radial load on the side wall, ramped until the unit's mean radius drops 10%.
"""
from __future__ import annotations

import numpy as np
import Sofa
import Sofa.Simulation

from kresling_mesh import unit_mesh

PLUGINS = ["Sofa.Component.AnimationLoop", "Sofa.Component.Constraint.Lagrangian.Correction",
           "Sofa.Component.Constraint.Lagrangian.Solver", "Sofa.Component.Constraint.Projective",
           "Sofa.Component.LinearSolver.Direct", "Sofa.Component.Mapping.Linear", "Sofa.Component.Mass",
           "Sofa.Component.MechanicalLoad", "Sofa.Component.ODESolver.Backward", "Sofa.Component.SolidMechanics.FEM.Elastic",
           "Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Constant",
           "Sofa.Component.Topology.Container.Dynamic", "SoftRobots"]


def build(root, mesh, core: bool, ends: str, E: float, nu: float = 0.45):
    for p in PLUGINS:
        root.addObject("RequiredPlugin", name=p)
    root.dt = 0.01
    root.gravity = [0, 0, 0]
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("GenericConstraintSolver", maxIterations=500, tolerance=1e-10)
    u = root.addChild("unit")
    u.addObject("EulerImplicitSolver", firstOrder=True, rayleighStiffness=0.0, rayleighMass=0.0)
    u.addObject("SparseLDLSolver", template="CompressedRowSparseMatrixMat3x3d")
    P = mesh["points"]
    u.addObject("TetrahedronSetTopologyContainer", name="topo", position=P.tolist(), tetrahedra=mesh["tets"].tolist())
    u.addObject("MechanicalObject", name="dofs", template="Vec3d")
    u.addObject("UniformMass", totalMass=1e-6)
    u.addObject("TetrahedronFEMForceField", youngModulus=E, poissonRatio=nu, method="large")
    bot, top = mesh["bottom"], mesh["top"]
    rim0 = int(np.argmin(np.abs(P[:, 1]) + np.abs(P[:, 2]) - P[:, 0]))      # outer bottom rim point on +x
    centre = int(np.argmin(np.hypot(P[:, 0], P[:, 1]) + P[:, 2]))           # outer bottom cap centre
    if ends == "free":          # bottom may slide radially; only rigid motion removed; top fully free
        u.addObject("PartialFixedProjectiveConstraint", indices=bot.tolist(), fixedDirections=[0, 0, 1])
        u.addObject("PartialFixedProjectiveConstraint", indices=[centre], fixedDirections=[1, 1, 0])
        u.addObject("PartialFixedProjectiveConstraint", indices=[rim0], fixedDirections=[0, 1, 0])
    elif ends == "held":        # both ends held axially (cannot lengthen), free to contract radially
        u.addObject("PartialFixedProjectiveConstraint", indices=np.r_[bot, top].tolist(), fixedDirections=[0, 0, 1])
        u.addObject("PartialFixedProjectiveConstraint", indices=[centre], fixedDirections=[1, 1, 0])
        u.addObject("PartialFixedProjectiveConstraint", indices=[rim0], fixedDirections=[0, 1, 0])
    else:
        raise ValueError(ends)
    side = np.setdiff1d(mesh["side_outer"], np.r_[bot, top])
    rad = P[side, :2] / np.hypot(P[side, 0], P[side, 1])[:, None]
    load = u.addObject("ConstantForceField", name="load", indices=side.tolist(), forces=np.zeros((len(side), 3)).tolist())
    u.addObject("LinearSolverConstraintCorrection")
    if core:
        c = u.addChild("cavity")
        c.addObject("MeshTopology", position=P.tolist(), triangles=mesh["inner"].tolist())
        c.addObject("MechanicalObject", name="cav", template="Vec3d", position=P.tolist())
        c.addObject("SurfacePressureConstraint", name="spc", triangles=mesh["inner"].tolist(), value=0.0, valueType="volumeGrowth")
        c.addObject("IdentityMapping")
    return dict(unit=u, load=load, side=side, rad=rad)


def squeeze(mesh, core, ends, E, forces, settle=40):
    """Ramp the total inward radial force through `forces` (N). Returns rows of (F, deformation, length change, cavity volume)."""
    from kresling_mesh import enclosed_volume
    root = Sofa.Core.Node("root")
    h = build(root, mesh, core, ends, E)
    Sofa.Simulation.init(root)
    side, rad = h["side"], h["rad"]
    P0 = mesh["points"]
    r0 = np.hypot(P0[side, 0], P0[side, 1]).mean()
    L0 = P0[mesh["top"], 2].mean() - P0[mesh["bottom"], 2].mean()
    V0 = enclosed_volume(P0, mesh["inner"])
    out = []
    for F in forces:
        f = -(F / len(side)) * np.c_[rad, np.zeros(len(side))]
        h["load"].forces.value = f.tolist()
        prev = None
        for _ in range(settle):
            Sofa.Simulation.animate(root, root.dt.value)
            x = h["unit"].dofs.position.array()
            if prev is not None and np.abs(x - prev).max() < 1e-7:
                break
            prev = x.copy()
        x = h["unit"].dofs.position.array()
        r = np.hypot(x[side, 0], x[side, 1]).mean()
        L = x[mesh["top"], 2].mean() - x[mesh["bottom"], 2].mean()
        out.append(dict(force_N=F, deformation=1 - r / r0, length_change=L / L0 - 1,
                        cavity_volume_change=enclosed_volume(np.asarray(x), mesh["inner"]) / V0 - 1))
    Sofa.Simulation.unload(root)
    return out
