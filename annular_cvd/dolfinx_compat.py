"""Thin wrappers around the dolfinx calls whose signature has changed between minor versions.

Keep ALL version-specific dolfinx code here (see "Code portability policy" in ENVIRONMENT.md).  Developed and
tested against dolfinx 0.11; the fallbacks cover the 0.8-0.10 differences that are known.
"""
from __future__ import annotations

import numpy as np
from dolfinx import fem, geometry


def interpolation_points(element):
    """``element.interpolation_points`` is a method in older dolfinx and a property in newer ones."""
    ip = element.interpolation_points
    return ip() if callable(ip) else ip


def make_linear_problem(a, L, bcs, prefix: str, options: dict | None = None):
    """``LinearProblem`` requires ``petsc_options_prefix`` from 0.10 on; older versions do not accept it."""
    from dolfinx.fem.petsc import LinearProblem
    options = options or {}
    try:
        return LinearProblem(a, L, bcs=bcs, petsc_options_prefix=prefix, petsc_options=options)
    except TypeError:
        return LinearProblem(a, L, bcs=bcs, petsc_options=options)


def solve_linear_problem(problem):
    """Return the solution Function whether ``solve()`` returns it or only stores it in ``problem.u``."""
    res = problem.solve()
    if isinstance(res, fem.Function):
        return res
    return problem.u


class PointEvaluator:
    """Evaluate a Function (or several on the same mesh) at arbitrary points, with a cached bounding-box tree."""

    def __init__(self, mesh):
        self.mesh = mesh
        self.tree = geometry.bb_tree(mesh, mesh.topology.dim)

    def cells_for(self, points: np.ndarray) -> np.ndarray:
        """Cell index for every point (N, 3); raises if a point is outside the mesh."""
        cand = geometry.compute_collisions_points(self.tree, points)
        coll = geometry.compute_colliding_cells(self.mesh, cand, points)
        cells = np.empty(len(points), dtype=np.int32)
        for i in range(len(points)):
            links = coll.links(i)
            if len(links) == 0:
                raise ValueError(f"point {points[i]} is outside the mesh")
            cells[i] = links[0]
        return cells

    def eval(self, f: fem.Function, points: np.ndarray, cells: np.ndarray | None = None) -> np.ndarray:
        if cells is None:
            cells = self.cells_for(points)
        return np.asarray(f.eval(points, cells)).reshape(len(points), -1)[:, 0]
