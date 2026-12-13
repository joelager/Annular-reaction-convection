"""Structured quadrilateral mesh of the dimensionless annulus domain (Gmsh, in memory).

Coordinates: x[0] = rbar in [r*, 1],  x[1] = xbar in [x_min, x_max]   (xbar = (z/D_h)/(Re Pr)).
The same mesh therefore serves every Pe; Pe only enters the weak form through the axial-diffusion coefficient.

The wall temperature step is at xbar = 0.  By default (``x_min = 0``) the inlet is at xbar = 0.  With ``x_min < 0``
an upstream section [x_min, 0] is added: the inlet moves to x_min and the upstream walls get their own tags, so that the
solver can treat them as adiabatic or cold.  This is only needed when axial conduction is switched on.

Boundary tags (facets):
    Inlet, OuterWall (0 <= xbar <= x_max), Outlet (xbar = x_max), InnerWall (0 <= xbar <= x_max),
    UpOuterWall, UpInnerWall (x_min <= xbar <= 0, only when x_min < 0).
Cell tag: Domain.

Grading
  * axial : geometric progression away from the step (first cell ``first_cell_x`` on both sides of xbar = 0,
            or ratio ``grading_x`` downstream if ``first_cell_x`` is None).
  * radial: Gmsh "Bump" distribution, clustering toward both walls (``params.bump_r`` < 1 clusters more).

No files are written; Gmsh is initialised and finalised inside ``build``.
"""
from __future__ import annotations

import math

from dataclasses import dataclass

import numpy as np
from mpi4py import MPI
from scipy.optimize import brentq

from annular_cvd.parameters import AnnulusParameters

TAGS = {"Inlet": 1, "OuterWall": 2, "Outlet": 3, "InnerWall": 4, "Domain": 5, "UpOuterWall": 6, "UpInnerWall": 7}


def progression_ratio(length: float, n: int, first: float) -> float:
    """Ratio q of a geometric progression with n cells, total ``length`` and first cell ``first``."""
    if first * n >= length * (1.0 - 1e-12):
        return 1.0                                   # uniform mesh is already finer than requested
    # log-safe form:  first*(q^n - 1)/(q - 1) = length.  Work with s = log(q) >= s0 > 0:
    #   log(q^n - 1) - log(q - 1) = (n-1) s + log(1 - q^-n) - log(1 - q^-1)
    # For very large q the correction terms vanish; for s -> 0 the sum -> n * first.
    s_lo = math.log(1.0 + 1e-10)
    s_hi = math.log(10.0)

    def f(s):
        s = min(max(s, s_lo), s_hi)
        if n * s > 700.0:                                    # q^n would overflow
            return math.log(first / length) + (n - 1) * s
        return (math.log(first / length) + (n - 1) * s + math.log1p(-math.exp(-n * s))
                - math.log1p(-math.exp(-s)))
    s = brentq(f, s_lo - 1.0, s_hi + 1.0, xtol=1e-14, rtol=1e-13)
    return math.exp(s)


@dataclass
class AnnulusMesh:
    mesh: object
    cell_tags: object
    facet_tags: object
    tags: dict
    axial_ratio: float
    params: AnnulusParameters

    @property
    def r_breaks(self) -> np.ndarray:
        """Sorted radial vertex coordinates (cell boundaries in rbar) of the structured mesh."""
        x = self.mesh.geometry.x
        on_inlet = np.abs(x[:, 1] - self.params.x_min) < 1e-12
        return np.unique(np.round(x[on_inlet, 0], 14))


class AnnulusMeshBuilder:
    def __init__(self, params: AnnulusParameters):
        self.params = params

    def build(self, comm=MPI.COMM_SELF) -> AnnulusMesh:
        import gmsh
        from dolfinx.io.gmsh import model_to_mesh
        from dolfinx.mesh import exterior_facet_indices

        p = self.params
        rs, xmax, xmin = p.r_star, p.x_max, p.x_min
        if xmin > 0:
            raise ValueError("x_min must be <= 0")
        upstream = xmin < 0
        if p.first_cell_x is not None:
            q = progression_ratio(xmax, p.n_x, p.first_cell_x)
            q_up = progression_ratio(-xmin, p.n_x_up, p.first_cell_x) if upstream else 1.0
        else:
            q = p.grading_x
            q_up = p.grading_x

        gmsh.initialize()
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.model.add("annulus")
            geo = gmsh.model.geo
            p1 = geo.addPoint(rs, 0.0, 0.0)
            p2 = geo.addPoint(1.0, 0.0, 0.0)
            p3 = geo.addPoint(1.0, xmax, 0.0)
            p4 = geo.addPoint(rs, xmax, 0.0)
            l0 = geo.addLine(p1, p2)             # xbar = 0 (inlet if there is no upstream section)
            l_out_wall = geo.addLine(p2, p3)     # outer wall, rbar = 1
            l_outlet = geo.addLine(p3, p4)       # outlet,     xbar = x_max
            l_in_wall = geo.addLine(p4, p1)      # inner wall, rbar = r*
            loop = geo.addCurveLoop([l0, l_out_wall, l_outlet, l_in_wall])
            surf = geo.addPlaneSurface([loop])
            surfaces = [surf]

            radial = (p.n_r + 1, "Bump", p.bump_r)
            geo.mesh.setTransfiniteCurve(l0, *radial)
            geo.mesh.setTransfiniteCurve(l_outlet, *radial)
            geo.mesh.setTransfiniteCurve(l_out_wall, p.n_x + 1, "Progression", q)       # fine cells at the step
            geo.mesh.setTransfiniteCurve(l_in_wall, p.n_x + 1, "Progression", 1.0 / q)  # starts at the outlet
            geo.mesh.setTransfiniteSurface(surf)
            geo.mesh.setRecombine(2, surf)

            if upstream:
                p5 = geo.addPoint(rs, xmin, 0.0)
                p6 = geo.addPoint(1.0, xmin, 0.0)
                l_inlet = geo.addLine(p5, p6)
                l_up_out = geo.addLine(p6, p2)    # upstream outer wall, from the inlet toward the step
                l_up_in = geo.addLine(p1, p5)     # upstream inner wall, from the step toward the inlet
                loop_up = geo.addCurveLoop([l_inlet, l_up_out, -l0, l_up_in])
                surf_up = geo.addPlaneSurface([loop_up])
                surfaces.append(surf_up)
                geo.mesh.setTransfiniteCurve(l_inlet, *radial)
                geo.mesh.setTransfiniteCurve(l_up_out, p.n_x_up + 1, "Progression", 1.0 / q_up)
                geo.mesh.setTransfiniteCurve(l_up_in, p.n_x_up + 1, "Progression", q_up)
                geo.mesh.setTransfiniteSurface(surf_up)
                geo.mesh.setRecombine(2, surf_up)
            geo.synchronize()                    # required before addPhysicalGroup

            gm = gmsh.model
            if upstream:
                gm.addPhysicalGroup(1, [l_inlet], TAGS["Inlet"], name="Inlet")
                gm.addPhysicalGroup(1, [l_up_out], TAGS["UpOuterWall"], name="UpOuterWall")
                gm.addPhysicalGroup(1, [l_up_in], TAGS["UpInnerWall"], name="UpInnerWall")
            else:
                gm.addPhysicalGroup(1, [l0], TAGS["Inlet"], name="Inlet")
            gm.addPhysicalGroup(1, [l_out_wall], TAGS["OuterWall"], name="OuterWall")
            gm.addPhysicalGroup(1, [l_outlet], TAGS["Outlet"], name="Outlet")
            gm.addPhysicalGroup(1, [l_in_wall], TAGS["InnerWall"], name="InnerWall")
            gm.addPhysicalGroup(2, surfaces, TAGS["Domain"], name="Domain")
            gm.mesh.generate(2)

            md = model_to_mesh(gm, comm, 0, gdim=2)
        finally:
            gmsh.finalize()

        # return type differs between dolfinx versions: MeshData (>= 0.10) or a tuple (older)
        if hasattr(md, "mesh"):
            mesh, cell_tags, facet_tags = md.mesh, md.cell_tags, md.facet_tags
        else:
            mesh, cell_tags, facet_tags = md[0], md[1], md[2]

        # self-check: every boundary facet carries a boundary tag and no interior facet is tagged
        mesh.topology.create_connectivity(mesh.topology.dim - 1, mesh.topology.dim)
        exterior = set(exterior_facet_indices(mesh.topology).tolist())
        tagged = set(facet_tags.indices.tolist())
        if exterior != tagged:
            raise RuntimeError(f"{len(exterior - tagged)} boundary facets are untagged, "
                               f"{len(tagged - exterior)} interior facets are tagged")
        return AnnulusMesh(mesh, cell_tags, facet_tags, dict(TAGS), q, p)
