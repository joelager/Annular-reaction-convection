"""DOLFINx finite-element solver for the Lundberg thermal entry problem (Phase 1, Step D).

Dimensionless domain  (rbar, xbar) in [r*, 1] x [x_min, x_max]   (x[0] = rbar, x[1] = xbar), x_min = 0 by default

    w(rbar) d(theta)/d(xbar) = d/d(rbar)( rbar d(theta)/d(rbar) )
                               + c rbar d^2(theta)/d(xbar)^2,       c = 1 / (4 (1 - r*)^2 Pe^2)

The last term is only present when ``params.include_axial_diffusion`` is True (default: parabolic limit, c = 0).

Weak form (u trial, v test; the outlet is free):

    int ( w u_x v + rbar u_r v_r + c rbar u_x v_x ) drbar dxbar = int_{flux walls} rbar Phi/(2 (1 - r*)) v dxbar

Boundary conditions
  * theta = 0 at the Inlet.
  * Each wall is EITHER held at a temperature (Dirichlet, ``theta_inner`` / ``theta_outer``)
    OR carries a unit-type heat flux (Neumann, ``inner_flux`` / ``outer_flux``), where the reduced wall flux is
    Lundberg's  Phi_i = -2 (1 - r*) d(theta)/d(rbar)|_{r*},   Phi_o = +2 (1 - r*) d(theta)/d(rbar)|_1,
    i.e. Phi > 0 means heat flows INTO the gas.
  * At the corners (r*, 0) and (1, 0) the Dirichlet values win.

Lundberg's four fundamental solutions (``LundbergSolver.for_kind``):
    "1i"  theta_i = 1, theta_o = 0        "1o"  theta_i = 0, theta_o = 1
    "4i"  Phi_i = 1,   theta_o = 0        "4o"  Phi_o = 1,   theta_i = 0

The class has the same ``evaluate(xbar)`` interface as ``LundbergAnalytical`` and ``MOLSolver``.

Serial only (the mesh is built on COMM_SELF).
"""
from __future__ import annotations

import numpy as np
import ufl
from dolfinx import fem
from petsc4py import PETSc

from annular_cvd.dolfinx_compat import (PointEvaluator, interpolation_points, make_linear_problem,
                            solve_linear_problem)
from annular_cvd.mesh_builder import AnnulusMesh, AnnulusMeshBuilder
from annular_cvd.parameters import AnnulusParameters

_KINDS = {
    "1i": dict(theta_inner=1.0, theta_outer=0.0),
    "1o": dict(theta_inner=0.0, theta_outer=1.0),
    "4i": dict(inner_flux=1.0, theta_outer=0.0),
    "4o": dict(outer_flux=1.0, theta_inner=0.0),
}


class LundbergSolver:
    """Finite-element thermal-entry solution (first and fourth kind boundary conditions).

    Parameters
    ----------
    params       : geometry, Pe, axial-diffusion toggle and mesh controls (``AnnulusParameters``)
    theta_inner  : reduced inner-wall temperature (inlet temperature is 0); ignored if ``inner_flux`` is given
    theta_outer  : reduced outer-wall temperature; ignored if ``outer_flux`` is given
    degree       : Lagrange degree (2 by default)
    quad_degree  : quadrature degree of the weak form (the weight contains ln(rbar))
    inner_flux   : if not None, the inner wall carries this reduced flux Phi_i instead of a fixed temperature
    outer_flux   : if not None, the outer wall carries this reduced flux Phi_o instead of a fixed temperature
    """

    def __init__(self, params: AnnulusParameters, theta_inner: float = 1.0, theta_outer: float = 0.0,
                 degree: int = 2, quad_degree: int = 8, amesh: AnnulusMesh | None = None, *,
                 inner_flux: float | None = None, outer_flux: float | None = None):
        self.params = params
        self.inner_flux = None if inner_flux is None else float(inner_flux)
        self.outer_flux = None if outer_flux is None else float(outer_flux)
        self.theta_inner = None if self.inner_flux is not None else float(theta_inner)
        self.theta_outer = None if self.outer_flux is not None else float(theta_outer)
        self.degree = degree
        self.quad_degree = quad_degree
        self.amesh = amesh if amesh is not None else AnnulusMeshBuilder(params).build()
        self.mesh = self.amesh.mesh
        self.uh: fem.Function | None = None
        self._pe = PointEvaluator(self.mesh)
        self._grad = None

    @classmethod
    def for_kind(cls, params: AnnulusParameters, kind: str, **kwargs) -> "LundbergSolver":
        """Solver for one of Lundberg's fundamental solutions: "1i", "1o", "4i" or "4o"."""
        if kind not in _KINDS:
            raise ValueError(f"kind must be one of {list(_KINDS)}")
        return cls(params, **_KINDS[kind], **kwargs)

    # ----------------------------------------------------------------- solve
    def solve(self) -> fem.Function:
        if self.uh is not None:
            return self.uh
        p, mesh = self.params, self.mesh
        rs = p.r_star
        V = fem.functionspace(mesh, ("Lagrange", self.degree))
        u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
        r = ufl.SpatialCoordinate(mesh)[0]
        w = p.N * r * (1.0 - r**2 + p.B * ufl.ln(r))
        meta = {"quadrature_degree": self.quad_degree}
        dx = ufl.Measure("dx", domain=mesh, metadata=meta)

        fdim = mesh.topology.dim - 1
        mesh.topology.create_connectivity(fdim, mesh.topology.dim)
        ft, tags = self.amesh.facet_tags, self.amesh.tags
        ds = ufl.Measure("ds", domain=mesh, subdomain_data=ft, metadata=meta)

        a = (w * u.dx(1) * v + r * u.dx(0) * v.dx(0)) * dx
        c = p.axial_coefficient
        if c != 0.0:
            a += c * r * u.dx(1) * v.dx(1) * dx
        L = fem.Constant(mesh, PETSc.ScalarType(0.0)) * v * dx
        # flux walls: int r (d theta/dn) v ds with d theta/dn = Phi / (2 (1 - r*)) (outward normal derivative)
        for tag, phi in (("InnerWall", self.inner_flux), ("OuterWall", self.outer_flux)):
            if phi is not None:
                L += r * fem.Constant(mesh, PETSc.ScalarType(phi / (2.0 * (1.0 - rs)))) * v * ds(tags[tag])

        def bc(tag, value):
            dofs = fem.locate_dofs_topological(V, fdim, ft.find(tags[tag]))
            return fem.dirichletbc(PETSc.ScalarType(value), dofs, V)

        # order matters: the wall conditions come last so that they win at the inlet corners
        bcs = [bc("Inlet", 0.0)]
        if p.x_min < 0 and p.upstream_wall == "cold":
            bcs += [bc("UpInnerWall", 0.0), bc("UpOuterWall", 0.0)]
        elif p.x_min < 0 and p.upstream_wall != "adiabatic":
            raise ValueError("upstream_wall must be 'adiabatic' or 'cold'")
        if self.inner_flux is None:
            bcs.append(bc("InnerWall", self.theta_inner))
        if self.outer_flux is None:
            bcs.append(bc("OuterWall", self.theta_outer))
        problem = make_linear_problem(a, L, bcs, prefix="lundberg_",
                                      options={"ksp_type": "preonly", "pc_type": "lu"})
        self.uh = solve_linear_problem(problem)
        self.uh.name = "theta"
        self._V = V
        return self.uh

    # --------------------------------------------------------- post-processing
    def _gradient_function(self) -> fem.Function:
        """d(theta)/d(rbar) interpolated into discontinuous Q(degree) space.

        On the axis-aligned rectangular cells of this mesh d(theta)/d(rbar) of a Q_k function lies in Q_k,
        so the interpolation is exact cell by cell and the value at a wall is the one-sided derivative.
        """
        if self._grad is None:
            uh = self.solve()
            W = fem.functionspace(self.mesh, ("DG", self.degree))
            g = fem.Function(W)
            g.interpolate(fem.Expression(uh.dx(0), interpolation_points(W.element)))
            self._grad = g
        return self._grad

    def _line_quadrature(self, ngauss: int = 4):
        """Composite Gauss-Legendre points and weights (without w) across the gap, one panel per radial cell."""
        rb = self.amesh.r_breaks
        xg, wg = np.polynomial.legendre.leggauss(ngauss)
        a, b = rb[:-1], rb[1:]
        r = (0.5 * (b - a))[:, None] * xg[None, :] + (0.5 * (a + b))[:, None]
        wt = (0.5 * (b - a))[:, None] * wg[None, :]
        return r.ravel(), wt.ravel()

    def evaluate(self, xbar) -> dict:
        """theta_m, wall temperatures, wall fluxes Phi and Nusselt numbers at xbar (same keys as the other solvers).

        For a flux wall the imposed Phi is returned and the wall temperature comes from the solution;
        for a temperature wall the wall temperature is the imposed one and Phi is the computed wall gradient.
        """
        xbar = np.atleast_1d(np.asarray(xbar, dtype=float))
        x_lo = self.params.x_min
        if np.any(xbar < x_lo - 1e-12) or np.any(xbar > self.params.x_max * (1 + 1e-12)):
            raise ValueError(f"xbar must lie in [{x_lo}, {self.params.x_max}]")
        uh = self.solve()
        g = self._gradient_function()
        p, rs = self.params, self.params.r_star

        rq, wq = self._line_quadrature()
        wr = p.weight(rq) * wq
        norm = wr.sum()

        n = len(rq)
        theta_m = np.empty(len(xbar))
        th_i = np.empty(len(xbar))
        th_o = np.empty(len(xbar))
        dth_i = np.empty(len(xbar))
        dth_o = np.empty(len(xbar))
        for k, xb in enumerate(xbar):
            pts = np.zeros((n, 3))
            pts[:, 0], pts[:, 1] = rq, xb
            theta_m[k] = wr @ self._pe.eval(uh, pts) / norm
            wall = np.array([[rs, xb, 0.0], [1.0, xb, 0.0]])
            th_i[k], th_o[k] = self._pe.eval(uh, wall)
            dth_i[k], dth_o[k] = self._pe.eval(g, wall)

        if self.theta_inner is not None:
            th_i[:] = self.theta_inner
        if self.theta_outer is not None:
            th_o[:] = self.theta_outer
        Phi_i = -2.0 * (1.0 - rs) * dth_i
        Phi_o = 2.0 * (1.0 - rs) * dth_o
        if self.inner_flux is not None:
            Phi_i[:] = self.inner_flux
        if self.outer_flux is not None:
            Phi_o[:] = self.outer_flux
        with np.errstate(divide="ignore", invalid="ignore"):
            Nu_i = Phi_i / (th_i - theta_m)
            Nu_o = Phi_o / (th_o - theta_m)
        return dict(xbar=xbar, theta_m=theta_m, theta_i=th_i, theta_o=th_o,
                    Phi_i=Phi_i, Phi_o=Phi_o, Nu_i=Nu_i, Nu_o=Nu_o,
                    Phi_i_computed=-2.0 * (1.0 - rs) * dth_i, Phi_o_computed=2.0 * (1.0 - rs) * dth_o)
