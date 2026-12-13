"""Developing laminar flow and heat transfer in an annulus (Phase 2).

Solves the steady, axisymmetric, constant-property Navier-Stokes equations with a
uniform (flat) inlet profile, followed by the simultaneously developing temperature
field driven by the computed velocity (Heaton, Reynolds & Kays 1964 problem).

Coordinates and scalings
------------------------
    x[0] = rbar = r / r_o                 in [r*, 1]
    x[1] = zbar = z / r_o                 in [0, zbar_max]

Velocity is scaled with the mean velocity U_m and pressure with mu U_m / r_o:

    Re (u . grad) u = -grad p + (1/rbar) d/drbar (rbar du_r/drbar) + d2u/dzbar2
    (1/rbar) d(rbar u_r)/drbar + du_z/dzbar = 0

with the axisymmetric hoop strain 2 u_r / r included in the viscous term.  Note that
the hydrodynamic development is universal in Z = (z/D_h)/Re only in the boundary-layer
approximation; here the FULL elliptic NS is solved at the requested Re on a domain
zbar_max = 2 (1 - r*) Re Z_max, so axial momentum diffusion is present but confined to
a small region near the inlet when Re is moderate/large (the Heaton regime).

Thermal stage (constant properties, no viscous dissipation, inlet theta = 0), solved
with the computed u_z(rbar, zbar):

    ( rbar u_z Re Pr / (2 (1 - r*)) ) d(theta)/dzbar = d/drbar ( rbar d(theta)/drbar )

which is exactly Lundberg's equation with the weight w = rbar ubar/(4(1-r*)^2) in the
fully developed limit (substitute xbar = zbar / (2 (1-r*) Re Pr)).  Boundary conditions
of the second kind: reduced wall flux Phi = 1 at the heated wall (Heaton eq. 40 uses
Nu = Phi/(theta_w - theta_m) with Phi = 1), adiabatic other wall, theta = 0 at the inlet,
natural outflow.  Both the "2i" (inner wall heated) and "2o" (outer wall heated) cases
are supported.

Discretisation: P2-P1 Taylor-Hood for the flow (monolithic SNES Newton solve, LU), P2
Lagrange for the temperature.  Serial only (the mesh is built on COMM_SELF), following
the Phase 1 conventions (``AnnulusMeshBuilder`` provides the tags Inlet / InnerWall /
OuterWall / Outlet).
"""
from __future__ import annotations

import numpy as np
import ufl
from dolfinx import fem
from dolfinx.fem.petsc import NonlinearProblem
from petsc4py import PETSc

from annular_cvd.dolfinx_compat import PointEvaluator, interpolation_points, make_linear_problem, solve_linear_problem
from annular_cvd.mesh_builder import AnnulusMesh, AnnulusMeshBuilder
from annular_cvd.parameters import AnnulusParameters

_KINDS = {"2i": "InnerWall", "2o": "OuterWall"}


class DevelopingFlowSolver:
    """Simultaneously developing velocity and temperature in an annulus.

    Parameters
    ----------
    r_star   : radius ratio r_i / r_o
    Re       : Reynolds number based on D_h and U_m (hydrodynamics; the thermal
               entrance depends on Re only through xbar = (z/D_h)/(Re Pr))
    Pr       : Prandtl number
    Z_max    : hydrodynamic development length required, in Z = (z/D_h)/Re
    xbar_max : thermal development length required, in xbar = (z/D_h)/(Re Pr)
               (the mesh spans zbar = 2 (1 - r*) Re max(Z_max, Pr xbar_max))
    n_r, n_x : radial / axial cells of the structured mesh
    first_cell_x : size of the first axial cell at the inlet (geometric grading away
               from the inlet, as in Phase 1)
    """

    def __init__(self, r_star: float, Re: float, Pr: float,
                 Z_max: float = 0.1, xbar_max: float = 0.3,
                 n_r: int = 48, n_x: int = 240, first_cell_x: float = 1e-4,
                 bump_r: float = 0.15, amesh: AnnulusMesh | None = None):
        self.r_star = float(r_star)
        self.Re = float(Re)
        self.Pr = float(Pr)
        self.Z_max = float(Z_max)
        self.xbar_max = float(xbar_max)
        # zbar extent covering both the hydrodynamic and the thermal entrance
        zbar_max = 2.0 * (1.0 - self.r_star) * self.Re * max(Z_max, Pr * xbar_max)
        self.zbar_max = zbar_max
        # AnnulusParameters is only used for geometry/mesh controls and the
        # fully-developed reference profile; Pe enters nothing here.
        self.params = AnnulusParameters(r_star=r_star, Re=Re, Pr=1.0,
                                        x_max=zbar_max, n_r=n_r, n_x=n_x,
                                        first_cell_x=first_cell_x, bump_r=bump_r)
        self.amesh = amesh if amesh is not None else AnnulusMeshBuilder(self.params).build()
        self.mesh = self.amesh.mesh
        self.u_mixed: fem.Function | None = None   # mixed P2-P1 flow solution
        self.th: fem.Function | None = None        # temperature of the last thermal solve
        self._pe = PointEvaluator(self.mesh)
        self._grad = None                          # du_z/drbar in a DG space
        self._uz = None                            # axial velocity as a scalar P2 function
        self._W = None
        self._Vt = None
        self._th_kind = None
        self._phi = 1.0

    # ------------------------------------------------------------------ mesh helpers
    def _measures(self, quad_degree: int = 8):
        mesh = self.mesh
        meta = {"quadrature_degree": quad_degree}
        dx = ufl.Measure("dx", domain=mesh, metadata=meta)
        fdim = mesh.topology.dim - 1
        mesh.topology.create_connectivity(fdim, mesh.topology.dim)
        ds = ufl.Measure("ds", domain=mesh, subdomain_data=self.amesh.facet_tags, metadata=meta)
        return dx, ds, self.amesh.tags

    # ------------------------------------------------------------------- flow solve
    def solve_flow(self, verbose: bool = False) -> fem.Function:
        """Monolithic P2-P1 Newton (SNES) solution of the developing-flow problem."""
        if self.u_mixed is not None:
            return self.u_mixed
        import basix.ufl
        Re, mesh = self.Re, self.mesh
        P2 = basix.ufl.element("Lagrange", mesh.basix_cell(), 2, shape=(2,))
        P1 = basix.ufl.element("Lagrange", mesh.basix_cell(), 1)
        W = fem.functionspace(mesh, basix.ufl.mixed_element([P2, P1]))

        w = fem.Function(W)                      # initial guess: plug flow, p = 0
        w.sub(0).interpolate(lambda x: np.vstack([np.zeros(x.shape[1]), np.ones(x.shape[1])]))
        w.x.scatter_forward()

        u, p = ufl.split(w)
        u_r, u_z = u[0], u[1]
        v, q = ufl.TestFunctions(W)
        v_r, v_z = v[0], v[1]
        r, z = ufl.SpatialCoordinate(mesh)
        dx, ds, tags = self._measures(quad_degree=12)

        # strain-based viscous term including the axisymmetric hoop contribution
        def D_u():
            return (ufl.grad(u_r)[0], ufl.grad(u_z)[1], 0.5 * (ufl.grad(u_r)[1] + ufl.grad(u_z)[0]), u_r / r)

        def D_v():
            return (ufl.grad(v_r)[0], ufl.grad(v_z)[1], 0.5 * (ufl.grad(v_r)[1] + ufl.grad(v_z)[0]), v_r / r)

        visc = sum(2.0 * a * b for a, b in zip(D_u(), D_v()))
        conv = (u_r * u_r.dx(0) + u_z * u_r.dx(1)) * v_r + (u_r * u_z.dx(0) + u_z * u_z.dx(1)) * v_z
        div_u = (u_r.dx(0) + u_r / r + u_z.dx(1))
        div_v = (v_r.dx(0) + v_r / r + v_z.dx(1))
        F = (Re * conv * r + visc * r - p * div_v * r - q * div_u * r) * dx

        fdim = mesh.topology.dim - 1
        V0, _ = W.sub(0).collapse()

        def vec_bc(tag, values):
            dofs = fem.locate_dofs_topological((W.sub(0), V0), fdim, self.amesh.facet_tags.find(tags[tag]))
            g = fem.Function(V0)
            g.interpolate(lambda x: np.vstack([np.full(x.shape[1], values[0]),
                                               np.full(x.shape[1], values[1])]))
            return fem.dirichletbc(g, dofs, W.sub(0))

        bcs = [vec_bc("Inlet", (0.0, 1.0)),
               vec_bc("InnerWall", (0.0, 0.0)),
               vec_bc("OuterWall", (0.0, 0.0))]

        # pressure gauge: p = 0 at all outlet P1 dofs (the outlet is a natural
        # outflow, so pinning the pressure datum there does not change the field)
        Vp = W.sub(1)
        Vp_c, _ = Vp.collapse()
        pairs = fem.locate_dofs_topological((Vp, Vp_c), fdim, self.amesh.facet_tags.find(tags["Outlet"]))
        if len(pairs) == 0:
            raise RuntimeError("failed to locate the outlet pressure dofs")
        bcs.append(fem.dirichletbc(fem.Function(Vp_c), pairs, Vp))

        options = {"snes_type": "newtonls",
                   "snes_linesearch_type": "bt",
                   "snes_atol": 1e-10,
                   "snes_rtol": 1e-10,
                   "snes_stol": 1e-12,
                   "snes_max_it": 60,
                   "snes_linesearch_damping": 0.8,
                   "ksp_type": "preonly",
                   "pc_type": "lu"}
        try:                                     # MUMPS if available, else superlu
            PETSc.Options()["mat_mumps_icntl_14"] = "80"
        except Exception:
            pass
        problem = NonlinearProblem(F, w, bcs=bcs, petsc_options_prefix="developing_flow_",
                                   petsc_options=options)
        sol = problem.solve()
        self.u_mixed = sol if isinstance(sol, fem.Function) else w
        self.u_mixed.x.scatter_forward()
        self.u_mixed.name = "u,p"
        self._W = W
        return self.u_mixed

    # --------------------------------------------------------------- velocity field
    def _uz_scalar(self) -> fem.Function:
        """Axial velocity u_z as a scalar P2 function (interpolated from the mixed solution)."""
        if self.u_mixed is None:
            self.solve_flow()
        if self._uz is None:
            Vz, _ = self._W.sub(0).sub(1).collapse()
            f = fem.Function(Vz)
            f.interpolate(fem.Expression(self.u_mixed[1], interpolation_points(Vz.element)))
            self._uz = f
        return self._uz

    def _ur_scalar(self) -> fem.Function:
        """Radial velocity u_r as a scalar P2 function (interpolated from the mixed solution)."""
        if self.u_mixed is None:
            self.solve_flow()
        if getattr(self, "_ur", None) is None:
            Vr, _ = self._W.sub(0).sub(0).collapse()
            f = fem.Function(Vr)
            f.interpolate(fem.Expression(self.u_mixed[0], interpolation_points(Vr.element)))
            self._ur = f
        return self._ur

    # --------------------------------------------------------------- thermal solve
    def solve_thermal(self, kind: str = "2i", phi: float = 1.0, degree: int = 2) -> fem.Function:
        """Second-kind thermal entry solution driven by the computed velocity field.

        kind : "2i" inner wall heated / "2o" outer wall heated
        phi  : reduced wall flux at the heated wall (Heaton's fundamental solution
               of the second kind uses Phi = 1)
        """
        if kind not in _KINDS:
            raise ValueError(f"kind must be one of {list(_KINDS)}")
        if self.th is not None and getattr(self, "_th_kind", None) == (kind, phi):
            return self.th
        uz = self._uz_scalar()
        p, Re, Pr, rs = self.params, self.Re, self.Pr, self.r_star
        V = fem.functionspace(self.mesh, ("Lagrange", degree))
        T, v = ufl.TrialFunction(V), ufl.TestFunction(V)
        r = ufl.SpatialCoordinate(self.mesh)[0]
        dx, ds, tags = self._measures()

        ur = self._ur_scalar()
        # Full energy equation (Heaton eq. 3) in (rbar, zbar = 2 (1-r*) Re Z) variables
        # with theta = k (T - T_in)/(q D_h): convection
        #   [r u_z RePr/(2(1-r*))] dtheta/dzbar + RePr r u_r dtheta/drbar
        # balanced by diffusion (r theta_r)_r.  The radial convection term is essential
        # in the simultaneously developing region (it recovers Heaton Table 2 at
        # small xbar; omitting it gives the thermal-entry (developed-velocity) limit).
        axial = r * uz * (Re * Pr / (2.0 * (1.0 - rs)))
        radial = Re * Pr * r * ur
        a = (axial * T.dx(1) * v + radial * T.dx(0) * v + r * T.dx(0) * v.dx(0)) * dx
        L = fem.Constant(self.mesh, PETSc.ScalarType(0.0)) * v * dx

        heated = _KINDS[kind]
        # reduced flux Phi: d(theta)/dn = Phi / (2 (1 - r*));  inward at the inner wall
        L += r * fem.Constant(self.mesh, PETSc.ScalarType(phi / (2.0 * (1.0 - rs)))) * v * ds(tags[heated])

        fdim = self.mesh.topology.dim - 1
        dofs_in = fem.locate_dofs_topological(V, fdim, self.amesh.facet_tags.find(tags["Inlet"]))
        bcs = [fem.dirichletbc(PETSc.ScalarType(0.0), dofs_in, V)]

        problem = make_linear_problem(a, L, bcs, prefix=f"developing_thermal_{kind}_",
                                      options={"ksp_type": "preonly", "pc_type": "lu"})
        self.th = solve_linear_problem(problem)
        self.th.name = "theta"
        self._th_kind = (kind, phi)
        self._Vt = V
        self._phi = float(phi)
        return self.th

    # ------------------------------------------------------------- thermal results
    def _line_quadrature(self, ngauss: int = 4):
        """Composite Gauss-Legendre points/weights across the gap (one panel per radial cell)."""
        rb = self.amesh.r_breaks
        xg, wg = np.polynomial.legendre.leggauss(ngauss)
        a, b = rb[:-1], rb[1:]
        r = (0.5 * (b - a))[:, None] * xg[None, :] + (0.5 * (a + b))[:, None]
        wt = (0.5 * (b - a))[:, None] * wg[None, :]
        return r.ravel(), wt.ravel()

    def evaluate(self, xbar, kind: str = "2i") -> dict:
        """Bulk temperature, wall temperature and Nu at the requested xbar values.

        Returns a dict with xbar, theta_m, theta_w, Phi (= imposed flux) and Nu
        (Heaton's definition Nu = Phi / (theta_w - theta_m)).
        """
        xbar = np.atleast_1d(np.asarray(xbar, dtype=float))
        th = self.solve_thermal(kind)
        rs, Re, Pr = self.r_star, self.Re, self.Pr
        uz = self._uz_scalar()
        zbars = 2.0 * (1.0 - rs) * Re * Pr * xbar
        if np.any(zbars < 0) or np.any(zbars > self.zbar_max * (1 + 1e-9)):
            raise ValueError(f"xbar must satisfy 2(1-r*)RePr*xbar <= {self.zbar_max}")

        rq, wq = self._line_quadrature()
        # bulk integrals with the ACTUAL velocity field
        pts = np.zeros((len(rq), 3))
        pts[:, 0] = rq
        out_theta_m = np.empty(len(xbar))
        out_theta_w = np.empty(len(xbar))
        wall_r = rs if kind == "2i" else 1.0
        for k, zb in enumerate(zbars):
            pts[:, 1] = zb
            uz_vals = self._pe.eval(uz, pts)
            th_vals = self._pe.eval(th, pts)
            wgt = rq * uz_vals * wq
            out_theta_m[k] = (wgt @ th_vals) / wgt.sum()
            out_theta_w[k] = self._pe.eval(th, np.array([[wall_r, zb, 0.0]]))[0]
        Phi = np.full(len(xbar), self._phi)
        with np.errstate(divide="ignore", invalid="ignore"):
            Nu = Phi / (out_theta_w - out_theta_m)
        return dict(xbar=xbar, theta_m=out_theta_m, theta_w=out_theta_w, Phi=Phi, Nu=Nu)

    # --------------------------------------------------------------- flow results
    def _duz_dr(self) -> fem.Function:
        """du_z/drbar in a discontinuous Q2 space (exact on these rectangular cells)."""
        if self._grad is None:
            if self.u_mixed is None:
                self.solve_flow()
            uz = self._uz_scalar()
            Wdg = fem.functionspace(self.mesh, ("DG", 2))
            g = fem.Function(Wdg)
            g.interpolate(fem.Expression(uz.dx(0), interpolation_points(Wdg.element)))
            self._grad = g
        return self._grad

    def evaluate_flow(self, Z) -> dict:
        """Hydrodynamic development: u_max/U_m, wall shear gradients and f Re at the
        requested Z = (z/D_h)/Re stations (zbar = 2 (1 - r*) Re Z)."""
        Z = np.atleast_1d(np.asarray(Z, dtype=float))
        zbars = 2.0 * (1.0 - self.r_star) * self.Re * Z
        if np.any(zbars > self.zbar_max * (1 + 1e-9)):
            raise ValueError(f"Z must satisfy 2(1-r*)Re Z <= {self.zbar_max}")
        if self.u_mixed is None:
            self.solve_flow()
        uz = self._uz_scalar()
        g = self._duz_dr()
        rs = self.r_star
        rq, wq = self._line_quadrature()
        pts = np.zeros((len(rq), 3))
        pts[:, 0] = rq
        umax = np.empty(len(Z))
        du_i = np.empty(len(Z))
        du_o = np.empty(len(Z))
        for k, zb in enumerate(zbars):
            pts[:, 1] = zb
            uz_vals = self._pe.eval(uz, pts)
            umax[k] = uz_vals.max()
            walls = np.array([[rs, zb, 0.0], [1.0, zb, 0.0]])
            du_i[k], du_o[k] = self._pe.eval(g, walls)
        # f_x Re per wall based on D_h:  f Re = 4 (1 - r*) |du_z/drbar| at the wall
        fRe_i = 4.0 * (1.0 - rs) * np.abs(du_i)
        fRe_o = 4.0 * (1.0 - rs) * np.abs(du_o)
        return dict(Z=Z, zbar=zbars, u_max=umax, du_dr_inner=du_i, du_dr_outer=du_o,
                    fRe_inner=fRe_i, fRe_outer=fRe_o)


