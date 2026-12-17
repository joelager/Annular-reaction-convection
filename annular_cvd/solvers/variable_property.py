"""Variable-property low-Mach gas flow in an annulus (Phase 3).

Extends the Phase 2 developing-flow solver to temperature-dependent gas
properties (Shumway & McEligot 1971 problem).  The equations are solved in
DIMENSIONAL form (SI) on the physical geometry; the comparison quantities
(theta, x+, Nu, f Re) are formed in post-processing, exactly as in the legacy
VBA code, which avoids re-deriving the low-Mach scalings for each property law.

Governing equations (steady, axisymmetric, laminar, low-Mach, no buoyancy):

    div(rho(T) u) = 0
    rho(T) (u.grad) u = -grad p + div[ mu(T) (grad u + grad u^T) ]
        - (2/3) div[ mu(T) div(u) I ]  ... replaced by the incompressible-strain
        form used here: since div(rho u) = 0 but div u =/= 0, the bulk term is
        retained via the low-Mach approximation div u = -(u/T).grad T ... in
        practice for heated-gas annulus flows (Ma << 1) the standard
        "anelastic-lite" closure div u = u . grad(ln rho) is applied through the
        continuity equation, and the momentum equation uses div(mu (grad u +
        grad u^T)) with the bulk-viscosity term dropped (Stokes hypothesis),
        which is the form Shumway's boundary-layer equations reduce to.
    rho(T) cp(T) u.grad T = div( k(T) grad T )   (no dissipation)

Boundary conditions (Solution 1,I of Shumway & McEligot, the case of TABLE I
and of the legacy VBA comparison):
    inlet     : uniform velocity profile, T = T_e
    inner wall: no slip, T = T_w (hot rod)
    outer wall: no slip, T = T_e (cold jacket)
    outlet    : natural outflow

Discretisation: monolithic P2-P1-P2 (u, p, T) Taylor-Hood, PETSc SNES Newton
with continuation in the wall temperature (the constant-property Phase 2-type
solution at T_w = T_e is the initial guess; the wall temperature is then
ramped to the requested value in a few steps).

All dolfinx-version-specific calls go through ``dolfinx_compat``.
"""
from __future__ import annotations

import numpy as np
import ufl
from dolfinx import fem
from dolfinx.fem.petsc import NonlinearProblem
from petsc4py import PETSc

from annular_cvd.dolfinx_compat import (
    PointEvaluator,
    interpolation_points,
)
from annular_cvd.mesh_builder import AnnulusMesh, AnnulusMeshBuilder
from annular_cvd.parameters import AnnulusParameters
from annular_cvd.properties import AirProperties


class VariablePropertySolver:
    """Monolithic (u, p, T) variable-property annulus solver.

    Parameters
    ----------
    r_i, r_o  : inner / outer radius [m]
    L         : axial length [m]
    u_in      : uniform inlet velocity [m/s]
    T_in      : inlet (and cold outer wall) temperature [K]
    T_wall    : hot inner-wall temperature [K]; the solve continues in steps
                from T_in to this value
    P0        : pressure [Pa] (ideal-gas density)
    props     : property set (AirProperties by default; H2Properties works too)
    n_r, n_x, first_cell_x, bump_r : mesh controls (as in Phase 1/2)
    n_cont    : number of continuation steps in the wall temperature
    """

    def __init__(self, r_i: float, r_o: float, L: float,
                 u_in: float, T_in: float, T_wall: float,
                 P0: float = 101325.0,
                 props: AirProperties | None = None,
                 n_r: int = 48, n_x: int = 240,
                 first_cell_x: float = 1e-4, bump_r: float = 0.15,
                 n_cont: int = 4, amesh: AnnulusMesh | None = None,
                 inlet_profile: str = "uniform"):
        if not 0 < r_i < r_o:
            raise ValueError("need 0 < r_i < r_o")
        self.r_i, self.r_o, self.L = float(r_i), float(r_o), float(L)
        self.u_in = float(u_in)
        self.T_in = float(T_in)
        self.T_wall = float(T_wall)
        self.props = props or AirProperties(P0=P0, T_ref=T_in)
        self.P0 = float(P0)
        self.n_cont = int(n_cont)
        if inlet_profile not in ("uniform", "lamb"):
            raise ValueError("inlet_profile must be 'uniform' or 'lamb'")
        self.inlet_profile = inlet_profile
        # geometry / mesh (dimensional; AnnulusParameters wants r* etc.)
        r_star = r_i / r_o
        # Reynolds number estimate at inlet conditions (informational)
        rho_e = self.props.rho(T_in)
        mu_e = self.props.mu(T_in)
        D_h = 2.0 * (r_o - r_i)
        self.Re_in = rho_e * u_in * D_h / mu_e
        # The mesh builder works in the nondimensional coordinates
        # rbar = r / r_o, zbar = z / r_o (as in Phases 1-2); the axial extent
        # in those units is L / r_o.
        self.params = AnnulusParameters(
            r_star=r_star, Re=max(self.Re_in, 1.0), Pr=1.0, x_max=L / r_o,
            n_r=n_r, n_x=n_x, first_cell_x=first_cell_x, bump_r=bump_r)
        self.amesh = amesh if amesh is not None else AnnulusMeshBuilder(self.params).build()
        self.mesh = self.amesh.mesh
        self.solution: fem.Function | None = None  # mixed (u, p, T)
        self._W = None
        self._pe = PointEvaluator(self.mesh)
        self._uz = self._ur = self._T = None

    # ------------------------------------------------------------------ measures
    def _measures(self, quad_degree: int = 10):
        mesh = self.mesh
        meta = {"quadrature_degree": quad_degree}
        dx = ufl.Measure("dx", domain=mesh, metadata=meta)
        fdim = mesh.topology.dim - 1
        mesh.topology.create_connectivity(fdim, mesh.topology.dim)
        ds = ufl.Measure("ds", domain=mesh, subdomain_data=self.amesh.facet_tags,
                         metadata=meta)
        return dx, ds, self.amesh.tags

    # ------------------------------------------------------------------- solve
    def solve(self, verbose: bool = False) -> fem.Function:
        """Continuation solve from the constant-temperature state to T_wall."""
        if self.solution is not None:
            return self.solution
        import basix.ufl
        mesh = self.mesh
        P2v = basix.ufl.element("Lagrange", mesh.basix_cell(), 2, shape=(2,))
        P1 = basix.ufl.element("Lagrange", mesh.basix_cell(), 1)
        P2s = basix.ufl.element("Lagrange", mesh.basix_cell(), 2)
        W = fem.functionspace(mesh, basix.ufl.mixed_element([P2v, P1, P2s]))
        self._W = W

        w = fem.Function(W)
        # initial guess: inlet velocity profile, p = 0, T = T_in everywhere
        if self.inlet_profile == "lamb":
            rs = self.r_i / self.r_o

            def lamb(x):
                rb = np.clip(x[0], rs, 1.0)
                # exact annulus Lamb profile, mean = u_in:
                # u = 2 um [(1 - s^2 - 2 rm^2 ln(1/s)) / (1 + rs^2 - 2 rm^2)]
                # with rm^2 = (1 - rs^2)/(2 ln(1/rs)); um = u_in/(1+rs^2-2rm^2)...
                # standard form (Lundberg): u/(2 um) = (1 - s^2 - 2 rm^2 ln(1/s))/D
                rm2 = (1.0 - rs**2) / (2.0 * np.log(1.0 / rs))
                D = 1.0 + rs**2 - 2.0 * rm2
                prof = (1.0 - rb**2 - 2.0 * rm2 * np.log(1.0 / rb)) / D
                # mean of 2 um * prof over the gap is u_in  =>  um = u_in/2? No:
                # <u> = um * <2 prof> and <2 prof> = 1 for the Lamb annulus
                # profile normalised this way, so um = u_in.
                return np.vstack([np.zeros(x.shape[1]), 2.0 * self.u_in * prof])
        else:
            def lamb(x):
                return np.vstack([np.zeros(x.shape[1]), np.full(x.shape[1], self.u_in)])
        w.sub(0).interpolate(lamb)
        w.sub(2).interpolate(lambda x: np.full(x.shape[1], self.T_in))
        w.x.scatter_forward()

        T_wall_target = self.T_wall
        props = self.props
        rho_ref = props.rho(self.T_in)
        mu_ref = props.mu(self.T_in)
        k_ref = props.k(self.T_in)
        cp_ref = props.cp(self.T_in)

        # Continuation: ramp the wall BC value; each step re-uses the previous
        # solution as the initial guess (warm start within the same Function).
        Twalls = np.linspace(self.T_in, T_wall_target, max(self.n_cont, 2) + 1)[1:]

        fdim = mesh.topology.dim - 1
        V0, _ = W.sub(0).collapse()
        V2, _ = W.sub(2).collapse()

        def vec_bc(tag, values):
            dofs = fem.locate_dofs_topological((W.sub(0), V0), fdim,
                                               self.amesh.facet_tags.find(self.amesh.tags[tag]))
            g = fem.Function(V0)
            g.interpolate(lambda x: np.vstack([np.full(x.shape[1], values[0]),
                                               np.full(x.shape[1], values[1])]))
            return fem.dirichletbc(g, dofs, W.sub(0))

        def scalar_bc(tag, value, sub, sub_c):
            dofs = fem.locate_dofs_topological((sub, sub_c), fdim,
                                               self.amesh.facet_tags.find(self.amesh.tags[tag]))
            g = fem.Function(sub_c)
            g.interpolate(lambda x: np.full(x.shape[1], value))
            return fem.dirichletbc(g, dofs, sub)

        # pressure gauge on the outlet
        Vp = W.sub(1)
        Vp_c, _ = Vp.collapse()
        p_dofs = fem.locate_dofs_topological((Vp, Vp_c), fdim,
                                             self.amesh.facet_tags.find(self.amesh.tags["Outlet"]))
        if len(p_dofs) == 0:
            raise RuntimeError("failed to locate the outlet pressure dofs")

        for step, Tw in enumerate(Twalls, start=1):
            u, p, T = ufl.split(w)
            u_r, u_z = u[0], u[1]
            v, q, s = ufl.TestFunctions(W)
            v_r, v_z = v[0], v[1]
            r, z = ufl.SpatialCoordinate(mesh)
            dx, ds, tags = self._measures()

            # variable properties (UFL, evaluated at T)
            rho = props.rho_ufl(T)
            mu = props.mu_ufl(T)
            kk = props.k_ufl(T)
            cp = props.cp_ufl(T)

            # --- continuity: div(rho u) = 0
            cont = (rho * u_r).dx(0) + rho * u_r / r + (rho * u_z).dx(1)

            # --- momentum (Stokes hypothesis, variable mu)
            def stress_u():
                # 2 mu (D : D) - div-form expanded; axisymmetric viscous operator
                return (mu * (2.0 * u_r.dx(0) ** 2
                              + u_z.dx(1) ** 2
                              + 2.0 * (0.5 * (u_r.dx(1) + u_z.dx(0))) ** 2
                              + 2.0 * (u_r / r) ** 2))

            sig_r = 2.0 * mu * u_r.dx(0)
            sig_z = mu * (u_r.dx(1) + u_z.dx(0))
            sig_rr_extra = 2.0 * mu * u_r / r

            def stress_v():
                return (2.0 * v_r.dx(0), v_z.dx(1),
                        (v_r.dx(1) + v_z.dx(0)), 2.0 * v_r / r)

            def strain_u():
                return (u_r.dx(0), u_z.dx(1),
                        0.5 * (u_r.dx(1) + u_z.dx(0)), u_r / r)

            visc = sum(2.0 * a * b for a, b in zip(strain_u(), stress_v())) * mu
            # Same coordinate scaling as the energy equation: the physical
            # convective term rho (u.grad_x) u becomes rho r_o (u.grad_xbar) u
            # after multiplying the momentum equation by r_o**2 (viscous term
            # unchanged, pressure gradient rescaled -- p is a gauge unknown).
            conv = rho * self.r_o * ((u_r * u_r.dx(0) + u_z * u_r.dx(1)) * v_r
                                     + (u_r * u_z.dx(0) + u_z * u_z.dx(1)) * v_z)

            F_mom = (conv * r + visc * r - p * (v_r.dx(0) + v_r / r + v_z.dx(1)) * r) * dx

            # --- energy
            # NOTE on scaling: the mesh coordinates are rbar = r/r_o, zbar = z/r_o,
            # so UFL derivatives are w.r.t. rbar/zbar.  The physical equation
            #   rho cp u.grad_x T = div_x(k grad_x T)
            # with x = r_o * xbar becomes (after multiplying by r_o**2)
            #   rho cp (r_o u).grad_xbar T = div_xbar(k grad_xbar T).
            # The advection coefficient therefore carries a factor r_o; without
            # it conduction dominates by 1/r_o (~100x for r_o = 10 mm).
            energy = (rho * cp * self.r_o * (u_r * T.dx(0) + u_z * T.dx(1)) * s * r
                      + kk * r * (T.dx(0) * s.dx(0) + T.dx(1) * s.dx(1))) * dx

            F = F_mom + cont * q * r * dx + energy

            # inlet BC: uniform plug or the analytical Lamb profile
            # analytical profile, imposed via interpolation of the same formula
            if self.inlet_profile == "uniform":
                bc_in = vec_bc("Inlet", (0.0, self.u_in))
            else:
                rs = self.r_i / self.r_o
                rm2 = (1.0 - rs**2) / (2.0 * np.log(1.0 / rs))
                D = 1.0 + rs**2 - 2.0 * rm2

                def profile(x):
                    rb = np.clip(x[0], rs, 1.0)
                    prof = (1.0 - rb**2 - 2.0 * rm2 * np.log(1.0 / rb)) / D
                    return np.vstack([np.zeros(x.shape[1]),
                                      2.0 * self.u_in * prof])

                dofs_in = fem.locate_dofs_topological(
                    (W.sub(0), V0), fdim,
                    self.amesh.facet_tags.find(self.amesh.tags["Inlet"]))
                g_in = fem.Function(V0)
                g_in.interpolate(profile)
                bc_in = fem.dirichletbc(g_in, dofs_in, W.sub(0))
            bcs = [bc_in,
                   vec_bc("InnerWall", (0.0, 0.0)),
                   vec_bc("OuterWall", (0.0, 0.0)),
                   scalar_bc("Inlet", self.T_in, W.sub(2), V2),
                   scalar_bc("InnerWall", Tw, W.sub(2), V2),
                   scalar_bc("OuterWall", self.T_in, W.sub(2), V2),
                   fem.dirichletbc(fem.Function(Vp_c), p_dofs, Vp)]

            options = {"snes_type": "newtonls",
                       "snes_linesearch_type": "bt",
                       "snes_atol": 1e-8,
                       "snes_rtol": 1e-8,
                       "snes_stol": 1e-10,
                       "snes_max_it": 80,
                       "snes_linesearch_damping": 0.7,
                       "ksp_type": "preonly",
                       "pc_type": "lu"}
            try:
                PETSc.Options()["mat_mumps_icntl_14"] = "80"
            except Exception:
                pass
            problem = NonlinearProblem(F, w, bcs=bcs,
                                       petsc_options_prefix=f"vp_flow_step{step}_",
                                       petsc_options=options)
            sol = problem.solve()
            w = sol if isinstance(sol, fem.Function) else w
            w.x.scatter_forward()
            if verbose:
                print(f"  continuation {step}/{len(Twalls)}: T_wall = {Tw:.1f} K done")

        self.solution = w
        self.solution.name = "u,p,T"
        return self.solution

    # ------------------------------------------------------------- field access
    def _scalars(self):
        if self.solution is None:
            self.solve()
        if self._uz is None:
            u_sub = self.solution.sub(0)   # velocity (P2 vector)
            T_sub = self.solution.sub(2)   # temperature (P2 scalar)
            Vz, _ = self._W.sub(0).sub(1).collapse()
            f = fem.Function(Vz)
            f.interpolate(fem.Expression(u_sub[1], interpolation_points(Vz.element)))
            self._uz = f
            Vr, _ = self._W.sub(0).sub(0).collapse()
            g = fem.Function(Vr)
            g.interpolate(fem.Expression(u_sub[0], interpolation_points(Vr.element)))
            self._ur = g
            VT, _ = self._W.sub(2).collapse()
            h = fem.Function(VT)
            h.interpolate(fem.Expression(T_sub, interpolation_points(VT.element)))
            self._T = h
        return self._uz, self._ur, self._T

    def _line_quadrature(self, ngauss: int = 4):
        rb = self.amesh.r_breaks
        xg, wg = np.polynomial.legendre.leggauss(ngauss)
        a, b = rb[:-1], rb[1:]
        r = (0.5 * (b - a))[:, None] * xg[None, :] + (0.5 * (a + b))[:, None]
        wt = (0.5 * (b - a))[:, None] * wg[None, :]
        return r.ravel(), wt.ravel()

    # -------------------------------------------------------------- post-processing
    def bulk(self, z: float) -> dict:
        """Bulk temperature, mixed-mean velocity and wall temperatures at axial
        station z [m] (Shumway's theta quantities are formed from these)."""
        uz, ur, T = self._scalars()
        rq, wq = self._line_quadrature()
        # mesh coordinates: rbar = r/r_o, zbar = z/r_o
        pts = np.zeros((len(rq), 3))
        pts[:, 0] = rq  # r_breaks are already rbar in [r*, 1]
        pts[:, 1] = z / self.r_o
        uz_vals = self._pe.eval(uz, pts)
        T_vals = self._pe.eval(T, pts)
        r_phys = rq * self.r_o
        w_rho = r_phys * uz_vals * wq
        T_m = (w_rho @ T_vals) / w_rho.sum()
        zb = z / self.r_o
        Tw_i = self._pe.eval(T, np.array([[self.r_i / self.r_o, zb, 0.0]]))[0]
        Tw_o = self._pe.eval(T, np.array([[1.0, zb, 0.0]]))[0]
        u_mean = w_rho.sum() / ((rq * wq).sum() * self.r_o) if False else \
            (rq * uz_vals * wq).sum() / (rq * wq).sum()
        return dict(T_m=T_m, Tw_inner=Tw_i, Tw_outer=Tw_o, u_mean=u_mean)

    def theta_shumway(self, z: float, T_e: float | None = None) -> dict:
        """Shumway TABLE I quantities at axial station z [m].

        theta_i = (T_wi - T_e)/(T_m - T_e) * (theta_m ... ) -- following the
        TABLE I layout, theta_i and theta_m are the wall and bulk temperature
        excesses (T - T_e) made dimensionless with the inlet scale; the
        dimensionless wall-to-bulk ratio Nu_i follows Shumway's definition
        Nu_i = 2 (r_o - r_i)/ (T_wi - T_m) * dT/dr|_i ... for the paper's
        Nu the normalisation is q D_h / (k (T_w - T_m)); we return the
        dimensional pieces so any of the paper's normalisations can be formed:
        returns T_e-relative wall/bulk excesses normalised by (T_wi - T_e).
        """
        b = self.bulk(z)
        Te = self.T_in if T_e is None else float(T_e)
        dT = b["Tw_inner"] - Te
        return dict(x=z, theta_i=1.0,
                    theta_m=(b["T_m"] - Te) / dT,
                    Tw_i=b["Tw_inner"], Tw_o=b["Tw_outer"], T_m=b["T_m"])
