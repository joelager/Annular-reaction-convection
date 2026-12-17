"""Parabolic (v_r = 0) finite-difference developing-flow solver — scipy
replication of the legacy LBNL-56760 / VBA marching solver.

This reproduces the solid black "FD calculation, v_r = 0" curve of Fig. A3 of
LBNL-56760 (development of u_max/U_m in an annulus, r* = 0.1, flat inlet).

Physics (exactly as in the report's Appendix, eqs. (A1)-(A2) with v_r = 0,
and in the legacy VBA modules ``v_equation.bas`` / ``Construct.bas``):

    rho v dv/dz = mu (1/r) d/dr(r dv/dr) - dp/dz

with the radial velocity neglected.  Because v_r = 0 the scheme cannot
conserve momentum; the report determines dp/dz at each z step by Newton's
method so that the mass flow stays constant ("This was more exact than the
methodology used by Hashimoto et al.").  We do the same, but exactly (the
pressure-gradient term enters the linear system linearly, so the scalar
dp/dz is eliminated with the mass-flow constraint instead of iterated).

Nondimensional form
-------------------
With rbar = r/r_o, U = v/U_m, Z = (z/D_h)/Re (the abscissa of Fig. A3):

    U dU/dZ = (4 (1 - r*)^2 / Re) (1/rbar) d/drbar(rbar dU/drbar) - dP/dZ,

where P = p/(rho U_m^2) and Re is based on D_h.  The legacy code lags the
convective coefficient (f = rho v evaluated at the previous step, "implicit
FD" of the handwritten notes in ``Sources/old sources``), giving at each
marching step a *linear* tridiagonal system

    (U^k_i / dZ) (U^{k+1}_i - U^k_i)
        = (4 (1 - r*)^2 / Re) L_i[U^{k+1}] + G,        G = -dP/dZ

with Dirichlet U = 0 at both walls (``A(0,0) = -1`` in ``Construct.bas``)
and G fixed by the constant-mass-flow constraint

    2/(1 - r*^2) * integral_{r*}^{1} rbar U^{k+1} drbar = 1.

The FD stencil matches ``Construct.bas`` v_matrix row-by-row (a = mu,
b = mu/r, c = 0, d = -dp/dz, f = rho v, all properties constant here).

Reference values reproduced (Fig. A3): plateau u_max/U_m = 1.575 (the
neglect of v_r shifts the developed profile slightly above the exact Lamb
value 1.5673), and the small-Z rise agreeing with Heaton/Shah-Farnia
better than the full elliptic FE at finite Re.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import solve_banded


class ParabolicVR0FDSolver:
    """Replication of the legacy v_r = 0 parabolic FD velocity solver.

    Parameters
    ----------
    r_star : radius ratio r_i / r_o.
    Re     : Reynolds number based on D_h and U_m.  In the parabolic limit
             the solution is Re-universal in Z to leading order; Re enters
             only through the viscous coefficient 4(1-r*)^2/Re.
    n_r    : number of radial grid points (the report used 500).
    n_z    : number of axial (marching) steps (the report used 2000 variable
             steps, shorter near z = 0; here geometrically graded).
    Z_max  : marching extent in Z = (z/D_h)/Re.
    first_cell_Z : size of the first marching step (geometric grading away
             from the inlet, mimicking the report's "variable z step").
    """

    def __init__(self, r_star: float = 0.1, Re: float = 100.0,
                 n_r: int = 500, n_z: int = 2000, Z_max: float = 0.15,
                 first_cell_Z: float | None = None):
        self.r_star = float(r_star)
        self.Re = float(Re)
        self.n_r = int(n_r)
        self.n_z = int(n_z)
        self.Z_max = float(Z_max)
        # grading: geometric growth solved from first cell, as in Phase 1
        if first_cell_Z is None:
            first_cell_Z = Z_max / n_z * 1e-2
        g = self._solve_grading(first_cell_Z, Z_max, n_z)
        self.dZ = first_cell_Z * g ** np.arange(n_z)

        # uniform radial grid INCLUDING the walls, rbar in [r*, 1]
        self.rbar = np.linspace(self.r_star, 1.0, n_r)
        self.dR = self.rbar[1] - self.rbar[0]
        # viscous coefficient 4 (1 - r*)^2 (Re already absorbed in Z; see
        # the module docstring)
        self._a = 4.0 * (1.0 - self.r_star) ** 2
        # trapezoidal weights (with the rbar factor) for the mass-flow
        # integral  int_{r*}^{1} rbar U drbar
        self._w = self.rbar * self.dR
        self._w[0] *= 0.5
        self._w[-1] *= 0.5
        self._normalisation = 0.5 * (1.0 - self.r_star ** 2)  # int rbar drbar
        self.U: np.ndarray | None = None     # (n_z+1, n_r) history
        self.Z: np.ndarray | None = None
        self.G: np.ndarray | None = None     # -dP/dZ at each step

    # ------------------------------------------------------------------ mesh
    @staticmethod
    def _solve_grading(h0: float, total: float, n: int) -> float:
        """Geometric ratio g with h0 * (g^n - 1)/(g - 1) = total."""
        # Newton on g (bounded below by 1)
        g = max(1.0 + 1e-6, 1.05)
        for _ in range(100):
            f = h0 * (g ** n - 1.0) / (g - 1.0) - total
            df = h0 * (n * g ** (n - 1) * (g - 1) - (g ** n - 1)) / (g - 1) ** 2
            g_new = g - f / df
            if g_new < 1.0:
                g_new = 1.0 + (g - 1.0) * 0.5
            if abs(g_new - g) < 1e-14 * max(1.0, g):
                g = g_new
                break
            g = g_new
        return g

    # ----------------------------------------------------------------- solve
    def solve(self, verbose: bool = False) -> dict:
        """March in Z; returns dict with Z, u_max, G and the full profile."""
        n, dr, a = self.n_r, self.dR, self._a
        r = self.rbar
        U = np.ones(n)
        U[0] = 0.0
        U[-1] = 0.0
        Us = [U.copy()]
        Zs = [0.0]
        Gs = []

        for k in range(self.n_z):
            dz = self.dZ[k]
            rhs_conv = U / dz * U        # U^k U^k / dz on the right-hand side
            coef = U / dz                # diagonal multiplier U^k / dz

            # assemble tridiagonal A U^{k+1} + G * 1 = rhs_conv
            # interior rows: -(a/dR)(central diff of r dU/dr) + coef_i U_i
            lower = np.zeros(n)
            diag = np.zeros(n)
            upper = np.zeros(n)
            diag[0] = 1.0                # U = 0 at inner wall
            diag[-1] = 1.0               # U = 0 at outer wall
            for i in range(1, n - 1):
                # (1/rbar) d/drbar (rbar dU/drbar) ~
                #   [r_{i+1/2}(U_{i+1}-U_i) - r_{i-1/2}(U_i-U_{i-1})] / dr^2 / r_i
                rm = 0.5 * (r[i - 1] + r[i])
                rp = 0.5 * (r[i] + r[i + 1])
                c_up = a * rp / (r[i] * dr * dr)
                c_dn = a * rm / (r[i] * dr * dr)
                lower[i] = -c_dn
                diag[i] = coef[i] + c_up + c_dn
                upper[i] = -c_up
            upper[0] = 0.0
            lower[-1] = 0.0
            rhs = rhs_conv.copy()
            rhs[0] = 0.0
            rhs[-1] = 0.0

            # Solve A x = rhs and A h = 1 (h = dU/dG); then G from the
            # mass-flow constraint w.x = 1 * normalisation.
            x = _tri_solve(lower, diag, upper, rhs)
            rhs_h = np.ones(n)
            rhs_h[0] = 0.0
            rhs_h[-1] = 0.0
            h = _tri_solve(lower, diag, upper, rhs_h)
            # constraint: w.(x + G h) = norm  ->  G = (norm - w.x)/(w.h)
            G = (self._normalisation - float(self._w @ x)) / float(self._w @ h)
            U = x + G * h
            U[0] = 0.0
            U[-1] = 0.0

            Gs.append(G)
            Zs.append(Zs[-1] + dz)
            Us.append(U.copy())
            if verbose and (k % max(1, self.n_z // 10) == 0):
                print(f"  step {k}/{self.n_z}  Z={Zs[-1]:.4e}  "
                      f"umax={U.max():.4f}  G={G:.4f}")

        self.U = np.array(Us)
        self.Z = np.array(Zs)
        self.G = np.array(Gs)
        return dict(Z=self.Z, u_max=self.U.max(axis=1), G=self.G, U=self.U)

    # -------------------------------------------------------------- results
    def evaluate(self, Z):
        """u_max/U_m at the requested Z stations (linear interpolation of the
        marching history)."""
        if self.U is None:
            self.solve()
        Z = np.atleast_1d(np.asarray(Z, dtype=float))
        umax = np.interp(Z, self.Z, self.U.max(axis=1))
        return dict(Z=Z, u_max=umax)


def _tri_solve(lower, diag, upper, rhs):
    """Thomas solve of a tridiagonal system given full-length sub/super arrays
    (lower[0] and upper[-1] unused)."""
    n = len(diag)
    # banded storage for scipy: ab[0, 1:] = upper, ab[1, :] = diag, ab[2, :-1] = lower
    ab = np.zeros((3, n))
    ab[0, 1:] = upper[:-1]
    ab[1] = diag
    ab[2, :-1] = lower[1:]
    return solve_banded((1, 1), ab, rhs)
