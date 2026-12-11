"""Method-of-lines (MOL) solution of the Lundberg thermal entry problem.

This is the dimensionless version of the finite-difference / ``solve_ivp`` approach used in
``Sources/Heat transfer in annulus with laminar flow.ipynb``.  It solves the SAME equation as
``LundbergAnalytical`` (constant properties, Lamb flow, axial conduction neglected):

    w(rbar) d(theta)/d(xbar) = d/d(rbar) ( rbar d(theta)/d(rbar) ),     rbar in [r*, 1]

    theta(rbar, 0) = 0 (inlet),   theta(r*, xbar) = theta_inner,   theta(1, xbar) = theta_outer

Space is discretised with a conservative finite-volume (3-point) scheme on a uniform or wall-clustered grid,
which gives a linear, stiff, tridiagonal ODE system  d(theta)/d(xbar) = A theta + b  that is integrated in
xbar with an implicit SciPy integrator (Radau by default, constant sparse Jacobian).

Differences to the notebook (all deliberate):
  * dimensionless variables, so the result is directly comparable with Lundberg and with the analytical code;
  * conservative form  (r theta_r)_r / w  instead of  theta_rr + theta_r / r  (identical for a smooth solution);
  * vectorised right-hand side, banded Jacobian supplied -> fast;
  * the bulk temperature uses the weight w (which vanishes at both walls) with the trapezoidal rule.

The result is an ``evaluate(xbar)`` dictionary with the same keys as ``LundbergAnalytical.evaluate``.

Wall conditions for Lundberg's first-kind solutions:
    "1i": theta_inner = 1, theta_outer = 0      "1o": theta_inner = 0, theta_outer = 1
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.integrate import solve_ivp

from annular_cvd.parameters import AnnulusParameters


def _wall_derivative(x, f):
    """Second-order one-sided derivative at x[0] from the three points x[0:3], f[0:3] (nonuniform ok)."""
    x0, x1, x2 = x[0], x[1], x[2]
    f0, f1, f2 = f[0], f[1], f[2]
    return (f0 * (2 * x0 - x1 - x2) / ((x0 - x1) * (x0 - x2))
            + f1 * (x0 - x2) / ((x1 - x0) * (x1 - x2))
            + f2 * (x0 - x1) / ((x2 - x0) * (x2 - x1)))


class MOLSolver:
    """Finite-volume method of lines for the Lundberg entry problem.

    Parameters
    ----------
    r_star       : radius ratio r_i / r_o
    theta_inner  : reduced inner-wall temperature (inlet temperature is 0)
    theta_outer  : reduced outer-wall temperature
    N            : number of radial nodes including the two wall nodes
    grid         : "uniform" (as in the notebook) or "cosine" (clustered toward both walls)
    method       : ``solve_ivp`` method; an implicit one (Radau, BDF) or LSODA
    rtol, atol   : integrator tolerances
    x_max        : largest xbar that will be requested
    """

    def __init__(self, r_star: float = 0.25, theta_inner: float = 1.0, theta_outer: float = 0.0,
                 N: int = 200, grid: str = "uniform", method: str = "Radau",
                 rtol: float = 1e-8, atol: float = 1e-11, x_max: float = 2.0):
        if N < 5:
            raise ValueError("N must be at least 5")
        self.r_star = float(r_star)
        self.theta_inner = float(theta_inner)
        self.theta_outer = float(theta_outer)
        self.N = int(N)
        self.grid = grid
        self.params = AnnulusParameters(r_star=r_star, Pe=1.0)

        s = np.linspace(0.0, 1.0, self.N)
        if grid == "uniform":
            pass
        elif grid == "cosine":
            s = 0.5 * (1.0 - np.cos(np.pi * s))
        else:
            raise ValueError("grid must be 'uniform' or 'cosine'")
        self.r = self.r_star + (1.0 - self.r_star) * s
        r = self.r
        self.w = self.params.weight(r)

        # --- finite-volume operator on the interior nodes 1..N-2
        rf = 0.5 * (r[1:] + r[:-1])                 # face radii, face k between node k and k+1
        h = np.diff(r)                              # node spacings
        cf = rf / h                                 # face conductances  r_face / h
        vol = 0.5 * (r[2:] - r[:-2])                # control-volume widths of interior nodes
        scale = 1.0 / (self.w[1:-1] * vol)
        lower = scale * cf[:-1]                     # coefficient of theta_{i-1}
        upper = scale * cf[1:]                      # coefficient of theta_{i+1}
        diag = -(lower + upper)
        n = self.N - 2
        self.A = sp.diags([lower[1:], diag, upper[:-1]], [-1, 0, 1], shape=(n, n), format="csc")
        self.b = np.zeros(n)
        self.b[0] = lower[0] * self.theta_inner
        self.b[-1] = upper[-1] * self.theta_outer

        self._method = method
        self._rtol, self._atol = rtol, atol
        self._x_max = float(x_max)
        self._sol = None

    # ------------------------------------------------------------------ integration
    def _rhs(self, x, u):
        return self.A @ u + self.b

    def _jac(self, x, u):
        return self.A

    def solve(self):
        if self._sol is None:
            u0 = np.zeros(self.N - 2)
            kw = dict(method=self._method, rtol=self._rtol, atol=self._atol, dense_output=True)
            if self._method in ("Radau", "BDF"):
                kw["jac"] = self._jac
                kw["jac_sparsity"] = self.A
            self._sol = solve_ivp(self._rhs, [0.0, self._x_max], u0, **kw)
            if not self._sol.success:
                raise RuntimeError(self._sol.message)
        return self._sol

    # ------------------------------------------------------------------ results
    def theta_profiles(self, xbar):
        """Full nodal profiles including wall nodes, shape (nx, N)."""
        xbar = np.atleast_1d(np.asarray(xbar, dtype=float))
        if np.any(xbar < 0) or np.any(xbar > self._x_max * (1 + 1e-12)):
            raise ValueError(f"xbar must lie in [0, {self._x_max}]; set x_max in the constructor")
        U = self.solve().sol(xbar).T                # (nx, N-2)
        out = np.empty((len(xbar), self.N))
        out[:, 0] = self.theta_inner
        out[:, -1] = self.theta_outer
        out[:, 1:-1] = U
        return out

    def evaluate(self, xbar) -> dict:
        """Same keys as ``LundbergAnalytical.evaluate``: theta_m, theta_i, theta_o, Phi_i, Phi_o, Nu_i, Nu_o."""
        xbar = np.atleast_1d(np.asarray(xbar, dtype=float))
        T = self.theta_profiles(xbar)
        r, w = self.r, self.w
        wq = w * np.gradient(r)                     # trapezoid weights times w (w = 0 at the walls)
        wq[0] = 0.5 * w[0] * (r[1] - r[0])
        wq[-1] = 0.5 * w[-1] * (r[-1] - r[-2])
        theta_m = (T @ wq) / wq.sum()

        rs = self.r_star
        dth_i = np.array([_wall_derivative(r[:3], t[:3]) for t in T])
        dth_o = np.array([_wall_derivative(r[::-1][:3], t[::-1][:3]) for t in T])
        Phi_i = -2.0 * (1.0 - rs) * dth_i
        Phi_o = 2.0 * (1.0 - rs) * dth_o
        with np.errstate(divide="ignore", invalid="ignore"):
            Nu_i = Phi_i / (self.theta_inner - theta_m)
            Nu_o = Phi_o / (self.theta_outer - theta_m)
        return dict(xbar=xbar, theta_m=theta_m,
                    theta_i=np.full_like(xbar, self.theta_inner), theta_o=np.full_like(xbar, self.theta_outer),
                    Phi_i=Phi_i, Phi_o=Phi_o, Nu_i=Nu_i, Nu_o=Nu_o)
