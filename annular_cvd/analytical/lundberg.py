"""Semi-analytical solution of Lundberg, McCuen & Reynolds (1963), via SciPy.

Constant-property, hydrodynamically fully developed (Lamb) laminar flow in a
concentric annulus, thermal entry problem, axial conduction neglected.

Governing problem (rbar = r/r_o in [r*, 1],  xbar = (z/D_h)/(Re Pr)):

    w(rbar) d(theta)/d(xbar) = d/d(rbar) ( rbar d(theta)/d(rbar) )

Subtracting the fully developed solution theta_fd(rbar) makes the boundary
conditions homogeneous and allows separation of variables:

    theta = theta_fd + sum_n c_n R_n(rbar) exp(-lambda_n^2 xbar)

    ( rbar R_n' )' + lambda_n^2 w(rbar) R_n = 0           (Sturm-Liouville)

    c_n = int w R_n theta_tilde(.,0) drbar / int w R_n^2 drbar,
    theta_tilde(.,0) = -theta_fd

The eigenproblem is discretised by Chebyshev collocation and solved with
``scipy.linalg.eig`` (the weight vanishes at both walls, so the generalized
problem has infinite eigenvalues for the boundary-condition rows, which are
discarded).

Kinds supported (Lundberg's four "fundamental solutions"):

    "1i"  1st kind, temperature step at the INNER wall   theta_i=1, theta_o=0
    "1o"  1st kind, temperature step at the OUTER wall   theta_i=0, theta_o=1
    "4i"  4th kind, heat-flux step at the INNER wall      Phi_ii = 1, outer wall at T_e
    "4o"  4th kind, heat-flux step at the OUTER wall      Phi_oo = 1, inner wall at T_e

Reduced wall fluxes follow Lundberg eqs. (44)-(47):

    Phi_i = -2 (1 - r*) d(theta)/d(rbar) |_{r*},   Phi_o = +2 (1 - r*) d(theta)/d(rbar) |_{1}
    Nu_w  = Phi_w / (theta_w - theta_m)
"""
from __future__ import annotations

import numpy as np
import scipy.linalg as sla

from annular_cvd.parameters import AnnulusParameters

# (inner-wall BC, outer-wall BC) of the homogeneous eigenproblem
_EIGEN_BC = {
    "1i": ("D", "D"),
    "1o": ("D", "D"),
    "4i": ("N", "D"),
    "4o": ("D", "N"),
}


# ----------------------------------------------------------------- numerics
def _cheb(N: int):
    """Chebyshev differentiation matrix and nodes on [-1, 1] (Trefethen, cheb.m).

    Node 0 is x = +1, node N is x = -1.
    """
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2.0, np.ones(N - 1), 2.0]) * (-1.0) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D -= np.diag(D.sum(axis=1))
    return D, x


def _clencurt(N: int):
    """Clenshaw-Curtis quadrature weights on the Chebyshev nodes of [-1, 1]."""
    theta = np.pi * np.arange(N + 1) / N
    w = np.zeros(N + 1)
    ii = np.arange(1, N)
    v = np.ones(N - 1)
    if N % 2 == 0:
        w[0] = w[N] = 1.0 / (N**2 - 1)
        for k in range(1, N // 2):
            v -= 2.0 * np.cos(2 * k * theta[ii]) / (4 * k**2 - 1)
        v -= np.cos(N * theta[ii]) / (N**2 - 1)
    else:
        w[0] = w[N] = 1.0 / N**2
        for k in range(1, (N - 1) // 2 + 1):
            v -= 2.0 * np.cos(2 * k * theta[ii]) / (4 * k**2 - 1)
    w[ii] = 2.0 * v / N
    return w


class LundbergAnalytical:
    """Eigenfunction-series solution for one fundamental kind and one r*.

    Parameters
    ----------
    r_star : radius ratio r_i/r_o
    kind   : "1i", "1o", "4i" or "4o" (see module docstring)
    N      : Chebyshev collocation degree (N+1 nodes)
    refine : second solve uses ``int(refine*N)`` to certify converged eigenvalues
    tol    : relative eigenvalue agreement between the two resolutions
    """

    def __init__(self, r_star: float, kind: str = "1i", N: int = 240,
                 refine: float = 1.25, tol: float = 1e-6):
        if kind not in _EIGEN_BC:
            raise ValueError(f"kind must be one of {list(_EIGEN_BC)}")
        self.r_star = float(r_star)
        self.kind = kind
        self.N = int(N)
        self.params = AnnulusParameters(r_star=r_star, Pe=1.0)

        lam2_a, R_a, r_a, D1_a, ccw_a = self._solve(self.N)
        lam2_b, *_ = self._solve(int(refine * self.N))

        # certify eigenvalues: the leading run of modes that agree at both resolutions
        m = min(len(lam2_a), len(lam2_b))
        rel = np.abs(lam2_a[:m] - lam2_b[:m]) / lam2_a[:m]
        bad = np.nonzero(rel > tol)[0]
        n_ok = int(bad[0]) if bad.size else m
        if n_ok == 0:
            raise RuntimeError("no converged eigenvalues; increase N")
        self.n_modes = n_ok
        self.lam2 = lam2_a[:n_ok]
        self.R = R_a[:, :n_ok]
        self.r = r_a
        self._D1 = D1_a
        self._ccw = ccw_a

        w = self.params.weight(self.r)
        self._wq = self._ccw * w                      # quadrature weights incl. w
        self.weight_integral = float(self._wq.sum())  # numerical int w
        self.dRin = (self._D1[-1, :] @ self.R)        # R_n'(r*)
        self.dRout = (self._D1[0, :] @ self.R)        # R_n'(1)
        self.Rin = self.R[-1, :]
        self.Rout = self.R[0, :]

        # expansion coefficients  c_n = int w R_n theta_tilde(.,0)
        th0 = -self.theta_fd(self.r)
        self.c = self._wq @ (self.R * th0[:, None])
        # modal mean  int w R_n / int w
        self._mode_mean = (self._wq @ self.R) / self.weight_integral
        self.theta_m_fd = float(self._wq @ self.theta_fd(self.r) / self.weight_integral)

    # ------------------------------------------------------------ eigenproblem
    def _solve(self, N):
        rs = self.r_star
        D, x = _cheb(N)
        ccw = _clencurt(N) * (1.0 - rs) / 2.0
        r = rs + (1.0 - rs) * (x + 1.0) / 2.0
        D1 = D * (2.0 / (1.0 - rs))
        D2 = D1 @ D1
        w = self.params.weight(r)
        A = -(np.diag(r) @ D2 + D1)
        W = np.diag(w)
        bc_in, bc_out = _EIGEN_BC[self.kind]
        for idx, bc in ((N, bc_in), (0, bc_out)):       # node N = r*, node 0 = 1
            A[idx, :] = 0.0
            if bc == "D":
                A[idx, idx] = 1.0
            else:
                A[idx, :] = D1[idx, :]
            W[idx, :] = 0.0
        ev, V = sla.eig(A, W)
        ok = np.isfinite(ev) & (ev.real > 1e-8) & (np.abs(ev.imag) <= 1e-6 * np.abs(ev.real))
        ev, V = ev[ok].real, V[:, ok].real
        order = np.argsort(ev)
        ev, V = ev[order], V[:, order]
        norm = np.sqrt((ccw * w) @ (V**2))
        V = V / norm
        return ev, V, r, D1, ccw

    # ------------------------------------------------- fully developed solution
    def theta_fd(self, rbar):
        rbar = np.asarray(rbar, dtype=float)
        rs = self.r_star
        if self.kind == "1i":
            return np.log(rbar) / np.log(rs)
        if self.kind == "1o":
            return np.log(rbar / rs) / np.log(1.0 / rs)
        if self.kind == "4o":
            return np.log(rbar / rs) / (2.0 * (1.0 - rs))
        if self.kind == "4i":
            return -rs * np.log(rbar) / (2.0 * (1.0 - rs))
        raise AssertionError

    def dtheta_fd(self, rbar):
        rbar = np.asarray(rbar, dtype=float)
        rs = self.r_star
        if self.kind == "1i":
            return 1.0 / (rbar * np.log(rs))
        if self.kind == "1o":
            return 1.0 / (rbar * np.log(1.0 / rs))
        if self.kind == "4o":
            return 1.0 / (2.0 * (1.0 - rs) * rbar)
        if self.kind == "4i":
            return -rs / (2.0 * (1.0 - rs) * rbar)
        raise AssertionError

    # ------------------------------------------------------------- evaluation
    def series_resolved(self, xbar):
        """True where the retained modes are enough: last-mode factor < exp(-30)."""
        xbar = np.atleast_1d(np.asarray(xbar, dtype=float))
        return self.lam2[-1] * xbar > 30.0

    def evaluate(self, xbar) -> dict:
        """All Lundberg quantities at the given xbar (scalar or array).

        Returns arrays: theta_m, theta_i, theta_o (wall temperatures),
        Phi_i, Phi_o (reduced wall fluxes), Nu_i, Nu_o, resolved (bool).
        """
        xbar = np.atleast_1d(np.asarray(xbar, dtype=float))
        with np.errstate(over="ignore", invalid="ignore"):
            E = np.exp(-np.outer(xbar, self.lam2))
            E = np.nan_to_num(E, nan=0.0)
        rs = self.r_star
        theta_m = self.theta_m_fd + E @ (self.c * self._mode_mean)
        theta_i = float(self.theta_fd(rs)) + E @ (self.c * self.Rin)
        theta_o = float(self.theta_fd(1.0)) + E @ (self.c * self.Rout)
        dth_i = float(self.dtheta_fd(rs)) + E @ (self.c * self.dRin)
        dth_o = float(self.dtheta_fd(1.0)) + E @ (self.c * self.dRout)
        Phi_i = -2.0 * (1.0 - rs) * dth_i
        Phi_o = 2.0 * (1.0 - rs) * dth_o
        with np.errstate(divide="ignore", invalid="ignore"):
            Nu_i = Phi_i / (theta_i - theta_m)
            Nu_o = Phi_o / (theta_o - theta_m)
        return dict(xbar=xbar, theta_m=theta_m, theta_i=theta_i, theta_o=theta_o,
                    Phi_i=Phi_i, Phi_o=Phi_o, Nu_i=Nu_i, Nu_o=Nu_o,
                    resolved=self.series_resolved(xbar))

    def theta_field(self, rbar, xbar):
        """theta(rbar, xbar) on a tensor grid (rbar: (nr,), xbar: (nx,)) -> (nx, nr).

        Eigenfunctions are interpolated to ``rbar`` by barycentric Chebyshev
        interpolation of the nodal values.
        """
        rbar = np.atleast_1d(np.asarray(rbar, dtype=float))
        xbar = np.atleast_1d(np.asarray(xbar, dtype=float))
        Rg = self._interp_nodal(rbar)                       # (nr, nm)
        E = np.exp(-np.outer(xbar, self.lam2))
        return self.theta_fd(rbar)[None, :] + (E * self.c[None, :]) @ Rg.T

    def _interp_nodal(self, rbar):
        rs = self.r_star
        N = self.R.shape[0] - 1
        xk = np.cos(np.pi * np.arange(N + 1) / N)
        wb = (-1.0) ** np.arange(N + 1)
        wb[0] *= 0.5
        wb[-1] *= 0.5
        xt = 2.0 * (rbar - rs) / (1.0 - rs) - 1.0
        out = np.empty((len(rbar), self.R.shape[1]))
        for k, xv in enumerate(xt):
            d = xv - xk
            hit = np.nonzero(np.abs(d) < 1e-14)[0]
            if hit.size:
                out[k] = self.R[hit[0]]
            else:
                t = wb / d
                out[k] = (t @ self.R) / t.sum()
        return out
