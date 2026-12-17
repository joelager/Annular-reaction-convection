"""Scipy replication of the legacy coupled (v, T) parabolic FD solver.

This extends :class:`annular_cvd.solvers.parabolic_vr0.ParabolicVR0FDSolver`
(velocity only, Phase 2 / Fig. A3) with the temperature equation and
temperature-dependent H2 properties, in the same implicit marching scheme as
the legacy VBA code (`Construct.bas` ``T_matrix`` / ``v_matrix``,
`Equation.bas` ``T_Equation``, `H2.bas` property correlations).  It is the
solver that produced the FD lines of LBNL-56760 Fig. A4 (simultaneous
temperature + velocity development, thermally driven by T_i > T_o) and the
``Sources/old calculations/Shumway_calc.txt`` baseline.

Scheme (identical discretisation to the VBA code, generic form
``f dphi/dx = a phi_rr + b phi_r + c phi + d``, properties lagged one step):

    A(i,i-1) = 2 dx a - dx dr b
    A(i,i)   = -2 dr^2 f - 4 dx a + 2 dx dr^2 c
    A(i,i+1) = 2 dx a + dx dr b
    B(i)     = -2 dx dr^2 d - 2 dr^2 f phi_prev(i)

with Dirichlet walls (rows 0 and n-1, hard-wired ``-1`` in the VBA code).
At each z step the pressure gradient is eliminated exactly by a Newton /
superposition solve on the velocity equation subject to the constant
mass-flow constraint (``LBNL`` p. 16: "dP/dz was determined by Newton's
method at each z step in order to maintain constant mass flow"), using two
tridiagonal solves (as in :mod:`annular_cvd.solvers.parabolic_vr0`).

Velocity equation (VBA ``v_equation``):  rho v dv/dz = mu (v_rr + v_r / r) - dp/dz
Temperature equation (VBA ``T_Equation``): rho Cp v dT/dz = k (T_rr + T_r / r)
   (k outside the radial derivative: dk/dr dT/dr dropped, as in the VBA code)

Properties (H2.bas, T in K, SI):
    rho   = 0.0813 * 273 / T          Cp = 1.4498e4 - 0.5894 T + 1.0771e-3 T^2
    k     = 0.182 (T/300)^0.76        mu = 8.963e-6 (T/300)^0.67
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import solve_banded


# ----------------------------------------------------------------- H2 (H2.bas)
def rho_h2(T):
    return 0.0813 * 273.0 / T


def cp_h2(T):
    return 1.4498e4 - 0.5894 * T + 1.0771e-3 * T * T


def k_h2(T):
    return 0.182 * (T / 300.0) ** 0.76


def mu_h2(T):
    return 8.963e-6 * (T / 300.0) ** 0.67


class ParabolicVR0CoupledSolver:
    """Coupled developing velocity + temperature, parabolic FD, v_r = 0.

    Parameters
    ----------
    r_star : reduced radius r_i/r_o.
    flow : volumetric flow rate [m3/s] (VBA `Equation.bas`: 2 slpm default).
    T_in, T_inner, T_outer : inlet gas temperature and wall temperatures [K].
    L : tube length [m].
    n_r, n_z : radial points and axial steps (2000 variable z steps in LBNL).
    """

    def __init__(self, r_star=0.25, flow=3.3333333e-5, T_in=293.0,
                 T_inner=1023.0, T_outer=293.0, L=0.15,
                 n_r=501, n_z=2000):
        self.r_star = float(r_star)
        self.flow = float(flow)
        self.T_in = float(T_in)
        self.T_inner = float(T_inner)
        self.T_outer = float(T_outer)
        self.L = float(L)
        self.n_r = int(n_r)
        self.n_z = int(n_z)
        if r_star <= 0:
            raise ValueError("r_star > 0 required (annulus)")
        # geometry: pick r_o from the LBNL reactor (r_i = 3 mm rod, r_o = 12.5
        # mm per Fig. A1 text: 3 mm starter rod, 25 mm flow tube -> r_o 12.5 mm)
        self.r_o = 12.5e-3
        self.r_i = self.r_star * self.r_o
        self.r = np.linspace(self.r_i, self.r_o, self.n_r)
        self.dr = self.r[1] - self.r[0]
        # variable z steps, shorter near z = 0 (LBNL p. 16)
        s = np.linspace(0.0, 1.0, self.n_z + 1) ** 1.5
        self.z = s * self.L
        self.dz = np.diff(self.z)
        # mean velocity from the flow rate (A19)
        self.v_bar = self.flow / (np.pi * (self.r_o**2 - self.r_i**2))
        r_mean2 = (self.r_o**2 - self.r_i**2) / (2.0 * np.log(self.r_o / self.r_i))
        # fully developed Lamb profile (A18 / VBA v_FD), shape only (v_bar = 1)
        num = self.r_o**2 - self.r**2 - 2.0 * r_mean2 * np.log(self.r_o / self.r)
        den = self.r_o**2 + self.r_i**2 - 2.0 * r_mean2
        self._lamb_shape = num / den
        w = self.r * self.dr          # trapezoid weights for int r (...) dr
        w[0] *= 0.5
        w[-1] *= 0.5
        self._w = w
        # normalise the shape so that 2 int r v dr / (ro^2 - ri^2) = 1
        self._lamb_shape *= (self.r_o**2 - self.r_i**2) / (
            2.0 * np.sum(w * self._lamb_shape))
        # recorded history for post-processing
        self.T_hist = None
        self.v_hist = None
        self.G_hist = None

    # ------------------------------------------------------------------ utils
    def _solve_tridiag(self, lo, diag, up, rhs):
        ab = np.zeros((3, len(diag)))
        ab[0, 1:] = up[:-1]
        ab[1] = diag
        ab[2, :-1] = lo[1:]
        return solve_banded((1, 1), ab, rhs)

    # ------------------------------------------------------------------ solve
    def solve(self):
        n = self.n_r
        r = self.r
        dr = self.dr
        # inlet: flat velocity (A12), cool gas (A13)
        v = np.full(n, self.v_bar)
        T = np.full(n, self.T_in)
        T[0], T[-1] = self.T_inner, self.T_outer
        v0 = v.copy()
        T0 = T.copy()

        v_hist = np.empty((self.n_z + 1, n))
        T_hist = np.empty((self.n_z + 1, n))
        G_hist = np.empty(self.n_z + 1)
        v_hist[0], T_hist[0], G_hist[0] = v, T, 0.0

        for k in range(self.n_z):
            dx = self.dz[k]
            T_l = T.copy()      # lagged properties (T at previous step)
            v_l = v.copy()
            # ---- velocity: implicit with exact dp/dz elimination ----------
            # f v_r v  ->  rho_l mu? no: f = rho v, a = mu (all from lagged T)
            f_v = rho_h2(T_l) * v_l
            a_v = mu_h2(T_l)
            b_v = a_v / r
            lo = 2.0 * dx * a_v - dx * dr * b_v
            di = -2.0 * dr * dr * f_v - 4.0 * dx * a_v
            up = 2.0 * dx * a_v + dx * dr * b_v
            rhs = -2.0 * dr * dr * f_v * v_l
            # Dirichlet wall rows (hard-wired -1 rows in the VBA code)
            di[0] = di[-1] = 1.0
            lo[-1] = up[0] = 0.0
            rhs[0] = 0.0           # no-slip at both walls (A15/A16)
            rhs[-1] = 0.0
            # superposition for the exact dp/dz: v = x + G h
            rhs_h = -2.0 * dx * dr * dr * np.ones(n)
            rhs_h[0] = rhs_h[-1] = 0.0
            h = self._solve_tridiag(lo, di, up, rhs_h)
            x = self._solve_tridiag(lo, di, up, rhs)
            # mass-flow constraint: 2 int r v dr / (ro^2 - ri^2) = v_bar
            target = self.v_bar * (self.r_o**2 - self.r_i**2) * 0.5
            norm = np.sum(self._w * x) / target
            denom = np.sum(self._w * h) / target
            G = (1.0 - norm) / denom
            v = x + G * h
            v[0], v[-1] = v_l[0], v_l[-1]
            # ---- temperature: implicit, lagged properties and NEW velocity
            f_T = (rho_h2(T_l) * cp_h2(T_l) / k_h2(T_l)) * v
            a_T = 1.0
            b_T = 1.0 / r
            loT = 2.0 * dx * a_T - dx * dr * b_T
            diT = -2.0 * dr * dr * f_T - 4.0 * dx * a_T
            upT = 2.0 * dx * a_T + dx * dr * b_T
            rhsT = -2.0 * dr * dr * f_T * T
            diT[0] = diT[-1] = 1.0
            loT[-1] = upT[0] = 0.0
            rhsT[0] = self.T_inner
            rhsT[-1] = self.T_outer
            Tn = self._solve_tridiag(loT, diT, upT, rhsT)
            v, T = v, Tn

            v_hist[k + 1], T_hist[k + 1] = v, T
            G_hist[k + 1] = G

        self.v_hist, self.T_hist, self.G_hist = v_hist, T_hist, G_hist
        return dict(z=self.z, v=v_hist, T=T_hist, G=G_hist)

    # ---------------------------------------------------------- post-processing
    def bulk_temperature(self, mass_weighted: bool = True):
        """Bulk temperature.

        mass_weighted=True (default): rho(T)-weighted mean
        T_b = int rho(T) T v r dr / int rho(T) v r dr — the enthalpy-flow
        definition, correct for a gas with temperature-dependent density.

        mass_weighted=False: the legacy VBA velocity-weighted form
        T_b = int T v r dr / int v r dr (A23), kept for comparison with the
        old code and the LBNL report.
        """
        v_w = self.v_hist * self._w
        if mass_weighted:
            rho = rho_h2(self.T_hist)
            den = (rho * v_w).sum(axis=1)
            Tb = (rho * self.T_hist * v_w).sum(axis=1) / den
        else:
            Tb = (self.T_hist * v_w).sum(axis=1) / v_w.sum(axis=1)
        return Tb

    def reduced_bulk_temperature(self):
        """theta_m = (T_bulk - T_o)/(T_i - T_o)  (A24), vs zbar (A11)."""
        Tb = self.bulk_temperature()
        theta_m = (Tb - self.T_outer) / (self.T_inner - self.T_outer)
        # zbar = (z/Dh)/(Re Pr), Re and Pr at inlet properties (A25)
        T0 = self.T_in
        Re = self.v_bar * rho_h2(T0) * 2.0 * (self.r_o - self.r_i) / mu_h2(T0)
        Pr = cp_h2(T0) * mu_h2(T0) / k_h2(T0)
        zbar = (self.z / (2.0 * (self.r_o - self.r_i))) / (Re * Pr)
        return zbar, theta_m

    def wall_fluxes(self):
        """q_i, q_o vs z (one-sided difference in the first radial cell)."""
        k_w = k_h2(self.T_hist)          # lagged-style, as post-processing
        dTdr_i = (self.T_hist[:, 1] - self.T_hist[:, 0]) / self.dr
        dTdr_o = (self.T_hist[:, -1] - self.T_hist[:, -2]) / self.dr
        # heat INTO the gas at the inner (hot) wall: q_i = -k dT/dr  > 0
        qi = -k_w[:, 0] * dTdr_i
        # heat OUT of the gas at the outer (cold) wall: q_o = -k dT/dr > 0
        qo = -k_w[:, -1] * dTdr_o
        return qi, qo
