"""Temperature-dependent gas property correlations for Phase 3 (and Phase 4).

All functions take T in K and return SI values.  Two correlation sets are
provided:

* **Air** — power laws in T, the form Shumway & McEligot (1971) used for the
  gas in their annulus calculations.  Reference state 300 K, 1 atm; the
  property ratios ``mu(T)/mu(300)`` etc. are what enter the dimensionless
  groups, so the exact 300 K values only fix the operating point.
* **H2 (and SiH4 mixture pieces)** — the legacy VBA correlations from
  ``Sources/Visual Basic sources/H2.bas`` and ``silane.bas``, carried over
  verbatim so Phase 4 can reproduce the LBNL baseline and the old numbers can
  be traced back to the same formulas.

Ideal-gas density at a fixed reference pressure: ``rho(T) = P0 * M / (R T)``.

The functions are plain Python (testable without dolfinx); for use inside UFL
expressions the same coefficients are exposed via :class:`AirProperties` /
:class:`H2Properties`, whose ``__call__`` returns UFL expressions of a
temperature field.  Because the correlations are pure powers of T, they are
differentiable by UFL directly — no interpolation tables needed.
"""

from __future__ import annotations

import numpy as np

R_UNIVERSAL = 8.314462618  # J/(mol K)
M_AIR = 28.9647e-3  # kg/mol
M_H2 = 2.01588e-3  # kg/mol
M_SIH4 = 32.117e-3  # kg/mol
P0_ATM = 101325.0  # Pa

# ---------------------------------------------------------------------------
# Air power laws (T in K), reference 300 K.  Exponents follow the form used by
# Shumway & McEligot; mu ~ T^0.7 and k ~ T^0.8 bracket the air data over
# 300-1300 K to a few percent, Cp weakly increasing.
# ---------------------------------------------------------------------------
MU_AIR_300 = 1.846e-5  # Pa s at 300 K
K_AIR_300 = 2.624e-2  # W/(m K) at 300 K
CP_AIR_300 = 1006.0  # J/(kg K) at 300 K


def rho_air(T: float, P0: float = P0_ATM) -> float:
    """Ideal-gas air density [kg/m^3] at pressure P0."""
    return P0 * M_AIR / (R_UNIVERSAL * T)


def mu_air(T: float) -> float:
    return MU_AIR_300 * (T / 300.0) ** 0.7


def k_air(T: float) -> float:
    return K_AIR_300 * (T / 300.0) ** 0.8


def cp_air(T: float) -> float:
    # weak power-law growth; Shumway's cases are sensitive mainly through
    # rho and the transport coefficients
    return CP_AIR_300 * (T / 300.0) ** 0.09


def pr_air(T: float) -> float:
    return mu_air(T) * cp_air(T) / k_air(T)


# ---------------------------------------------------------------------------
# Legacy VBA correlations (H2 / SiH4), carried over from H2.bas / silane.bas
# verbatim (they are the Phase 4 property set; kept here so there is a single
# properties module from Phase 3 on).
# ---------------------------------------------------------------------------

def rho_h2_vba(T: float) -> float:
    """rho = 0.0813 (273/T) kg/m3 (about 1 atm)."""
    return 0.0813 * (273.0 / T)


def cp_h2_vba(T: float) -> float:
    return 1.4498e4 - 0.5894 * T + 1.0771e-3 * T**2


def k_h2_vba(T: float) -> float:
    return 0.182 * (T / 300.0) ** 0.76


def mu_h2_vba(T: float) -> float:
    return 8.963e-6 * (T / 300.0) ** 0.67


def rho_sih4_vba(T: float) -> float:
    return 1.434 * (273.0 / T)


def d_sih4_h2_vba(T: float) -> float:
    """Binary diffusivity SiH4-H2 [m2/s]."""
    return 2e-5 * (T / 300.0) ** 1.5


def k_surface_vba(T: float) -> float:
    """Deposition surface rate constant [m/s] (units to confirm in Phase 4)."""
    return 3.88e6 * np.exp(-1.948e4 / T)


# ---------------------------------------------------------------------------
# UFL-ready wrappers
# ---------------------------------------------------------------------------


class AirProperties:
    """UFL expressions for air property ratios, reference state T_e.

    Usage (dolfinx):
        props = AirProperties(P0=101325.0)
        mu = props.mu_ufl(T_field)          # UFL expression
    The plain-Python callables are exposed as ``rho``, ``mu``, ``k``, ``cp``.
    """

    def __init__(self, P0: float = P0_ATM, T_ref: float = 300.0):
        self.P0 = P0
        self.T_ref = T_ref
        self.rho = lambda T: rho_air(T, P0)
        self.mu = mu_air
        self.k = k_air
        self.cp = cp_air
        self.M = M_AIR

    def rho_ufl(self, T):
        return self.P0 * self.M / (R_UNIVERSAL * T)

    def mu_ufl(self, T):
        return mu_air(self.T_ref) * (T / self.T_ref) ** 0.7

    def k_ufl(self, T):
        return k_air(self.T_ref) * (T / self.T_ref) ** 0.8

    def cp_ufl(self, T):
        return cp_air(self.T_ref) * (T / self.T_ref) ** 0.09


class ConstantProperties:
    """Frozen (temperature-independent) properties evaluated at T_ref.

    This is the constant-property limit used to reproduce TABLE I of
    Shumway & McEligot (1971): all coefficients held at their inlet values
    while the wall is heated, so the energy equation is linear in T and
    Nu depends only on x+, r* and Pr — exactly the published case.  The
    previous "T_wall = T_e" cp recipe was wrong (no driving temperature
    difference, so Nu was a 0/0 ratio).
    """

    def __init__(self, T_ref: float = 300.0, P0: float = P0_ATM):
        self.T_ref = T_ref
        self.P0 = P0
        self.rho = lambda T: rho_air(T_ref, P0)
        self.mu = lambda T: mu_air(T_ref)
        self.k = lambda T: k_air(T_ref)
        self.cp = lambda T: cp_air(T_ref)
        self.M = M_AIR

    def rho_ufl(self, T):
        return self.rho(T)

    def mu_ufl(self, T):
        return self.mu(T)

    def k_ufl(self, T):
        return self.k(T)

    def cp_ufl(self, T):
        return self.cp(T)


class H2Properties:
    """UFL expressions for the legacy VBA H2 correlations."""

    def __init__(self, T_ref: float = 300.0):
        self.T_ref = T_ref
        self.rho = rho_h2_vba
        self.mu = mu_h2_vba
        self.k = k_h2_vba
        self.cp = cp_h2_vba
        self.M = M_H2

    def rho_ufl(self, T):
        return rho_h2_vba(self.T_ref) * (self.T_ref / T)

    def mu_ufl(self, T):
        return mu_h2_vba(self.T_ref) * (T / self.T_ref) ** 0.67

    def k_ufl(self, T):
        return k_h2_vba(self.T_ref) * (T / self.T_ref) ** 0.76

    def cp_ufl(self, T):
        # polynomial: write directly as UFL-safe expression
        return 1.4498e4 - 0.5894 * T + 1.0771e-3 * T**2
