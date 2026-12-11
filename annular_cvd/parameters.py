"""Parameter classes for the annular-reactor simulation suite (Phase 1: Lundberg).

Non-dimensional conventions (Lundberg, McCuen & Reynolds 1963)
--------------------------------------------------------------
    r*    = r_i / r_o
    rbar  = r / r_o                       in [r*, 1]
    D_h   = 2 (r_o - r_i)
    Pe    = Re * Pr
    xbar  = (z / D_h) / (Re Pr)           axial coordinate

Fully developed (Lamb) annular velocity, normalised by the mean velocity U_m:

    ubar(rbar) = (2/M) [1 - rbar^2 + B ln(rbar)],
    B = (r*^2 - 1) / ln(r*),   M = 1 + r*^2 - B

Energy equation in these variables (constant properties, no viscous heating):

    w(rbar) d(theta)/d(xbar)
        = (1/1) d/d(rbar) ( rbar d(theta)/d(rbar) )
          + [ rbar / (4 (1 - r*)^2 Pe^2) ] d^2(theta)/d(xbar)^2

with the Lundberg weight function

    w(rbar) = rbar * ubar(rbar) / (4 (1 - r*)^2)
            = N rbar (1 - rbar^2 + B ln rbar),   N = 1 / (2 M (1 - r*)^2).

The last (axial-conduction) term is dropped in the parabolic (Lundberg) limit.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math

import numpy as np


@dataclass
class AnnulusParameters:
    """Geometry, dimensionless groups, physics toggles and mesh grading.

    Provide ``r_star`` and either ``Pe`` or both ``Re`` and ``Pr``.
    """

    # ------------------------------------------------------------- geometry
    r_star: float = 0.25
    r_outer: float = 1.0            # [m]; only used for dimensional bookkeeping

    # --------------------------------------------------- dimensionless groups
    Re: float | None = None
    Pr: float | None = None
    Pe: float | None = None

    # ------------------------------------------------------- physics toggles
    include_axial_diffusion: bool = False   # False: parabolic (Lundberg) limit

    # ----------------------------------------------------------- domain/mesh
    x_max: float = 0.5              # downstream end of the domain in xbar (the wall step is at xbar = 0)
    x_min: float = 0.0              # < 0 adds an upstream section [x_min, 0] ahead of the wall step (needed to see
                                    # upstream preheating when axial conduction is on)
    n_x_up: int = 60                # axial cells in the upstream section
    upstream_wall: str = "adiabatic"    # upstream walls: "adiabatic" (natural BC) or "cold" (theta = 0)
    n_r: int = 40                   # cells across the gap
    n_x: int = 200                  # cells along the flow
    grading_x: float = 1.06         # geometric ratio of successive cell lengths (>1 grows away from inlet)
    first_cell_x: float | None = 2e-5   # if given, size of the first axial cell; the ratio is then solved for
                                        # (n_x and x_max fixed) and grading_x is ignored
    bump_r: float = 0.15            # Gmsh 'Bump' coefficient (<1 clusters toward both walls)

    # --------------------------------------------------------------- derived
    r_inner: float = field(init=False)
    D_h: float = field(init=False)
    B: float = field(init=False)
    M: float = field(init=False)
    N: float = field(init=False)

    def __post_init__(self):
        if not (0.0 < self.r_star < 1.0):
            raise ValueError("r_star must be in (0, 1)")
        if self.Pe is None:
            if self.Re is None or self.Pr is None:
                raise ValueError("give Pe, or both Re and Pr")
            self.Pe = self.Re * self.Pr
        elif self.Re is not None and self.Pr is not None:
            if not math.isclose(self.Pe, self.Re * self.Pr, rel_tol=1e-9):
                raise ValueError("Pe inconsistent with Re*Pr")
        self.r_inner = self.r_star * self.r_outer
        self.D_h = 2.0 * (self.r_outer - self.r_inner)
        rs = self.r_star
        self.B = (rs**2 - 1.0) / math.log(rs)
        self.M = 1.0 + rs**2 - self.B
        self.N = 1.0 / (2.0 * self.M * (1.0 - rs) ** 2)

    # ------------------------------------------------------------- profiles
    def ubar(self, rbar):
        """Lamb velocity / mean velocity (numpy)."""
        rbar = np.asarray(rbar, dtype=float)
        return (2.0 / self.M) * (1.0 - rbar**2 + self.B * np.log(rbar))

    def weight(self, rbar):
        """Lundberg weight w(rbar) = rbar * ubar / (4 (1 - r*)^2)  (numpy)."""
        rbar = np.asarray(rbar, dtype=float)
        return self.N * rbar * (1.0 - rbar**2 + self.B * np.log(rbar))

    @property
    def weight_integral(self) -> float:
        """Closed form of the integral of w over [r*, 1]:  (1 + r*) / (8 (1 - r*))."""
        return (1.0 + self.r_star) / (8.0 * (1.0 - self.r_star))

    @property
    def axial_coefficient(self) -> float:
        """Coefficient c in  ... + c * rbar * theta_xx  (zero in the parabolic limit)."""
        if not self.include_axial_diffusion:
            return 0.0
        return 1.0 / (4.0 * (1.0 - self.r_star) ** 2 * self.Pe**2)

    # ---------------------------------------------------------- conversions
    def xbar_to_z(self, xbar):
        """Dimensional axial position [m]:  z = xbar * D_h * Pe."""
        return np.asarray(xbar) * self.D_h * self.Pe

    def z_to_xbar(self, z):
        return np.asarray(z) / (self.D_h * self.Pe)
