"""Check the dimensionless equation (weight w and axial coefficient c) against the dimensional energy equation.

Dimensional:   U_m ubar(r/ro) dT/dz = alpha [ (1/r) d/dr( r dT/dr ) + d2T/dz2 ]
Dimensionless: w(rbar) theta_x = (rbar theta_r)_r + c rbar theta_xx,   rbar = r/ro, x = z/(D_h Pe), Pe = U_m D_h/alpha

A manufactured field theta = f(rbar) g(x) with analytic derivatives is pushed through both forms; the residuals must
agree after multiplying the dimensional one by ro^2 rbar / alpha.
"""
import numpy as np
import pytest

from annular_cvd.parameters import AnnulusParameters


@pytest.mark.parametrize("r_star", [0.1, 0.25, 0.5])
@pytest.mark.parametrize("Pe", [1.0, 13.66, 250.0])
def test_dimensionless_equation_matches_dimensional(r_star, Pe):
    p = AnnulusParameters(r_star=r_star, Pe=Pe, include_axial_diffusion=True)
    ro, alpha = 0.008, 1.554e-4                   # arbitrary dimensional scales
    Dh = 2.0 * ro * (1.0 - r_star)
    Um = Pe * alpha / Dh

    a, b = 3.7, -2.3                               # theta = f(rbar) g(x),  f = sin(a rbar) + rbar^2,  g = exp(b x)
    rb = np.linspace(r_star, 1.0, 7)
    x = 0.37
    f = np.sin(a * rb) + rb**2
    fp = a * np.cos(a * rb) + 2.0 * rb
    fpp = -a**2 * np.sin(a * rb) + 2.0
    g, gp, gpp = np.exp(b * x), b * np.exp(b * x), b**2 * np.exp(b * x)

    # dimensional residual
    r = ro * rb
    T_z = f * gp / (Dh * Pe)
    T_zz = f * gpp / (Dh * Pe) ** 2
    radial = (fpp + fp / rb) * g / ro**2           # (1/r)(r T_r)_r
    res_dim = Um * p.ubar(rb) * T_z - alpha * (radial + T_zz)

    # dimensionless residual
    res_nd = p.weight(rb) * f * gp - ((rb * fpp + fp) * g) - p.axial_coefficient * rb * f * gpp

    assert np.allclose(res_dim * ro**2 * rb / alpha, res_nd, rtol=1e-10, atol=1e-12)


def test_axial_coefficient_value():
    p = AnnulusParameters(r_star=0.25, Pe=13.66, include_axial_diffusion=True)
    assert p.axial_coefficient == pytest.approx(1.0 / (4 * 0.75**2 * 13.66**2))
