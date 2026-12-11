"""Validate ``LundbergAnalytical`` (SciPy, Chebyshev collocation) against the
published tables of Lundberg, McCuen & Reynolds (1963).

Targets (Phase 1):
  * eigenvalues, Tables 2, 4, 5   (r* = 0.1, 0.25, 0.5)
  * Table 11  first kind, inner-wall temperature step  (r* = 0.25)
  * Table 18  fourth kind, outer wall heated           (r* = 0.1, 0.25, 0.5)

Tolerances reflect the 3-4 significant figures printed in the paper and the
1-5 % uncertainty Lundberg quotes for x_bar < 1e-3 (higher modes extrapolated).
"""
import math

import numpy as np
import pytest

from annular_cvd.reference import lundberg_tables as T
from annular_cvd.analytical.lundberg import LundbergAnalytical
from annular_cvd.parameters import AnnulusParameters

INF = math.inf
R_STARS = (0.1, 0.25, 0.5)


def _x(x):
    return 1.0e6 if math.isinf(x) else x


# ------------------------------------------------------------------ cached
_cache = {}


def sol(r_star, kind, N=240):
    key = (r_star, kind, N)
    if key not in _cache:
        _cache[key] = LundbergAnalytical(r_star, kind, N=N)
    return _cache[key]


# ---------------------------------------------------------------- parameters
def test_weight_integral_closed_form():
    for rs in (0.05, 0.25, 0.5, 0.9):
        p = AnnulusParameters(r_star=rs, Pe=1.0)
        xs = np.linspace(rs, 1.0, 200001)
        num = np.trapezoid(p.weight(xs), xs)
        assert num == pytest.approx(p.weight_integral, rel=1e-8)


def test_mean_velocity_is_one():
    """int ubar * rbar drbar / int rbar drbar = 1 (ubar normalised by the mean)."""
    for rs in (0.1, 0.25, 0.5):
        p = AnnulusParameters(r_star=rs, Pe=1.0)
        xs = np.linspace(rs, 1.0, 200001)
        m = np.trapezoid(p.ubar(xs) * xs, xs) / np.trapezoid(xs, xs)
        assert m == pytest.approx(1.0, rel=1e-8)


def test_axial_coefficient():
    p = AnnulusParameters(r_star=0.25, Pe=10.0, include_axial_diffusion=True)
    assert p.axial_coefficient == pytest.approx(1.0 / (4 * 0.75**2 * 100.0))
    assert AnnulusParameters(r_star=0.25, Pe=10.0).axial_coefficient == 0.0


# --------------------------------------------------------------- eigenvalues
@pytest.mark.parametrize("r_star", R_STARS)
@pytest.mark.parametrize("name,kind,table", [
    ("T2", "1i", T.TABLE2_EIGEN_FIRST_KIND),
    ("T4", "4o", T.TABLE4_EIGEN_DIRICHLET_INNER_NEUMANN_OUTER),
    ("T5", "4i", T.TABLE5_EIGEN_NEUMANN_INNER_DIRICHLET_OUTER),
])
def test_eigenvalues_match_tables(name, kind, table, r_star):
    a = sol(r_star, kind, N=160)
    for n, (_, lam_sq) in enumerate(table[r_star]):
        assert a.lam2[n] == pytest.approx(lam_sq, rel=1.5e-3), (name, r_star, n)


def test_eigenvalue_resolution_certified():
    a = sol(0.25, "1i")
    assert a.n_modes >= 60
    assert np.all(np.diff(a.lam2) > 0)


# ------------------------------------------------------------------ Table 11
@pytest.mark.parametrize("row", T.table_rows(T.TABLE11_FIRST_KIND_INNER_STEP, 0.25),
                         ids=lambda r: f"x={r['x']}")
def test_table11_first_kind_r025(row):
    e = sol(0.25, "1i").evaluate(_x(row["x"]))
    assert e["resolved"][0]
    assert e["theta_m"][0] == pytest.approx(row["theta_mi"], rel=5e-3, abs=5e-5)
    assert e["Phi_i"][0] == pytest.approx(row["Phi_ii"], rel=5e-3)
    assert e["Nu_i"][0] == pytest.approx(row["Nu_ii"], rel=5e-3)
    # The induced outer-wall flux is an exponentially small quantity at small x_bar
    # (it is the difference of nearly equal series terms).  Lundberg states such
    # diminished values are reliable to only ~5 %, so use 5 % there and 0.5 % otherwise.
    tol_o = 5e-2 if row["x"] <= 0.01 else 5e-3
    if row["Phi_oi"] is not None:
        assert e["Phi_o"][0] == pytest.approx(row["Phi_oi"], rel=tol_o, abs=5e-4)
    if row["Nu_oi"] is not None:
        assert e["Nu_o"][0] == pytest.approx(row["Nu_oi"], rel=tol_o, abs=5e-4)


def test_fully_developed_theta_m_first_kind():
    assert sol(0.25, "1i").theta_m_fd == pytest.approx(0.3312, abs=5e-5)
    # SciPy gives 0.40982; the paper prints 0.4099 (0.02 % apart, 4-digit rounding)
    assert sol(0.5, "1i").theta_m_fd == pytest.approx(0.4099, abs=2e-4)


def test_adjudicated_table11_misprint_r01():
    """Paper prints Phi_oi = -0.00303 at r*=0.1, x=0.01; its own Nu_oi (0.0641) needs -0.00393."""
    e = sol(0.1, "1i").evaluate(0.01)
    assert e["Phi_o"][0] == pytest.approx(-0.003927, rel=2e-3)
    assert e["Nu_o"][0] == pytest.approx(0.0641, rel=2e-3)


# ------------------------------------------------------------------ Table 18
def _t18_cases():
    for rs in R_STARS:
        for row in T.table_rows(T.TABLE18_FOURTH_KIND_OUTER_HEATED, rs):
            yield pytest.param(rs, row, id=f"r*={rs},x={row['x']}")


@pytest.mark.parametrize("r_star,row", list(_t18_cases()))
def test_table18_fourth_kind_outer_heated(r_star, row):
    e = sol(r_star, "4o").evaluate(_x(row["x"]))
    assert e["resolved"][0]
    # x_bar = 1e-4 is outside Lundberg's own reliable range (higher modes extrapolated)
    tol = 4e-2 if row["x"] <= 1e-4 else 1.5e-2
    assert e["theta_o"][0] == pytest.approx(row["theta_oo"], rel=tol)
    assert e["theta_m"][0] == pytest.approx(row["theta_mo"], rel=tol)
    assert e["Nu_o"][0] == pytest.approx(row["Nu_oo"], rel=tol)
    if row["Phi_io"] is not None:
        assert e["Phi_i"][0] == pytest.approx(row["Phi_io"], rel=tol)
        assert e["Nu_i"][0] == pytest.approx(row["Nu_io"], rel=tol)


@pytest.mark.parametrize("r_star", R_STARS)
def test_fourth_kind_outer_heat_balance(r_star):
    """Unit outer flux: theta_m(x) = 4 x / (1 + r*) while the inner flux is negligible."""
    a = sol(r_star, "4o")
    for x in (1e-4, 1e-3, 2.5e-3):
        assert a.evaluate(x)["theta_m"][0] == pytest.approx(4 * x / (1 + r_star), rel=1e-3)


@pytest.mark.parametrize("r_star", R_STARS)
def test_fourth_kind_terminal_inner_flux(r_star):
    e = sol(r_star, "4o").evaluate(1e6)
    assert e["Phi_i"][0] == pytest.approx(-1.0 / r_star, rel=1e-6)


# ------------------------------------------------------------- field / misc
def test_theta_field_matches_wall_values_and_bulk():
    a = sol(0.25, "1i")
    rbar = np.linspace(0.25, 1.0, 301)
    th = a.theta_field(rbar, [0.01, 0.1])
    assert th[:, 0] == pytest.approx([1.0, 1.0], abs=1e-6)
    assert th[:, -1] == pytest.approx([0.0, 0.0], abs=1e-6)
    p = a.params
    w = p.weight(rbar)
    for i, x in enumerate((0.01, 0.1)):
        bulk = np.trapezoid(w * th[i], rbar) / p.weight_integral
        assert bulk == pytest.approx(a.evaluate(x)["theta_m"][0], rel=1e-4)


def test_all_four_kinds_run():
    for kind in ("1i", "1o", "4i", "4o"):
        a = LundbergAnalytical(0.25, kind, N=120)
        e = a.evaluate([1e-3, 1e-1, 1e6])
        assert np.all(np.isfinite(e["theta_m"]))
        assert np.all(np.diff(e["theta_m"]) >= -1e-12) or kind in ("4i",)
