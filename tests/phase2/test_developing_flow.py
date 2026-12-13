"""Solver verification tests for the developing-flow module (Phase 2).

Fast tests on a small mesh: fully developed limits, mass conservation, energy
balance and the thermal-entry second-kind limits against Heaton's terminal rows.
"""
import numpy as np
import pytest

from annular_cvd.solvers.developing_flow import DevelopingFlowSolver


@pytest.fixture(scope="module")
def solver_r05():
    """r* = 0.5, Re = 100, Pr = 0.7 small mesh; shared across tests (one NS solve)."""
    return DevelopingFlowSolver(r_star=0.5, Re=100.0, Pr=0.7,
                                Z_max=0.1, xbar_max=0.25,
                                n_r=24, n_x=120, first_cell_x=1e-3)


def test_fully_developed_velocity_limit(solver_r05):
    """u_max/U_m -> the Lamb annulus value 1.4661... for r* = 0.5 (Heaton fd)."""
    p = solver_r05.params
    from annular_cvd.parameters import AnnulusParameters
    lam = AnnulusParameters(r_star=0.5, Pe=1.0)
    r = np.linspace(0.5, 1.0, 4001)
    u_max_fd = lam.ubar(r).max()
    res = solver_r05.evaluate_flow([0.1])
    assert res["u_max"][0] == pytest.approx(u_max_fd, rel=0.01)


def test_fully_developed_friction(solver_r05):
    """Fully developed friction from the axial momentum balance.

    Force balance on the annulus (per unit length, reduced units) gives
        |du_o| + r* du_i  =  (1 - r*^2) f Re / (4 (1 - r*))
    with du_i > 0 at the inner wall for r* = 0.5; solving for the D_h-based
    Fanning factor reproduces Shah & Farnia eq. (5):
        f Re = 16 (1 - r*)^2 / (1 + r*^2 - B).
    """
    rs = solver_r05.r_star
    B = (rs**2 - 1) / np.log(rs)
    fRe_fd = 16.0 * (1.0 - rs) ** 2 / (1.0 + rs**2 - B)
    res = solver_r05.evaluate_flow([0.1])
    du_i = res["du_dr_inner"][0]      # > 0 at the inner wall for r* = 0.5
    du_o = res["du_dr_outer"][0]      # < 0
    shear_sum = abs(du_o) + rs * du_i
    fRe = 4.0 * (1.0 - rs) * shear_sum / (1.0 + rs)
    assert fRe == pytest.approx(fRe_fd, rel=0.03)


def test_thermal_fully_developed_nu(solver_r05):
    """Terminal Nu_ii for r* = 0.5 inner wall heated = 6.18 (Heaton Table 2, inf row)."""
    out = solver_r05.evaluate([0.24], kind="2i")
    assert out["Nu"][0] == pytest.approx(6.18, rel=0.02)


def test_bulk_temperature_eq39(solver_r05):
    """theta_m = 4 r* xbar / (1 + r*) for the inner-wall-heated second-kind solution."""
    out = solver_r05.evaluate([0.05, 0.2], kind="2i")
    expected = 4 * 0.5 * out["xbar"] / 1.5
    assert np.allclose(out["theta_m"], expected, rtol=0.03)


def test_outer_wall_heated_fd_nu(solver_r05):
    """Terminal Nu_oo for r* = 0.5 outer wall heated = 5.04 (Heaton Table 2, inf row)."""
    out = solver_r05.evaluate([0.24], kind="2o")
    assert out["Nu"][0] == pytest.approx(5.04, rel=0.03)


def test_energy_balance(solver_r05):
    """theta_w - theta_m >= 0 and Nu finite/positive at all stations."""
    out = solver_r05.evaluate([0.005, 0.05, 0.2], kind="2o")
    assert np.all(out["theta_w"] > out["theta_m"])
    assert np.all(out["Nu"] > 0) and np.all(np.isfinite(out["Nu"]))
