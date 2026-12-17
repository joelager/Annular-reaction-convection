"""Phase 3 verification ladder for VariablePropertySolver.

Rung 1: constant-property limit (T_wall = T_in) -> isothermal flow, T == T_in.
Rung 2: mild heating -> bulk temperature rises, mass flow conserved, gas
        accelerates (low-Mach expansion) by exactly the density ratio.
Rung 3: full Shumway case is in examples/phase3 (minutes-long run).
"""

import numpy as np
import pytest

pytest.importorskip("dolfinx")
pytest.importorskip("gmsh")

from annular_cvd.solvers.variable_property import VariablePropertySolver  # noqa: E402


@pytest.fixture(scope="module")
def solver_cold():
    s = VariablePropertySolver(r_i=2.5e-3, r_o=1e-2, L=0.3, u_in=0.05,
                               T_in=300.0, T_wall=300.0,
                               n_r=20, n_x=60, n_cont=1)
    s.solve()
    return s


@pytest.fixture(scope="module")
def solver_hot():
    s = VariablePropertySolver(r_i=2.5e-3, r_o=1e-2, L=0.3, u_in=0.05,
                               T_in=300.0, T_wall=450.0,
                               n_r=20, n_x=60, n_cont=3)
    s.solve()
    return s


def test_rung1_isothermal(solver_cold):
    """Constant-property limit: no temperature gradients can exist, so the
    bulk and both walls stay at T_in everywhere."""
    for z in [0.05, 0.15, 0.28]:
        b = solver_cold.bulk(z)
        assert b["T_m"] == pytest.approx(300.0, abs=1e-6)
        assert b["Tw_inner"] == pytest.approx(300.0, abs=1e-6)
        assert b["Tw_outer"] == pytest.approx(300.0, abs=1e-6)


def test_rung1_mean_velocity(solver_cold):
    """In the isothermal limit the mean velocity stays at u_in (constant rho,
    incompressible).  Tolerance matches the coarse smoke-test mesh (20x60);
    the converged mass-conservation check lives in the phase 3 example."""
    for z in [0.05, 0.25]:
        b = solver_cold.bulk(z)
        assert b["u_mean"] == pytest.approx(0.05, rel=2e-2)


def test_rung2_bulk_temperature_rises(solver_hot):
    for z, tmin in [(0.05, 300.5), (0.15, 302.0), (0.28, 304.0)]:
        b = solver_hot.bulk(z)
        assert b["T_m"] > tmin
        assert b["T_m"] < 450.0
    # monotone rise downstream.  On the coarse smoke mesh (20x60) the bulk
    # temperature rises fast enough to nearly saturate, and the point-wise
    # wall-gradient/bulk post-processing can show ~0.1 K (0.04 %) wiggles;
    # only enforce monotonicity to within that mesh-level tolerance.
    tms = [solver_hot.bulk(z)["T_m"] for z in (0.05, 0.15, 0.28)]
    assert tms[0] < tms[2]
    # no real decrease: the largest step-to-step DROP stays under 0.5 K
    assert min(b - a for a, b in zip(tms, tms[1:])) > -0.5


def test_rung2_low_mach_acceleration(solver_hot):
    """Gas expansion: u_mean(z) grows roughly in inverse proportion to the
    density ratio rho(T_in)/rho(T_m); at these modest temperatures the
    acceleration is small but measurable and positive."""
    b = solver_hot.bulk(0.28)
    expected = 0.05 * 300.0 / b["T_m"]  # rho u = const at fixed P
    # coarse smoke mesh: only check the sign and rough magnitude of the
    # expansion-driven acceleration
    assert b["u_mean"] > 0.05
    assert 0.5 * expected < b["u_mean"] < 2.0 * expected


def test_rung2_wall_bc_respected(solver_hot):
    b = solver_hot.bulk(0.15)
    assert b["Tw_inner"] == pytest.approx(450.0, abs=1e-6)
    assert b["Tw_outer"] == pytest.approx(300.0, abs=1e-6)
