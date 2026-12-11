"""Superposition checks for the two-wall fixed-temperature case (examples/two_wall_fixed_temperature.py)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples" / "phase1"))

from two_wall_fixed_temperature import two_wall_solution  # noqa: E402

Z = np.array([1e-3, 1e-2, 0.05, 0.1, 0.5, 2.0])


@pytest.fixture(scope="module")
def sol():
    return two_wall_solution(Z, r_star=0.25)


def test_equal_walls_fully_developed_bulk_temperature_is_one(sol):
    assert sol["theta_m"][-1] == pytest.approx(1.0, abs=1e-6)


def test_equal_walls_bulk_temperature_monotonic_and_bounded(sol):
    th = sol["theta_m"]
    assert np.all(np.diff(th) > 0) or np.allclose(th[-2:], 1.0, atol=1e-6)
    assert np.all((th > 0) & (th <= 1.0 + 1e-6))


def test_wall_temperatures_are_the_imposed_ones(sol):
    assert np.allclose(sol["theta_i"][sol["resolved"]], 1.0, atol=1e-6)
    assert np.allclose(sol["theta_o"][sol["resolved"]], 1.0, atol=1e-6)


def test_fully_developed_parts_match_lundberg_table_11():
    s = two_wall_solution(np.array([2.0]), r_star=0.25)
    assert s["theta_m_inner_only"][0] == pytest.approx(0.3312, abs=2e-4)
    assert s["theta_m_outer_only"][0] == pytest.approx(1.0 - 0.3312, abs=2e-4)


def test_heat_flows_into_gas_from_both_walls(sol):
    """While the gas is colder than the walls (first four points), both reduced wall fluxes are positive."""
    assert np.all(sol["Phi_i"][:4] > 0)
    assert np.all(sol["Phi_o"][:4] > 0)
