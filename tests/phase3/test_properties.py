"""Unit tests for the property correlations (no dolfinx needed)."""

import numpy as np
import pytest

from annular_cvd import properties as pr


def test_air_density_ideal_gas():
    assert pr.rho_air(300) == pytest.approx(1.177, rel=1e-3)  # 1 atm, 300 K
    assert pr.rho_air(600) == pytest.approx(pr.rho_air(300) / 2, rel=1e-9)


def test_air_transport_monotone_in_T():
    for T in [300, 500, 800, 1200]:
        assert pr.mu_air(T + 1) > pr.mu_air(T)
        assert pr.k_air(T + 1) > pr.k_air(T)
    # mu ratio over 300->1200 K about 2.8-3 (air data ~ 2.9)
    assert 2.5 < pr.mu_air(1200) / pr.mu_air(300) < 3.2


def test_air_prandtl_in_range():
    for T in [300, 600, 1000]:
        assert 0.6 < pr.pr_air(T) < 0.85


def test_h2_vba_reference_values():
    """Check against the documented values.  The VBA code hard-wires
    alpha = 1.554e-4 m2/s at 300 K, but its own correlations give
    1.706e-4 — a legacy inconsistency (truncated constants, noted in
    docs/legacy_vba_and_data_notes.md item 4).  The correlations are
    authoritative here; we only require the alpha they imply to be within
    15 % of the VBA constant."""
    alpha_300 = pr.k_h2_vba(300) / (pr.rho_h2_vba(300) * pr.cp_h2_vba(300))
    assert alpha_300 == pytest.approx(1.554e-4, rel=0.15)
    assert pr.rho_h2_vba(300) == pytest.approx(0.073983, rel=1e-4)
    assert pr.mu_h2_vba(300) == pytest.approx(8.963e-6, rel=1e-9)
    assert pr.k_h2_vba(300) == pytest.approx(0.182, rel=1e-9)
    assert pr.cp_h2_vba(300) == pytest.approx(
        1.4498e4 - 0.5894 * 300 + 1.0771e-3 * 300**2, rel=1e-9
    )


def test_h2_properties_ufl_wrapper_consistent():
    """The UFL wrapper's reference-state values must equal the plain callables
    at T = T_ref (this is what guarantees the ratio form is right)."""
    props = pr.H2Properties(T_ref=300.0)
    assert float(props.rho_ufl(300.0)) == pytest.approx(pr.rho_h2_vba(300))
    assert float(props.mu_ufl(300.0)) == pytest.approx(pr.mu_h2_vba(300))
    assert float(props.k_ufl(300.0)) == pytest.approx(pr.k_h2_vba(300))
    assert float(props.cp_ufl(300.0)) == pytest.approx(pr.cp_h2_vba(300))
    # and the T-dependence at 1000 K
    assert float(props.mu_ufl(1000.0)) == pytest.approx(pr.mu_h2_vba(1000.0), rel=1e-9)
    assert float(props.rho_ufl(1000.0)) == pytest.approx(pr.rho_h2_vba(1000.0), rel=1e-9)


def test_air_properties_ufl_wrapper_consistent():
    props = pr.AirProperties()
    assert float(props.mu_ufl(300.0)) == pytest.approx(pr.mu_air(300))
    assert float(props.rho_ufl(600.0)) == pytest.approx(pr.rho_air(600), rel=1e-9)
