"""Axial-conduction behaviour of the DOLFINx solver (r* = 0.25, inner wall hot, outer wall at T_e)."""
import numpy as np
import pytest

pytest.importorskip("dolfinx")

from annular_cvd.analytical.lundberg import LundbergAnalytical  # noqa: E402
from annular_cvd.mesh_builder import AnnulusMeshBuilder  # noqa: E402
from annular_cvd.parameters import AnnulusParameters  # noqa: E402
from annular_cvd.solvers.lundberg import LundbergSolver  # noqa: E402

R_STAR = 0.25
X0 = 0.01


def _params(Pe, upstream=False, x_max=None):
    p = AnnulusParameters(r_star=R_STAR, Pe=Pe, include_axial_diffusion=True, n_r=20, n_x=75,
                          x_max=x_max or max(0.5, 4.0 / Pe), first_cell_x=2e-5)
    if upstream:
        p.x_min = -max(0.02, 27.0 * p.axial_coefficient)
        p.n_x_up = 40
    return p


@pytest.fixture(scope="module")
def parabolic():
    return LundbergAnalytical(R_STAR, "1i").evaluate([X0])["theta_m"][0]


def _theta_m(Pe, upstream=False):
    return LundbergSolver(_params(Pe, upstream)).evaluate([X0])["theta_m"][0]


def test_axial_conduction_with_inlet_at_step_slows_heating(parabolic):
    assert _theta_m(13.66) < 0.95 * parabolic


def test_effect_decreases_monotonically_with_pe(parabolic):
    dev = [abs(_theta_m(Pe) / parabolic - 1.0) for Pe in (1.0, 3.0, 13.66, 100.0)]
    assert all(a > b for a, b in zip(dev, dev[1:]))


def test_large_pe_recovers_parabolic_limit(parabolic):
    assert _theta_m(1000.0) == pytest.approx(parabolic, rel=5e-3)


def test_upstream_section_preheats_the_gas(parabolic):
    p = _params(13.66, upstream=True)
    s = LundbergSolver(p)
    e = s.evaluate([-1e-5, X0])
    assert 0.02 < e["theta_m"][0] < 0.12            # gas is already warm at the step (about 0.06 in reduced units)
    assert e["theta_m"][1] > parabolic              # and the hot section then heats it faster than the parabolic case


def test_upstream_mesh_has_extra_tags():
    am = AnnulusMeshBuilder(_params(13.66, upstream=True)).build()
    counts = {k: int((am.facet_tags.values == v).sum()) for k, v in am.tags.items() if k != "Domain"}
    assert counts["UpOuterWall"] == counts["UpInnerWall"] == 40
    assert counts["Inlet"] == 20 and counts["InnerWall"] == 75
    assert am.mesh.geometry.x[:, 1].min() == pytest.approx(_params(13.66, upstream=True).x_min)


def test_parabolic_default_unchanged_by_upstream_options():
    """x_min = 0 (default) must give exactly the original mesh and results."""
    p = AnnulusParameters(r_star=R_STAR, Pe=1.0, n_r=20, n_x=75, x_max=0.5, first_cell_x=2e-5)
    ref = LundbergAnalytical(R_STAR, "1i").evaluate([X0])["theta_m"][0]
    assert LundbergSolver(p).evaluate([X0])["theta_m"][0] == pytest.approx(ref, rel=2e-3)
