"""DOLFINx solver (parabolic limit) versus the analytical solution and Lundberg Table 11, r* = 0.25."""
import numpy as np
import pytest

pytest.importorskip("dolfinx")

from annular_cvd.reference import lundberg_tables as LT  # noqa: E402
from annular_cvd.analytical.lundberg import LundbergAnalytical  # noqa: E402
from annular_cvd.mesh_builder import AnnulusMeshBuilder  # noqa: E402
from annular_cvd.parameters import AnnulusParameters  # noqa: E402
from annular_cvd.solvers.lundberg import LundbergSolver  # noqa: E402

R_STAR = 0.25
X = np.array([1e-3, 1e-2, 0.05, 0.1, 0.25, 0.5])


def _params(n_r, n_x, **kw):
    return AnnulusParameters(r_star=R_STAR, Pe=1.0, n_r=n_r, n_x=n_x, x_max=0.5, first_cell_x=2e-5, **kw)


@pytest.fixture(scope="module")
def analytical():
    return LundbergAnalytical(R_STAR, "1i")


@pytest.fixture(scope="module")
def fem_medium():
    return LundbergSolver(_params(40, 150))


def test_mesh_tags_and_grading():
    am = AnnulusMeshBuilder(_params(10, 30)).build()
    counts = {k: int((am.facet_tags.values == v).sum()) for k, v in am.tags.items() if k != "Domain"}
    assert counts == {"Inlet": 10, "OuterWall": 30, "Outlet": 10, "InnerWall": 30,
                      "UpOuterWall": 0, "UpInnerWall": 0}     # no upstream section by default
    rb = am.r_breaks
    assert rb[0] == pytest.approx(R_STAR) and rb[-1] == pytest.approx(1.0)
    assert np.diff(rb)[0] < np.diff(rb)[len(rb) // 2]          # clustered toward the walls
    assert am.axial_ratio > 1.0


def test_theta_m_matches_analytical(fem_medium, analytical):
    ref = analytical.evaluate(X)["theta_m"]
    assert np.allclose(fem_medium.evaluate(X)["theta_m"], ref, rtol=5e-4)


def test_wall_nusselt_matches_analytical(fem_medium, analytical):
    ref = analytical.evaluate(X)["Nu_i"]
    assert np.allclose(fem_medium.evaluate(X)["Nu_i"], ref, rtol=2e-3)


def test_matches_printed_table_11(fem_medium):
    rows = [r for r in LT.table_rows(LT.TABLE11_FIRST_KIND_INNER_STEP, R_STAR)
            if np.isfinite(r["x"]) and r["theta_mi"] is not None and r["x"] >= 1e-3 and r["x"] <= 0.5]
    x = np.array([r["x"] for r in rows])
    printed = np.array([r["theta_mi"] for r in rows])
    assert np.allclose(fem_medium.evaluate(x)["theta_m"], printed, rtol=2e-3, atol=5.5e-5)


def test_fully_developed_limit(fem_medium):
    assert fem_medium.evaluate([0.5])["theta_m"][0] == pytest.approx(0.331197, abs=1e-4)


def test_galerkin_undershoot_is_small_and_shrinks_with_refinement():
    """Plain Galerkin (no stabilisation) in the parabolic limit undershoots slightly ahead of the thermal front.

    The undershoot sits where the exact theta is ~1e-7 (r = 0.3-0.6, xbar < 1e-2) and is about -5e-5 on the
    40 x 150 mesh.  It must stay tiny and fall as the mesh is refined.  Away from the front (xbar >= 1e-2) the
    solution is within [0, 1].  See STATUS.md.
    """
    mins = []
    for n_r, n_x in ((20, 75), (40, 150), (80, 300)):
        s = LundbergSolver(_params(n_r, n_x))
        uh = s.solve()
        mins.append(uh.x.array.min())
        if (n_r, n_x) == (40, 150):
            xy = uh.function_space.tabulate_dof_coordinates()
            late = uh.x.array[xy[:, 1] >= 1e-2]
            assert late.min() > -1e-8 and late.max() < 1.0 + 1e-8
    assert all(m > -5e-4 for m in mins)
    assert abs(mins[2]) < abs(mins[1]) < abs(mins[0])


def test_mesh_refinement_reduces_error(analytical):
    ref = analytical.evaluate([0.05])["theta_m"][0]
    err = [abs(LundbergSolver(_params(n_r, n_x)).evaluate([0.05])["theta_m"][0] - ref)
           for n_r, n_x in ((20, 75), (40, 150), (80, 300))]
    assert err[1] < err[0] and err[2] < err[1]
    assert err[2] < 1e-4


def test_two_wall_superposition():
    p = _params(20, 75)
    both = LundbergSolver(p, 1.0, 1.0).evaluate(X)["theta_m"]
    inn = LundbergSolver(p, 1.0, 0.0).evaluate(X)["theta_m"]
    out = LundbergSolver(p, 0.0, 1.0).evaluate(X)["theta_m"]
    assert np.allclose(both, inn + out, rtol=1e-8, atol=1e-10)


def test_xbar_outside_domain_raises(fem_medium):
    with pytest.raises(ValueError):
        fem_medium.evaluate([5.0])
