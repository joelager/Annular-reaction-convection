"""DOLFINx solver (parabolic limit) versus the analytical solution for all four fundamental solutions, r* = 0.25,
and a few end-to-end checks against the printed tables for the two fourth-kind cases."""
import math

import numpy as np
import pytest

pytest.importorskip("dolfinx")

from annular_cvd.analytical.lundberg import LundbergAnalytical  # noqa: E402
from annular_cvd.parameters import AnnulusParameters  # noqa: E402
from annular_cvd.reference import lundberg_tables as T  # noqa: E402
from annular_cvd.solvers.lundberg import LundbergSolver  # noqa: E402

R_STAR = 0.25
X = np.array([1e-3, 1e-2, 0.05, 0.1, 0.25, 0.5])
KIND_TABLE = {"4i": "T17", "4o": "T18"}


def _params(n_r=40, n_x=150, r_star=R_STAR):
    return AnnulusParameters(r_star=r_star, Pe=1.0, n_r=n_r, n_x=n_x, x_max=0.5, first_cell_x=2e-5)


@pytest.fixture(scope="module")
def solvers():
    return {k: LundbergSolver.for_kind(_params(), k) for k in ("1i", "1o", "4i", "4o")}


@pytest.fixture(scope="module")
def analytical():
    return {k: LundbergAnalytical(R_STAR, k) for k in ("1i", "1o", "4i", "4o")}


@pytest.mark.parametrize("kind", ["1i", "1o", "4i", "4o"])
def test_bulk_temperature_matches_analytical(kind, solvers, analytical):
    ref = analytical[kind].evaluate(X)["theta_m"]
    assert np.allclose(solvers[kind].evaluate(X)["theta_m"], ref, rtol=1e-3)


@pytest.mark.parametrize("kind", ["1i", "1o", "4i", "4o"])
def test_driven_wall_quantities_match_analytical(kind, solvers, analytical):
    e, ref = solvers[kind].evaluate(X), analytical[kind].evaluate(X)
    drv = "i" if kind.endswith("i") else "o"
    assert np.allclose(e["Nu_" + drv], ref["Nu_" + drv], rtol=2e-3)
    assert np.allclose(e["theta_" + drv], ref["theta_" + drv], rtol=2e-3, atol=1e-6)
    assert np.allclose(e["Phi_" + drv], ref["Phi_" + drv], rtol=2e-3)


@pytest.mark.parametrize("kind", ["4i", "4o"])
def test_fourth_kind_imposed_flux_is_recovered_by_the_solution(kind, solvers):
    """The flux wall carries Phi = 1 as an imposed Neumann value; the computed wall gradient must agree."""
    e = solvers[kind].evaluate(X[1:])
    key = "Phi_i_computed" if kind == "4i" else "Phi_o_computed"
    assert np.allclose(e[key], 1.0, rtol=3e-3)


@pytest.mark.parametrize("kind", ["1i", "1o", "4i", "4o"])
def test_integrated_heat_balance(kind, solvers):
    """theta_m(x2) - theta_m(x1) = 4/(1+r*) * int (r* Phi_i + Phi_o) dx   (Lundberg eq. 46, integrated).

    Uses the FEM wall gradients (``Phi_*_computed``) and the FEM bulk temperatures.  The integrated form is used
    rather than differencing theta_m, which would amplify the small interpolation error between mesh lines.
    """
    s = solvers[kind]
    x1, x2 = 2e-3, 0.3
    xs = np.geomspace(x1, x2, 400)
    e = s.evaluate(xs)
    flux = R_STAR * e["Phi_i_computed"] + e["Phi_o_computed"]
    integral = 4.0 / (1.0 + R_STAR) * np.trapezoid(flux, xs)
    dtheta = s.evaluate([x2])["theta_m"][0] - s.evaluate([x1])["theta_m"][0]
    assert integral == pytest.approx(dtheta, rel=3e-3)


@pytest.mark.parametrize("kind", ["4i", "4o"])
@pytest.mark.parametrize("r_star", [0.1, 0.5])
def test_other_radius_ratios(kind, r_star):
    """30 x 100 mesh: about 0.5 % at xbar = 1e-3 (thin thermal layer), 0.2 % beyond."""
    ref = LundbergAnalytical(r_star, kind).evaluate(X)["theta_m"]
    got = LundbergSolver.for_kind(_params(30, 100, r_star), kind).evaluate(X)["theta_m"]
    assert got[0] == pytest.approx(ref[0], rel=6e-3)
    assert np.allclose(got[1:], ref[1:], rtol=2e-3)


@pytest.mark.parametrize("kind", ["4i", "4o"])
def test_matches_printed_fourth_kind_tables(kind, solvers):
    table = KIND_TABLE[kind]
    drv = "i" if kind == "4i" else "o"
    cols = {c: k for c, k in T.RESULT_KEYS[table].items() if k in ("theta_m", "Nu_" + drv, "theta_" + drv)}
    for row in T.table_rows(table, R_STAR):
        x = row["x"]
        if math.isinf(x) or x < 1e-3 or x > 0.5:
            continue
        e = solvers[kind].evaluate(x)
        for col, key in cols.items():
            if row[col] is None or (table, R_STAR, x, col) in T.KNOWN_INCONSISTENCIES:
                continue
            assert e[key][0] == pytest.approx(row[col], rel=2e-2, abs=6e-4), (table, x, col)


def test_for_kind_rejects_unknown_kind():
    with pytest.raises(ValueError):
        LundbergSolver.for_kind(_params(10, 20), "2i")
