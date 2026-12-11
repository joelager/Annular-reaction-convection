"""MOL solver versus the analytical solution and the printed Lundberg Table 11 (r* = 0.25)."""
import numpy as np
import pytest

from annular_cvd.reference import lundberg_tables as LT
from annular_cvd.analytical.lundberg import LundbergAnalytical
from annular_cvd.solvers.lundberg_mol import MOLSolver

R_STAR = 0.25
X = np.array([1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.25, 1.0])


@pytest.fixture(scope="module")
def analytical():
    return LundbergAnalytical(R_STAR, "1i")


@pytest.fixture(scope="module")
def mol():
    return MOLSolver(R_STAR, theta_inner=1.0, theta_outer=0.0, N=200, grid="cosine")


def test_theta_m_matches_analytical(mol, analytical):
    ref = analytical.evaluate(X)["theta_m"]
    assert np.allclose(mol.evaluate(X)["theta_m"], ref, rtol=5e-4)


def test_wall_flux_and_nusselt_match_analytical(mol, analytical):
    e, ref = mol.evaluate(X), analytical.evaluate(X)
    assert np.allclose(e["Nu_i"], ref["Nu_i"], rtol=5e-4)
    assert np.allclose(e["Phi_i"], ref["Phi_i"], rtol=1e-3)
    # outer-wall flux is tiny at small x (exponentially small); compare where it is meaningful
    sel = X >= 0.01
    assert np.allclose(e["Phi_o"][sel], ref["Phi_o"][sel], rtol=1e-2, atol=1e-6)


def test_matches_printed_table_11(mol):
    rows = [r for r in LT.table_rows(LT.TABLE11_FIRST_KIND_INNER_STEP, R_STAR)
            if np.isfinite(r["x"]) and r["theta_mi"] is not None]
    x = np.array([r["x"] for r in rows])
    printed = np.array([r["theta_mi"] for r in rows])
    # the table prints 3-4 decimals (0.0038 for 0.003753), so use half a unit of the last printed digit
    assert np.allclose(mol.evaluate(x)["theta_m"], printed, rtol=1e-3, atol=5.5e-5)


def test_fully_developed_limit(mol):
    assert mol.evaluate([2.0])["theta_m"][0] == pytest.approx(0.331197, abs=1e-4)


def test_second_order_convergence_in_space(analytical):
    ref = analytical.evaluate([0.01])["theta_m"][0]
    err = [abs(MOLSolver(R_STAR, N=N, grid="cosine").evaluate([0.01])["theta_m"][0] - ref) for N in (50, 100, 200)]
    # halving h should cut the error by about 4; allow a generous margin
    assert err[1] < err[0] / 2.5
    assert err[2] < err[1] / 2.5


def test_outer_step_and_superposition():
    """theta_inner = a, theta_outer = b is a*(1i) + b*(1o)."""
    both = MOLSolver(R_STAR, theta_inner=1.0, theta_outer=1.0, N=150, grid="cosine").evaluate(X)["theta_m"]
    inn = MOLSolver(R_STAR, theta_inner=1.0, theta_outer=0.0, N=150, grid="cosine").evaluate(X)["theta_m"]
    out = MOLSolver(R_STAR, theta_inner=0.0, theta_outer=1.0, N=150, grid="cosine").evaluate(X)["theta_m"]
    assert np.allclose(both, inn + out, rtol=1e-6, atol=1e-9)


def test_outer_step_matches_analytical_1o():
    ref = LundbergAnalytical(R_STAR, "1o").evaluate(X)["theta_m"]
    got = MOLSolver(R_STAR, theta_inner=0.0, theta_outer=1.0, N=200, grid="cosine").evaluate(X)["theta_m"]
    assert np.allclose(got, ref, rtol=5e-4)


def test_xbar_outside_range_raises(mol):
    with pytest.raises(ValueError):
        mol.evaluate([10.0])
