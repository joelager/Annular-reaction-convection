"""Internal-consistency checks on the transcribed Lundberg (1963) tables.

These tests do not use any solver.  They check the transcription against
relations the paper itself provides:

* lambda_n^2 = (lambda_n)^2 for every eigenvalue row,
* Nu definition, eq. (47):  Nu_ij = Phi_ij / (theta_ij - theta_mj),
* mixed-mean heat balance, eq. (46), at small x_bar (where Phi_oo = 1 and
  Phi_io -> 0):  theta_m ~= 4 x / (1 + r*).

Rows listed in ``KNOWN_INCONSISTENCIES`` contradict these relations *as printed
in the paper* (verified against zoomed page images) and are excluded here.
They are adjudicated against ``LundbergAnalytical`` in Step B.
"""
import math

import pytest

from data import lundberg_tables as T

BAD = T.KNOWN_INCONSISTENCIES


def _known_bad(table, r_star, key, column):
    return (table, r_star, key, column) in BAD


# ---------------------------------------------------------------- eigenvalues
EIGEN_TABLES = {
    "T2": T.TABLE2_EIGEN_FIRST_KIND,
    "T4": T.TABLE4_EIGEN_DIRICHLET_INNER_NEUMANN_OUTER,
    "T5": T.TABLE5_EIGEN_NEUMANN_INNER_DIRICHLET_OUTER,
}


@pytest.mark.parametrize("name", list(EIGEN_TABLES))
def test_lambda_squared_consistent(name):
    for r_star, rows in EIGEN_TABLES[name].items():
        for n, (lam, lam_sq) in enumerate(rows):
            if _known_bad(name, r_star, n, "lam_sq") or _known_bad(name, r_star, n, "lam"):
                continue
            assert lam_sq == pytest.approx(lam**2, rel=3e-3), (name, r_star, n)


def test_known_bad_eigenvalue_rows_really_are_inconsistent():
    """Guard: the exclusion list must not hide rows that actually pass."""
    for (name, r_star, n, col), _ in BAD.items():
        if name in EIGEN_TABLES:
            lam, lam_sq = EIGEN_TABLES[name][r_star][n]
            assert lam_sq != pytest.approx(lam**2, rel=3e-3), (name, r_star, n)


@pytest.mark.parametrize("name", list(EIGEN_TABLES))
def test_eigenvalues_increase_with_n(name):
    for r_star, rows in EIGEN_TABLES[name].items():
        lams = [lam for lam, _ in rows]
        assert lams == sorted(lams), (name, r_star)


def test_third_and_fourth_kind_tables_agree_at_r_star_1():
    """For r* = 1 (parallel plates) Dirichlet/Neumann and Neumann/Dirichlet coincide."""
    a = T.TABLE4_EIGEN_DIRICHLET_INNER_NEUMANN_OUTER[1.0]
    b = T.TABLE5_EIGEN_NEUMANN_INNER_DIRICHLET_OUTER[1.0]
    for (la, _), (lb, _) in zip(a, b):
        assert la == pytest.approx(lb, rel=1e-3)


# ------------------------------------------------------------------ Table 11
@pytest.mark.parametrize("r_star", list(T.TABLE11_FIRST_KIND_INNER_STEP))
def test_table11_nusselt_definitions(r_star):
    for row in T.table_rows(T.TABLE11_FIRST_KIND_INNER_STEP, r_star):
        th = row["theta_mi"]
        # inner wall at theta = 1, outer wall at theta = 0
        if not _known_bad("T11", r_star, row["x"], "Nu_ii"):
            assert row["Nu_ii"] == pytest.approx(row["Phi_ii"] / (1.0 - th), rel=1e-2), row
        if (row["Phi_oi"] is not None and row["Nu_oi"] is not None
                and not _known_bad("T11", r_star, row["x"], "Nu_oi")):
            assert row["Nu_oi"] == pytest.approx(-row["Phi_oi"] / th, rel=1e-2), row


@pytest.mark.parametrize("r_star", list(T.TABLE11_FIRST_KIND_INNER_STEP))
def test_table11_monotone_and_terminal(r_star):
    rows = T.table_rows(T.TABLE11_FIRST_KIND_INNER_STEP, r_star)
    th = [r["theta_mi"] for r in rows]
    assert th == sorted(th)
    xs = [r["x"] for r in rows]
    assert xs == sorted(xs)
    assert math.isinf(xs[-1])


def test_table11_known_fully_developed_values():
    """theta_m,fd for the first kind: 0.3312 at r*=0.25 (also quoted in the notebook)."""
    last = T.table_rows(T.TABLE11_FIRST_KIND_INNER_STEP, 0.25)[-1]
    assert last["theta_mi"] == 0.3312
    last = T.table_rows(T.TABLE11_FIRST_KIND_INNER_STEP, 1.0)[-1]
    assert last["theta_mi"] == 0.5000 and last["Nu_ii"] == 4.0


# ------------------------------------------------------------------ Table 18
@pytest.mark.parametrize("r_star", list(T.TABLE18_FOURTH_KIND_OUTER_HEATED))
def test_table18_nusselt_definitions(r_star):
    for row in T.table_rows(T.TABLE18_FOURTH_KIND_OUTER_HEATED, r_star):
        th_oo, th_mo = row["theta_oo"], row["theta_mo"]
        # Phi_oo = 1 by normalisation of the 4th kind (unit flux at the outer wall)
        if not _known_bad("T18", r_star, row["x"], "Nu_oo"):
            assert row["Nu_oo"] == pytest.approx(1.0 / (th_oo - th_mo), rel=1.5e-2), row
        if (row["Phi_io"] is not None and row["Nu_io"] is not None
                and not _known_bad("T18", r_star, row["x"], "Nu_io")):
            # inner wall at the entrance temperature -> theta_io = 0
            assert row["Nu_io"] == pytest.approx(-row["Phi_io"] / th_mo, rel=1.5e-2), row


@pytest.mark.parametrize("r_star", list(T.TABLE18_FOURTH_KIND_OUTER_HEATED))
def test_table18_heat_balance_small_x(r_star):
    """theta_m = 4 x / (1 + r*) while the inner-wall flux is still negligible."""
    for row in T.table_rows(T.TABLE18_FOURTH_KIND_OUTER_HEATED, r_star):
        if (row["x"] <= 0.01 and not math.isinf(row["x"])
                and not _known_bad("T18", r_star, row["x"], "theta_mo")):
            assert row["theta_mo"] == pytest.approx(4 * row["x"] / (1 + r_star), rel=1e-2), row


@pytest.mark.parametrize("r_star", list(T.TABLE18_FOURTH_KIND_OUTER_HEATED))
def test_table18_terminal_inner_flux(r_star):
    """Fully developed limit: Phi_io = -1/r* (printed: -50, -20, -10, -4, -2)."""
    last = T.table_rows(T.TABLE18_FOURTH_KIND_OUTER_HEATED, r_star)[-1]
    assert last["Phi_io"] == pytest.approx(-1.0 / r_star, rel=1e-3)


# ------------------------------------------------------------ misprint record
def test_recorded_misprints_have_reasons():
    for key, (printed, corrected, reason) in T.PAPER_MISPRINTS.items():
        assert printed != corrected and reason, key


def test_phase1_target_rows_are_clean():
    """The Phase 1 validation targets must not rely on any known-bad entry."""
    targets_t11 = {0.25}
    targets_t18 = {0.1, 0.25, 0.5}
    targets_eig = {0.1, 0.25, 0.5}
    for (table, r_star, _key, _col) in BAD:
        if table == "T11":
            assert r_star not in targets_t11
        elif table == "T18":
            assert r_star not in targets_t18
        else:
            assert r_star not in targets_eig
