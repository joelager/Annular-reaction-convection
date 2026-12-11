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

from annular_cvd.reference import lundberg_tables as T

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
                and not _known_bad("T11", r_star, row["x"], "Nu_oi")
                and not _known_bad("T11", r_star, row["x"], "Phi_oi")):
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


# ------------------------------------------------------------------ Table 12
@pytest.mark.parametrize("r_star", list(T.TABLE12_FIRST_KIND_OUTER_STEP))
def test_table12_nusselt_definitions(r_star):
    for row in T.table_rows("T12", r_star):
        th = row["theta_mo"]
        # outer wall at theta = 1, inner wall (and inlet) at theta = 0
        if not _known_bad("T12", r_star, row["x"], "Nu_oo"):
            assert row["Nu_oo"] == pytest.approx(row["Phi_oo"] / (1.0 - th), rel=1.5e-2), row
        if (row["Phi_io"] is not None and row["Nu_io"] is not None
                and not _known_bad("T12", r_star, row["x"], "Nu_io")
                and not _known_bad("T12", r_star, row["x"], "Phi_io")):
            assert row["Nu_io"] == pytest.approx(-row["Phi_io"] / th, rel=1.5e-2), row


@pytest.mark.parametrize("r_star", list(T.TABLE12_FIRST_KIND_OUTER_STEP))
def test_table12_monotone_and_terminal(r_star):
    rows = T.table_rows("T12", r_star)
    th = [r["theta_mo"] for r in rows]
    assert th == sorted(th)
    xs = [r["x"] for r in rows]
    assert xs == sorted(xs) and math.isinf(xs[-1])


@pytest.mark.parametrize("r_star", [0.02, 0.05, 0.1, 0.25, 0.5])
def test_first_kind_inner_and_outer_step_bulk_temperatures_add_up_to_one(r_star):
    """Both walls at theta = 1 gives theta = 1 everywhere, so theta_mi + theta_mo = 1 far downstream."""
    mi = T.table_rows("T11", r_star)[-1]["theta_mi"]
    mo = T.table_rows("T12", r_star)[-1]["theta_mo"]
    assert mi + mo == pytest.approx(1.0, abs=3e-4)


# ------------------------------------------------------------------ Table 17
@pytest.mark.parametrize("r_star", list(T.TABLE17_FOURTH_KIND_INNER_HEATED))
def test_table17_nusselt_definitions(r_star):
    for row in T.table_rows("T17", r_star):
        # Phi_ii = 1 by normalisation, outer wall at the entrance temperature (theta_oi = 0)
        if not _known_bad("T17", r_star, row["x"], "Nu_ii"):
            assert row["Nu_ii"] == pytest.approx(1.0 / (row["theta_ii"] - row["theta_mi"]), rel=1.5e-2), row
        if (row["Phi_oi"] is not None and row["Nu_oi"] is not None
                and not _known_bad("T17", r_star, row["x"], "Nu_oi")):
            assert row["Nu_oi"] == pytest.approx(-row["Phi_oi"] / row["theta_mi"], rel=1.5e-2), row


@pytest.mark.parametrize("r_star", list(T.TABLE17_FOURTH_KIND_INNER_HEATED))
def test_table17_heat_balance_small_x(r_star):
    """Unit inner flux: theta_m = 4 r* x / (1 + r*) while the outer-wall flux is still negligible."""
    for row in T.table_rows("T17", r_star):
        if row["x"] <= 0.005 and not math.isinf(row["x"]) and not _known_bad("T17", r_star, row["x"], "theta_mi"):
            assert row["theta_mi"] == pytest.approx(4 * r_star * row["x"] / (1 + r_star), rel=1e-2), row


@pytest.mark.parametrize("r_star", list(T.TABLE17_FOURTH_KIND_INNER_HEATED))
def test_table17_terminal_outer_flux_and_monotone(r_star):
    rows = T.table_rows("T17", r_star)
    assert rows[-1]["Phi_oi"] == pytest.approx(-r_star, rel=1e-3)      # all the heat leaves through the outer wall
    th = [r["theta_mi"] for r in rows]
    assert th == sorted(th)
    xs = [r["x"] for r in rows]
    assert xs == sorted(xs) and math.isinf(xs[-1])


# ------------------------------------------------------------ misprint record
def test_recorded_misprints_have_reasons():
    for key, (printed, corrected, reason) in T.PAPER_MISPRINTS.items():
        assert printed != corrected and reason, key


def test_stored_value_of_every_recorded_misprint_is_the_corrected_one():
    """PAPER_MISPRINTS values are stored corrected, except x_bar misprints, which are corrected in the row key."""
    for (table, r_star, key, col), (printed, corrected, _reason) in T.PAPER_MISPRINTS.items():
        if col == "x":
            xs = [r["x"] for r in T.table_rows(table, r_star)]
            assert corrected in xs and xs.count(printed) <= 1
        else:
            row = [r for r in T.table_rows(table, r_star) if r["x"] == key][0]
            assert row[col] == pytest.approx(corrected, rel=1e-9), (table, r_star, key, col)


def test_known_inconsistencies_on_phase1_targets_are_adjudicated():
    """Entries kept as printed on a Phase 1 target (r* = 0.1, 0.25, 0.5; Table 11 only r* = 0.25) must carry
    the verdict of the independent solution in their note."""
    for (table, r_star, _key, _col), note in BAD.items():
        is_target = r_star in ({0.25} if table == "T11" else {0.1, 0.25, 0.5})
        if is_target:
            assert "VERDICT" in note, (table, r_star, _key, _col)
