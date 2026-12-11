"""``LundbergAnalytical`` versus the printed tables for ALL FOUR fundamental solutions.

    kind  table  description
    "1i"  T11    first kind, temperature step at the inner wall
    "1o"  T12    first kind, temperature step at the outer wall
    "4i"  T17    fourth kind, inner wall heated (unit flux)
    "4o"  T18    fourth kind, outer wall heated (unit flux)

Every printed column of every transcribed row is compared, for the radius ratios that are Phase 1 targets
(r* = 0.1, 0.25, 0.5).  Tolerances (justified by what the paper says about its own accuracy and by the printed digits):

    x_bar >= 1e-3, driven wall / bulk quantities : 1.5 %  (plus 6e-4 absolute for 3-decimal entries)
    x_bar >= 1e-3, induced wall quantities, x <= 0.01 : 6 %  (exponentially small differences of nearly equal terms)
    x_bar <  1e-3                                  : 10 %  (Lundberg extrapolated the high-mode constants there)

Entries that contradict the paper's own relations are in ``KNOWN_INCONSISTENCIES`` with a verdict and are skipped;
``test_skipped_entries_really_disagree`` makes sure that list cannot hide good rows.
"""
import math

import numpy as np
import pytest

from annular_cvd.analytical.lundberg import LundbergAnalytical
from annular_cvd.reference import lundberg_tables as T

R_STARS = (0.1, 0.25, 0.5)

# columns that belong to the wall that is NOT driven (exponentially small at small x_bar)
INDUCED = {"T11": {"Phi_oi", "Nu_oi"}, "T12": {"Phi_io", "Nu_io"},
           "T17": {"Phi_oi", "Nu_oi"}, "T18": {"Phi_io", "Nu_io"}}
KIND_OF = {v: k for k, v in T.KIND_TO_TABLE.items()}

_cache = {}


def _sol(r_star, kind):
    if (r_star, kind) not in _cache:
        _cache[(r_star, kind)] = LundbergAnalytical(r_star, kind)
    return _cache[(r_star, kind)]


def _x(x):
    return 1.0e6 if math.isinf(x) else x


def _tolerance(table, col, x):
    if x < 1e-3:
        return 0.10
    if col in INDUCED[table] and x <= 0.01:
        return 0.06
    return 0.015


def _cases():
    for table in ("T11", "T12", "T17", "T18"):
        for rs in R_STARS:
            for row in T.table_rows(table, rs):
                yield pytest.param(table, rs, row, id=f"{table}-r*={rs}-x={row['x']}")


@pytest.mark.parametrize("table,r_star,row", list(_cases()))
def test_row_matches_analytical(table, r_star, row):
    e = _sol(r_star, KIND_OF[table]).evaluate(_x(row["x"]))
    assert e["resolved"][0]
    for col, key in T.RESULT_KEYS[table].items():
        printed = row[col]
        if printed is None or (table, r_star, row["x"], col) in T.KNOWN_INCONSISTENCIES:
            continue
        tol = _tolerance(table, col, row["x"])
        abs_tol = 2e-5 if col.startswith("Phi") else 6e-4
        assert e[key][0] == pytest.approx(printed, rel=tol, abs=abs_tol), (table, r_star, row["x"], col)


def test_skipped_entries_really_disagree():
    """Each skipped Table 11/12/17/18 entry must exceed the tolerance, otherwise it should not be on the list."""
    for (table, r_star, x, col), note in T.KNOWN_INCONSISTENCIES.items():
        if table not in INDUCED or r_star not in R_STARS:
            continue
        row = [r for r in T.table_rows(table, r_star) if r["x"] == x][0]
        e = _sol(r_star, KIND_OF[table]).evaluate(_x(x))
        key = T.RESULT_KEYS[table][col]
        tol = _tolerance(table, col, x)
        abs_tol = 2e-5 if col.startswith("Phi") else 6e-4
        assert e[key][0] != pytest.approx(row[col], rel=tol, abs=abs_tol), (table, r_star, x, col)


@pytest.mark.parametrize("kind", ["1i", "1o", "4i", "4o"])
@pytest.mark.parametrize("r_star", R_STARS)
def test_series_is_resolved_down_to_x_1e4(kind, r_star):
    assert _sol(r_star, kind).evaluate(1e-4)["resolved"][0]


# ------------------------------------------------- exact relations of each kind
@pytest.mark.parametrize("r_star", R_STARS)
def test_first_kinds_add_up_to_uniform_wall_temperature(r_star):
    """Inner step + outer step = both walls at 1: theta == 1 downstream, theta_m(x) = 1 - sum of exp. series."""
    a, b = _sol(r_star, "1i"), _sol(r_star, "1o")
    assert a.theta_m_fd + b.theta_m_fd == pytest.approx(1.0, abs=1e-9)
    ea, eb = a.evaluate([1e-3, 0.02, 0.1]), b.evaluate([1e-3, 0.02, 0.1])
    assert np.all(ea["theta_m"] + eb["theta_m"] < 1.0 + 1e-9)
    assert np.all(np.diff(ea["theta_m"] + eb["theta_m"]) > 0)


@pytest.mark.parametrize("r_star", R_STARS)
def test_fourth_kind_inner_heat_balance_and_terminal_flux(r_star):
    """Unit inner flux: theta_m = 4 r* x/(1+r*) at small x; all heat leaves through the outer wall at large x."""
    a = _sol(r_star, "4i")
    for x in (1e-4, 1e-3):
        assert a.evaluate(x)["theta_m"][0] == pytest.approx(4 * r_star * x / (1 + r_star), rel=1e-3)
    assert a.evaluate(1e6)["Phi_o"][0] == pytest.approx(-r_star, rel=1e-6)


@pytest.mark.parametrize("r_star", R_STARS)
@pytest.mark.parametrize("kind", ["1i", "1o", "4i", "4o"])
def test_overall_heat_balance(kind, r_star):
    """Integrating w theta_x = (rbar theta_r)_r across the gap gives, exactly,

        d(theta_m)/dx = 4 (r* Phi_i + Phi_o) / (1 + r*)          (Lundberg eq. 46)

    with Phi_i = -2(1-r*) theta_r(r*), Phi_o = +2(1-r*) theta_r(1).  Checked by differentiating theta_m(x)
    numerically.  This ties the wall fluxes, the bulk temperature and the eigenfunction series together
    independently of the printed tables.
    """
    a = _sol(r_star, kind)
    x = np.array([2e-3, 5e-3, 1e-2, 3e-2, 6e-2, 0.12])
    h = 1e-4 * x
    dth = (a.evaluate(x + h)["theta_m"] - a.evaluate(x - h)["theta_m"]) / (2 * h)
    e = a.evaluate(x)
    rhs = 4.0 * (r_star * e["Phi_i"] + e["Phi_o"]) / (1.0 + r_star)
    assert np.allclose(dth, rhs, rtol=2e-3, atol=1e-6)
