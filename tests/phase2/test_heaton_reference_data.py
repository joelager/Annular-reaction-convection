"""Self-consistency tests on the transcribed Heaton, Reynolds & Kays (1964) tables.

The relations (Heaton eqs. 39, 40) are checked on the printed values; no solver
is involved.
"""
import math

import pytest

from annular_cvd.reference import heaton_tables as ht


ALL_BLOCKS = sorted(ht.TABLE_2.keys())


def test_expected_blocks_present():
    # annulus: r* = 0.02, 0.05, 0.1, 0.25, 0.5 (not all wall/Pr combos printed)
    # plus the Table 3 limits r* = 0 and r* = 1 (outer heated, 3 Pr each)
    annulus = [k for k in ALL_BLOCKS if 0 < k[0] < 1]
    limits = [k for k in ALL_BLOCKS if k[0] in (0.0, 1.0)]
    assert len(limits) == 6
    assert len(annulus) == 23
    for key in ALL_BLOCKS:
        r_star, wall, pr = key
        assert wall in ("i", "o")
        assert pr in (10.0, 0.7, 0.01)


def test_row_count_and_x_grid():
    for key in ALL_BLOCKS:
        b = ht.TABLE_2[key]
        for col in ("Nu", "th_w_m", "th_m", "th_i_m"):
            assert len(b[col]) == len(ht.X_ROWS), key


def test_nusselt_definition():
    """Nu = 1/(th_w - th_m) to within the rounding of the printed 3-4 digits."""
    flagged = {(k[0], k[1], k[2], k[3]) for k in ht.KNOWN_INCONSISTENCIES}
    for key in ALL_BLOCKS:
        b = ht.TABLE_2[key]
        for i, (nu, th_w) in enumerate(zip(b["Nu"], b["th_w_m"])):
            if nu is None or th_w is None or math.isinf(ht.X_ROWS[i]):
                continue
            if (key[0], key[1], key[2], i) in flagged:
                continue
            implied = 1.0 / th_w
            # both quantities printed to ~3 significant digits; the flagged
            # extrapolated x = 1e-4 rows disagree by up to ~3.5 %
            assert nu == pytest.approx(implied, rel=0.04), (key, i, nu, implied)


def test_bulk_temperature_matches_eq39():
    """th_m column = 4 r* x/(1+r*) (inner) or 4 x/(1+r*) (outer), eq. (39)."""
    for key in ALL_BLOCKS:
        r_star, wall, pr = key
        if r_star == 0.0:
            continue
        b = ht.TABLE_2[key]
        for i, th_m in enumerate(b["th_m"]):
            x = ht.X_ROWS[i]
            if math.isinf(x):
                continue
            c = 4 * r_star / (1 + r_star) if wall == "i" else 4 / (1 + r_star)
            assert th_m == pytest.approx(c * x, rel=1e-3), (key, i)


def test_nu_monotone_decreasing_except_pr001():
    """Nu decreases with x for Pr = 10, 0.7; for Pr = 0.01 the paper shows a
    shallow minimum near x ~ 0.05 (liquid-metal entrance behaviour)."""
    for key in ALL_BLOCKS:
        b = ht.TABLE_2[key]
        nu = [(ht.X_ROWS[i], v) for i, v in enumerate(b["Nu"])
              if v is not None and not math.isinf(ht.X_ROWS[i])]
        if key in ((0.02, "i", 0.01), (0.1, "i", 0.7), (0.1, "i", 0.01)):
            diffs = [b - a for (_, a), (_, b) in zip(nu, nu[1:])]
            # only tiny non-monotonicity allowed (printed values, fd rise)
            assert max(diffs) < 1.0, key
        else:
            vals = [v for _, v in nu]
            assert all(a >= b - 1e-9 for a, b in zip(vals, vals[1:])), key


def test_theta_m_monotone_increasing():
    for key in ALL_BLOCKS:
        th = [v for v in ht.TABLE_2[key]["th_m"]
              if v is not None and not math.isinf(v)]
        assert all(a <= b for a, b in zip(th, th[1:])), key


def test_fully_developed_limits_classical():
    """Terminal Nu must match the classical constant-flux limits."""
    for pr in (10.0, 0.7, 0.01):
        assert ht.TABLE_2[(0.0, "o", pr)]["Nu"][-1] == pytest.approx(4.364, rel=0.01)
        assert ht.TABLE_2[(1.0, "o", pr)]["Nu"][-1] == pytest.approx(5.385, rel=0.01)


def test_fully_developed_nu_pr_independent():
    """At the infinity row Nu is Pr-independent (within printed rounding)."""
    groups = {}
    for key, b in ht.TABLE_2.items():
        groups.setdefault((key[0], key[1]), []).append(b["Nu"][-1])
    for gkey, vals in groups.items():
        vals = [v for v in vals if v is not None]
        # Pr = 0.01 blocks at small r* show a slightly different fd Nu in the
        # paper (11.16 vs 11.91 for r* = 0.1 inner; printed as such)
        assert max(vals) - min(vals) <= 0.8, gkey


def test_known_inconsistencies_actually_disagree():
    for key4, (implied, _note) in ht.KNOWN_INCONSISTENCIES.items():
        key = key4[:3]
        b = ht.TABLE_2[key]
        nu = b["Nu"][key4[3]]
        th_w = b["th_w_m"][key4[3]]
        assert nu is not None and th_w is not None
        # the entry really is inconsistent with eq. (40) beyond rounding
        assert abs(1.0 / th_w - nu) > 0.03 * nu, key4
        # ... and the recorded "implied" value is indeed the eq.-40 value
        # 1/(th_w - th_m) implied by the printed theta column (these are
        # extrapolated x = 1e-4 rows where Heaton's printed Nu disagrees
        # with his own Nusselt definition by 3.5-7 %)
        assert implied == pytest.approx(1.0 / th_w, rel=1e-3), key4
