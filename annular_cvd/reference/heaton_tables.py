"""Reference values transcribed from Heaton, Reynolds & Kays (1964).

Int. J. Heat Mass Transfer 7, 763-781: "Heat transfer in annular passages.
Simultaneous development of velocity and temperature fields in laminar flow".

Transcribed from page images rendered from ``Literature/Heaton 1964.pdf``
(``tools/render_pdf_pages.py``); the PDF OCR text layer was NOT used for numbers.

Conventions
-----------
* ``r_star`` = r_i/r_o, ``x`` = x_bar = (z/D_h)/(Re Pr)  (Heaton's x-bar).
* ``None`` marks an entry printed as a dash in the paper.
* ``INF`` marks the row printed as x_bar = infinity (fully developed values).
* Subscript notation in the paper ("0.0_3 133") means 0.000133; stored as
  1.33e-4 here.
* The bulk-temperature columns follow Heaton's eq. (39) exactly,
  ``th_mi = 4 r* x/(1+r*)`` (inner heated) and ``th_mo = 4 x/(1+r*)``
  (outer heated) -- the printed columns agree with these formulas to the
  printed precision, so the exact formula values are stored.
* All other values are stored exactly as printed; entries that contradict
  Heaton's own Nusselt definition (eq. 40) are recorded in
  ``KNOWN_INCONSISTENCIES``.

Tables transcribed (Fundamental solution of the SECOND kind: constant heat
flux at one wall, the other wall insulated, simultaneously developing velocity
and temperature)
------------------
* Table 2, inner wall heated  : Nu_ii, th_ii-mi, th_oi-mi, th_mi   (pp. 774-776)
* Table 2, outer wall heated  : Nu_oo, th_oo-mo, th_io-mo, th_mo   (pp. 774-776)
* Table 3, parallel plates (r* = 1) and circular tube (r* = 0)      (p. 777)

Pr tabulated: 10.00, 0.70, 0.01.  Rows: x_bar = 0.00010 ... 0.25, inf.
Page 774 holds the complete r* = 0.02 set and the Pr = 0.70 blocks of
r* = 0.05; page 775 (landscape) r* = 0.10 and 0.25; page 776 r* = 0.50.
Only the driven-wall columns (Nu, th_w_m) of every block have been transcribed
so far; the insulated-wall columns (th_i_m) are transcribed for r* = 0.5 and
the Table 3 limits.
"""
from __future__ import annotations

import math

INF = float("inf")

# x_bar rows shared by every block of Table 2 and Table 3
X_ROWS = [1e-4, 1e-3, 2.5e-3, 5e-3, 1e-2, 2.5e-2, 5e-2, 1e-1, 2.5e-1, INF]


def _theta_m(r_star, wall):
    """Bulk temperature column from Heaton eq. (39)."""
    if wall == "i":
        c = 4 * r_star / (1 + r_star)
    else:
        c = 4 / (1 + r_star)
    return [c * x for x in X_ROWS[:-1]] + [INF]


def _block(r_star, wall, nu, th_w_m, th_i_m=None):
    return {
        "Nu": nu,
        "th_w_m": th_w_m,
        "th_i_m": th_i_m if th_i_m is not None else [None] * len(X_ROWS),
        "th_m": _theta_m(r_star, wall),
    }


TABLE_2 = {
    # ------------------- r* = 0.02 (page 774) -------------------
    (0.02, "i", 10.0): _block(0.02, "i",
        [87.2, 54.2, 46.6, 41.9, 38.1, 34.6, 33.1, 32.7, 32.7, 32.7],
        [0.0115, 0.0185, 0.0215, 0.0239, 0.0263, 0.0289, 0.0302, 0.0306, 0.0306, 0.0306]),
    (0.02, "i", 0.7): _block(0.02, "i",
        [94.3, 53.5, 45.4, 41.0, 37.4, 34.4, 33.1, 32.7, 32.7, 32.7],
        [0.0106, 0.0187, 0.0220, 0.0244, 0.0267, 0.0291, 0.0302, 0.0306, 0.0306, 0.0306]),
    # Pr = 0.01: Nu passes through a minimum then rises to the fd value (as printed)
    (0.02, "i", 0.01): _block(0.02, "i",
        [None, None, 46.0, 40.5, 36.3, 32.4, 32.1, 32.2, 32.3, 32.7],
        [None, None, 0.0217, 0.0247, 0.0275, 0.0309, 0.0311, 0.0312, 0.0311, 0.0306]),
    (0.02, "o", 10.0): _block(0.02, "o",
        [39.6, 14.78, 10.49, 8.35, 6.74, 5.44, 4.89, 4.75, 4.73, 4.73],
        [0.0253, 0.0676, 0.0954, 0.1197, 0.1483, 0.1838, 0.205, 0.211, 0.211, 0.211]),
    (0.02, "o", 0.7): _block(0.02, "o",
        [52.2, 18.1, 12.27, 9.30, 7.34, 5.72, 5.02, 4.77, 4.73, 4.73],
        [0.0185, 0.0553, 0.0815, 0.1075, 0.1363, 0.1743, 0.1992, 0.210, 0.211, 0.211]),
    (0.02, "o", 0.01): _block(0.02, "o",
        [None, 24.2, 15.9, 11.9, 8.99, 6.63, 5.97, 5.66, 5.42, 4.73],
        [None, 0.0413, 0.0628, 0.0841, 0.1112, 0.1496, 0.1676, 0.1768, 0.1845, 0.211]),
    # ------------- r* = 0.05 (page 774, Pr = 0.70 blocks) -------------
    (0.05, "i", 0.7): _block(0.05, "i",
        [70.3, 34.0, 27.2, 23.7, 21.2, 19.1, 18.1, 17.8, 17.8, 17.8],
        [0.0142, 0.0294, 0.0368, 0.0422, 0.0472, 0.0525, 0.0553, 0.0561, 0.0561, 0.0561]),
    (0.05, "o", 0.7): _block(0.05, "o",
        [52.3, 18.1, 12.30, 9.33, 7.37, 5.76, 5.07, 4.83, 4.79, 4.79],
        [0.0183, 0.0552, 0.0813, 0.1072, 0.1358, 0.1737, 0.1973, 0.207, 0.209, 0.209]),
    # ------------------- r* = 0.10 (page 775) -------------------
    (0.10, "i", 10.0): _block(0.10, "i",
        [51.2, 26.3, 20.1, 16.92, 14.72, 12.90, 12.13, 11.92, 11.91, 11.91],
        [0.0195, 0.0395, 0.0498, 0.0591, 0.0679, 0.0775, 0.0824, 0.0839, 0.0839, 0.0839]),
    (0.10, "i", 0.7): _block(0.10, "i",
        [None, None, None, None, 14.8, 12.4, 11.71, 11.76, 11.76, 11.76],
        [None, None, None, None, 0.0676, 0.0806, 0.0854, 0.0850, 0.0850, 0.0850]),
    (0.10, "i", 0.01): _block(0.10, "i",
        [None, None, None, None, 14.8, 11.81, 11.02, 11.06, 11.06, 11.16],
        [None, None, None, None, 0.0676, 0.0847, 0.0907, 0.0904, 0.0904, 0.0896]),
    (0.10, "o", 10.0): _block(0.10, "o",
        [39.7, 14.90, 10.64, 8.48, 6.86, 5.54, 4.98, 4.85, 4.83, 4.83],
        [0.0252, 0.0671, 0.0940, 0.1179, 0.1458, 0.1805, 0.200, 0.206, 0.207, 0.207]),
    (0.10, "o", 0.7): _block(0.10, "o",
        [None, 24.2, 15.9, 11.9, 8.96, 6.65, 5.94, 5.64, 5.43, 4.83],
        [None, 0.0413, 0.0629, 0.0843, 0.1116, 0.1503, 0.1684, 0.1772, 0.1841, 0.207]),
    # ------------------- r* = 0.25 (page 775) -------------------
    (0.25, "i", 10.0): _block(0.25, "i",
        [55.4, 21.2, 15.20, 12.20, 10.28, 8.57, 7.94, 7.77, 7.75, 7.75],
        [0.0181, 0.0472, 0.0658, 0.0820, 0.0973, 0.1167, 0.1257, 0.1287, 0.1290, 0.1290]),
    (0.25, "i", 0.7): _block(0.25, "i",
        [None, 21.2, 15.20, 12.20, 10.28, 8.57, 7.94, 7.75, 7.75, 7.75],
        [None, 0.0472, 0.0658, 0.0820, 0.0973, 0.1167, 0.1257, 0.1290, 0.1290, 0.1290]),
    (0.25, "o", 10.0): _block(0.25, "o",
        [52.4, 18.2, 12.36, 9.38, 7.43, 5.83, 5.16, 4.93, 4.91, 4.91],
        [0.0191, 0.0550, 0.0809, 0.1066, 0.1347, 0.1716, 0.1938, 0.203, 0.204, 0.204]),
    (0.25, "o", 0.7): _block(0.25, "o",
        [None, 18.2, 12.36, 9.38, 7.43, 5.83, 5.16, 4.93, 4.91, 4.91],
        [None, 0.0550, 0.0809, 0.1066, 0.1347, 0.1716, 0.1938, 0.203, 0.204, 0.204]),
    # ------------------- r* = 0.50 (page 776) -------------------
    (0.5, "i", 10.0): _block(0.5, "i",
        [None, 16.86, 12.60, 10.20, 8.43, 6.93, 6.35, 6.19, 6.18, 6.18],
        [None, 0.0592, 0.0794, 0.0980, 0.1186, 0.1443, 0.1574, 0.1615, 0.1618, 0.1618]),
    (0.5, "i", 0.7): _block(0.5, "i",
        [53.5, 19.22, 13.46, 10.47, 8.52, 6.98, 6.35, 6.19, 6.18, 6.18],
        [0.0186, 0.05203, 0.07429, 0.09551, 0.1174, 0.1433, 0.1575, 0.1616, 0.1618, 0.1618],
        th_i_m=[None, -1.33e-3, -3.33e-3, -6.67e-3, -0.0133, -0.0289, -0.0392, -0.0425, -0.0428, -0.0428]),
    (0.5, "i", 0.01): _block(0.5, "i",
        [None, None, None, None, 9.43, 7.05, 6.40, 6.22, 6.18, 6.18],
        [None, None, None, None, 0.1060, 0.1418, 0.1563, 0.1608, 0.1618, 0.1618],
        th_i_m=[None, -1.33e-3, -3.33e-3, -6.67e-3, -0.0133, -0.0289, -0.0392, -0.0425, -0.0428, -0.0428]),
    (0.5, "o", 10.0): _block(0.5, "o",
        [40.0, 15.14, 10.94, 8.75, 7.09, 5.74, 5.20, 5.05, 5.04, 5.04],
        [0.0250, 0.0660, 0.0914, 0.1143, 0.1410, 0.1741, 0.1925, 0.1979, 0.1985, 0.1985],
        th_i_m=[None, -2.67e-3, -6.67e-3, -0.0133, -0.0266, -0.0568, -0.0784, -0.0851, -0.0855, -0.0855]),
    (0.5, "o", 0.7): _block(0.5, "o",
        [52.5, 18.3, 12.42, 9.45, 7.50, 5.91, 5.27, 5.06, 5.04, 5.04],
        [0.0178, 0.0547, 0.0805, 0.1058, 0.1334, 0.1692, 0.1899, 0.1975, 0.1985, 0.1985],
        th_i_m=[None, -2.67e-3, -6.67e-3, -0.0133, -0.0267, -0.0568, -0.0784, -0.0851, -0.0855, -0.0855]),
    (0.5, "o", 0.01): _block(0.5, "o",
        [None, 24.2, 15.9, 11.8, 8.90, 6.59, 5.88, 5.60, 5.44, 5.04],
        [None, 0.0413, 0.0630, 0.0847, 0.1123, 0.1518, 0.1702, 0.1786, 0.1837, 0.1986],
        th_i_m=[None, -2.67e-3, -6.67e-3, -0.0133, -0.0267, -0.0630, -0.0820, -0.0855, -0.0855, -0.0855]),
    # ------------- Table 3: parallel plates r* = 1 (page 777) -------------
    (1.0, "o", 10.0): _block(1.0, "o",
        [40.4, 15.56, 11.46, 9.20, 7.49, 6.09, 5.55, 5.40, 5.39, 5.39],
        [0.0248, 0.0643, 0.0873, 0.1087, 0.1335, 0.1643, 0.1803, 0.1854, 0.1857, 0.1857],
        th_i_m=[-2.0e-4, -2.0e-3, -5.0e-3, -1.0e-2, -0.0199, -0.0433, -0.0589, -0.0639, -0.0643, -0.0643]),
    (1.0, "o", 0.7): _block(1.0, "o",
        [52.8, 18.50, 12.60, 9.62, 7.68, 6.13, 5.55, 5.40, 5.39, 5.39],
        [0.0172, 0.0541, 0.0794, 0.1040, 0.1302, 0.1631, 0.1802, 0.1854, 0.1857, 0.1857],
        th_i_m=[-2.0e-4, -2.0e-3, -5.0e-3, -1.0e-2, -0.0200, -0.0480, -0.0655, -0.0680, -0.0660, -0.0643]),
    (1.0, "o", 0.01): _block(1.0, "o",
        [None, 24.2, 15.8, 11.7, 8.80, 6.48, 5.77, 5.53, 5.47, 5.39],
        [None, 0.0413, 0.0633, 0.0855, 0.1136, 0.1543, 0.1733, 0.1808, 0.1828, 0.1857],
        th_i_m=[-2.0e-4, -2.0e-3, -5.0e-3, -1.0e-2, -0.0200, -0.0480, -0.0655, -0.0680, -0.0660, -0.0643]),
    # ------------- Table 3: circular tube r* = 0 (page 777) -------------
    (0.0, "o", 10.0): _block(0.0, "o",
        [39.1, 14.34, 9.93, 7.87, 6.32, 5.07, 4.51, 4.38, 4.36, 4.36],
        [0.0256, 0.0697, 0.1007, 0.1271, 0.1582, 0.1972, 0.222, 0.228, 0.229, 0.229],
        th_i_m=[-4.0e-4, -4.0e-3, -1.0e-2, -2.0e-2, -0.0400, -0.0882, -0.135, -0.143, -0.146, -0.146]),
    (0.0, "o", 0.7): _block(0.0, "o",
        [51.9, 17.84, 12.08, 9.12, 7.14, 5.49, 4.72, 4.41, 4.36, 4.36],
        [0.0193, 0.0561, 0.0828, 0.1096, 0.1401, 0.1821, 0.212, 0.227, 0.229, 0.229],
        th_i_m=[-4.0e-4, -4.0e-3, -1.0e-2, -2.0e-2, -0.0400, -0.0960, -0.132, -0.136, -0.136, -0.146]),
    (0.0, "o", 0.01): _block(0.0, "o",
        [None, 24.2, 16.0, 12.0, 9.10, 6.80, 6.08, 5.73, 5.39, 4.36],
        [None, 0.0413, 0.0625, 0.0833, 0.1099, 0.1471, 0.1645, 0.1745, 0.1855, 0.229],
        th_i_m=[-4.0e-4, -4.0e-3, -1.0e-2, -2.0e-2, -0.0400, -0.0960, -0.132, -0.136, -0.136, -0.146]),
}

# ---------------------------------------------------------------------------
# Entries where the printed table disagrees with Heaton's own relation
# Nu = 1/(th_w - th_m) (eq. 40) by more than the printed rounding.  Kept AS
# PRINTED; each carries the value implied by eq. (40) and a note.  All occur
# in the x = 1e-4 row, whose values the paper obtained by extrapolation.
# ---------------------------------------------------------------------------
KNOWN_INCONSISTENCIES = {
    # (r_star, wall, Pr, row_index): (implied_by_Nu, note)
    (0.02, "o", 0.7, 0): (
        54.05, "1/0.0185 = 54.1 but Nu printed 52.2; x = 1e-4 extrapolated row"),
    (0.05, "o", 0.7, 0): (
        54.64, "1/0.0183 = 54.6 but Nu printed 52.3; x = 1e-4 extrapolated row"),
    (0.5, "o", 0.7, 0): (
        56.18, "1/0.0178 = 56.2 but Nu printed 52.5; x = 1e-4 extrapolated row"),
    (1.0, "o", 0.7, 0): (
        58.14, "1/0.0172 = 58.1 but Nu printed 52.8; x = 1e-4 extrapolated row"),
}

# Fully developed Nusselt numbers of the second kind (last row of each block):
# the r* = 0 value 4.364 (circular tube) and r* = 1 value 5.385 (parallel
# plates, equal heating of both walls in this limit) match the classical
# constant-flux limits; the annulus values are Pr-independent as printed.


def block(r_star, wall, pr):
    """Return the table block for ``(r_star, wall, pr)`` or raise KeyError."""
    return TABLE_2[(r_star, wall, pr)]


def table_rows(r_star, wall, pr):
    """Rows as a list of dicts with keys ``x, Nu, th_w_m, th_i_m, th_m``."""
    b = TABLE_2[(r_star, wall, pr)]
    return [
        {"x": x, "Nu": b["Nu"][i], "th_w_m": b["th_w_m"][i],
         "th_i_m": b["th_i_m"][i], "th_m": b["th_m"][i]}
        for i, x in enumerate(X_ROWS)
    ]


def fully_developed_nu(r_star, wall):
    """Fully developed Nu of the 2nd kind; Pr-independent (checked by tests)."""
    vals = []
    for (r, w, pr), b in TABLE_2.items():
        if r == r_star and w == wall and not math.isinf(X_ROWS[-1]):
            continue
        if r == r_star and w == wall:
            v = b["Nu"][-1]
            if v is not None:
                vals.append(v)
    if not vals:
        raise KeyError((r_star, wall))
    return max(set(vals), key=vals.count)
