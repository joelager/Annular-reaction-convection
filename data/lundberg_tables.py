"""Reference values transcribed from Lundberg, McCuen & Reynolds (1963).

Int. J. Heat Mass Transfer 6, 495-529.

Transcribed by eye from page images rendered from ``Literature/Lundberg 1963.pdf``
(the PDF's OCR text layer garbles many digits, so it was NOT used for numbers).

Conventions
-----------
* ``r_star`` = r_i / r_o, ``x`` = x_bar = (z/D_h)/(Re*Pr).
* ``None`` marks an entry printed as a dash in the paper.
* ``INF`` marks the row printed as x_bar = infinity (fully developed values).
* "0.0_3 3921" in the paper (subscript-3 notation) means 0.0003921; it is written
  here as 3.921e-4.
* Values are stored exactly as printed, EXCEPT the entries listed in
  ``PAPER_MISPRINTS`` where the evidence is decisive (monotonic ordering or an
  exact digit-for-digit product check); there the CORRECTED value is stored and
  the printed value is recorded with the reason.
* Entries where the paper disagrees with its own definitions are stored AS
  PRINTED and listed in ``KNOWN_INCONSISTENCIES``, each with the verdict of the
  independent SciPy solution (``LundbergAnalytical``, Step B).  They are
  excluded from the self-consistency tests.

Tables transcribed
------------------
* Table 2  : eigenvalues, first kind              (page 499)
* Table 4  : eigenvalues, third (inner step) / fourth (outer heated)   (page 501)
* Table 5  : eigenvalues, third (outer step) / fourth (inner heated)   (page 502)
* Table 11 : first kind, temperature step at the inner wall            (pp. 506-507)
* Table 18 : fourth kind, outer wall heated                            (page 521)

NOT transcribed (not needed for Phase 1 targets): Tables 1, 3, 6-10,
12-17 and the eigen-constant columns of Tables 2-5.
"""

INF = float("inf")

# ---------------------------------------------------------------------------
# Suspected misprints in the paper, found by internal consistency checks
# ---------------------------------------------------------------------------
PAPER_MISPRINTS = {
    # (table, r_star, row_key, column): (printed, corrected, reason)
    ("T11", 0.5, 0.1, "Phi_oi"): (
        -0.1315, -1.315,
        "decimal point slip; Nu_oi*theta_mi = 3.372*0.3901 = 1.315"),
    ("T11", 0.5, 0.25, "Phi_oi"): (
        -0.1441, -1.441,
        "decimal point slip; Nu_oi*theta_mi = 3.517*0.4097 = 1.441"),
    ("T11", 0.5, INF, "Phi_oi"): (
        -0.1442, -1.442,
        "decimal point slip; Nu_oi*theta_mi = 3.518*0.4099 = 1.442"),
    ("T18", 0.02, 0.05, "x"): (
        0.5, 0.05,
        "x_bar printed as '0.5' between 0.025 and 0.1; must be 0.05"),
}

# Printed values that contradict the paper's own relations, left AS PRINTED.
# (table, r_star, row_key, column): note.  row_key is n for eigenvalue tables
# and x_bar for Tables 11 and 18.  column "*" = the whole row.
# None of these rows are Phase 1 validation targets (targets: Table 11 r*=0.25;
# Table 18 r*=0.1, 0.25, 0.5; eigenvalues for r*=0.1, 0.25, 0.5).
KNOWN_INCONSISTENCIES = {
    ("T2", 0.02, 2, "lam_sq"):
        "printed lambda=16.99 -> lambda^2=288.7, but 228.8 is printed. "
        "VERDICT (SciPy): lambda^2 = 288.77, so lambda^2 is the misprint.",
    ("T2", 0.05, 3, "lam_sq"):
        "printed lambda=23.62 -> lambda^2=557.9, but 538.3 is printed. "
        "VERDICT (SciPy): lambda^2 = 558.3, so lambda^2 is the misprint.",
    ("T4", 0.02, 0, "lam"):
        "printed lambda^2=2.536 -> lambda=1.5925, but 1.529 is printed. "
        "VERDICT (SciPy): lambda^2 = 2.536 is right, so lambda is the misprint (1.592).",
    ("T11", 0.1, 0.01, "Nu_oi"):
        "printed Nu_oi=0.0641 but -Phi_oi/theta_mi = 0.00303/0.0613 = 0.0494. "
        "VERDICT (SciPy): Phi_oi = -0.003927 and Nu_oi = 0.06405, so Nu_oi is "
        "right and the printed Phi_oi (-0.00303) is the misprint.",
    ("T18", 0.02, 0.0001, "Nu_oo"): "Nu_oo disagrees with 1/(theta_oo-theta_mo) for r*=0.02, x<=0.05",
    ("T18", 0.02, 0.001, "Nu_oo"): "see above",
    ("T18", 0.02, 0.0025, "Nu_oo"): "see above",
    ("T18", 0.02, 0.005, "Nu_oo"): "see above",
    ("T18", 0.02, 0.01, "Nu_oo"): "see above",
    ("T18", 0.02, 0.025, "Nu_oo"): "see above",
    ("T18", 0.02, 0.05, "Nu_oo"): "see above (1.6% off)",
    ("T18", 0.02, 0.025, "Nu_io"): "Nu_io=6.34 vs -Phi_io/theta_mo = 6.76",
    ("T18", 0.02, 0.05, "Nu_io"): "Nu_io=15.12 vs -Phi_io/theta_mo = 15.37",
    ("T18", 0.02, 0.005, "theta_mo"):
        "printed 0.01907; 4x/(1+r*) = 0.01961. VERDICT (SciPy): 0.019608, misprint.",
    ("T18", 0.05, 0.01, "theta_mo"):
        "printed 0.03750; 4x/(1+r*) = 0.03810. VERDICT (SciPy): 0.038094, misprint.",
}
# Note on r* = 0.02 and 0.05 (not Phase 1 targets): the SciPy solution differs
# from Table 18 by up to ~14-23 % at small x_bar for r* = 0.02 and a few % for
# r* = 0.05.  Lundberg states that for small r* the high-mode constants were
# only extrapolated (graphically / WKBJ) and are good to only 1-5 %, worse for
# the inner wall.  The SciPy solution satisfies the exact heat balance
# theta_m = 4x/(1+r*) at small x, so it is taken as the more reliable.
# Also: Table 18, r* = 0.1, x = inf prints Nu_oo = 3.111 while its own
# theta_oo and theta_mo give 1/(1.2792-0.9561) = 3.095 (SciPy: 3.0953, 0.5 %).

# ---------------------------------------------------------------------------
# Eigenvalues.  {r_star: [(lambda_n, lambda_n^2) for n = 0..3]}
# ---------------------------------------------------------------------------

# Table 2: first kind.  R(r*) = 0, R(1) = 0  (Dirichlet / Dirichlet)
TABLE2_EIGEN_FIRST_KIND = {
    0.02: [(4.748, 22.54), (10.87, 118.2), (16.99, 228.8), (23.10, 533.8)],
    0.05: [(4.939, 24.39), (11.18, 125.0), (17.40, 303.0), (23.62, 538.3)],
    0.1:  [(5.105, 26.06), (11.43, 130.7), (17.75, 315.3), (24.07, 579.4)],
    0.25: [(5.323, 28.33), (11.75, 138.2), (18.19, 331.0), (24.63, 606.6)],
    0.5:  [(5.445, 29.65), (11.93, 142.3), (18.43, 339.6), (24.93, 621.6)],
    1.0:  [(5.492, 30.16), (11.99, 143.8), (18.51, 342.9), (25.04, 627.3)],
}

# Table 4: (lambda_n)_i^(3) = (lambda_n)_o^(4)
#   fourth kind, OUTER wall heated:  R(r*) = 0, R'(1) = 0  (Dirichlet inner / Neumann outer)
TABLE4_EIGEN_DIRICHLET_INNER_NEUMANN_OUTER = {
    0.02: [(1.529, 2.536), (8.455, 71.50), (14.70, 216.2), (20.87, 435.6)],
    0.05: [(1.823, 3.325), (8.734, 76.29), (15.08, 227.6), (21.36, 456.4)],
    0.1:  [(2.050, 4.203), (8.978, 80.60), (15.41, 237.6), (21.78, 474.5)],
    0.25: [(2.428, 5.896), (9.310, 86.69), (15.84, 251.0), (22.32, 498.4)],
    0.5:  [(2.766, 7.650), (9.535, 90.92), (16.10, 259.3), (22.64, 512.6)],
    1.0:  [(3.117, 9.721), (9.714, 94.36), (16.26, 264.6), (22.81, 520.3)],
}

# Table 5: (lambda_n)_i^(4) = (lambda_n)_o^(3)
#   fourth kind, INNER wall heated:  R'(r*) = 0, R(1) = 0  (Neumann inner / Dirichlet outer)
TABLE5_EIGEN_NEUMANN_INNER_DIRICHLET_OUTER = {
    0.0:  [(3.824, 14.62), (9.445, 89.21), (15.09, 227.8), (20.74, 430.4)],
    0.02: [(3.957, 15.66), (9.947, 98.94), (15.97, 255.3), (22.02, 485.0)],
    0.05: [(3.931, 15.45), (9.991, 99.82), (16.11, 259.7), (22.26, 495.5)],
    0.1:  [(3.867, 14.95), (9.994, 99.88), (16.20, 262.7), (22.45, 504.2)],
    0.25: [(3.680, 13.54), (9.936, 98.74), (16.30, 265.7), (22.69, 515.1)],
    0.5:  [(3.436, 11.81), (9.845, 96.93), (16.32, 266.5), (22.81, 520.6)],
    1.0:  [(3.117, 9.721), (9.714, 94.36), (16.26, 264.6), (22.81, 520.3)],
}

# ---------------------------------------------------------------------------
# Table 11: first kind, temperature step at the inner wall  I(T_w, T_e)
# Row: (x, Phi_ii, Phi_oi, theta_mi, Nu_ii, Nu_oi)
# ---------------------------------------------------------------------------
TABLE11_COLUMNS = ("x", "Phi_ii", "Phi_oi", "theta_mi", "Nu_ii", "Nu_oi")

TABLE11_FIRST_KIND_INNER_STEP = {
    0.02: [
        (0.0001, 78.5,  None,     0.0011,   78.6,  None),
        (0.001,  50.87, None,     0.00523,  51.2,  None),
        (0.0025, 43.77, None,     0.01070,  44.20, None),
        (0.005,  39.28, None,     0.01877,  40.03, None),
        (0.01,   35.47, -0.00143, 0.03332,  36.70, 0.0430),
        (0.025,  31.20, -0.06959, 0.07048,  33.57, 0.9873),
        (0.05,   28.38, -0.2408,  0.1129,   31.99, 2.132),
        (0.1,    26.12, -0.4162,  0.1514,   30.78, 2.747),
        (0.25,   25.08, -0.4981,  0.1693,   30.20, 2.941),
        (INF,    25.05, -0.5010,  0.1699,   30.18, 2.947),
    ],
    0.05: [
        (0.0001, 52.0,  None,     0.0014,   52.1,  None),
        (0.001,  30.44, None,     0.0076,   30.67, None),
        (0.0025, 25.19, None,     0.01539,  25.59, None),
        (0.005,  22.03, None,     0.02652,  22.63, None),
        (0.01,   19.39, -0.00247, 0.04606,  20.33, 0.0536),
        (0.025,  16.52, -0.1018,  0.09426,  18.24, 1.080),
        (0.05,   14.67, -0.3290,  0.1468,   17.19, 2.241),
        (0.1,    13.26, -0.5437,  0.1914,   16.40, 2.840),
        (0.25,   12.70, -0.6319,  0.2096,   16.06, 3.014),
        (INF,    12.68, -0.6342,  0.2100,   16.05, 3.018),
    ],
    0.1: [
        (0.0001, 40.4,   None,     0.0022,  40.4,  None),
        (0.001,  21.95,  None,     0.0110,  22.19, None),
        (0.0025, 17.62,  None,     0.0215,  18.01, None),
        (0.005,  15.04,  None,     0.0362,  15.60, None),
        (0.01,   12.918, -0.00303, 0.0613,  13.76, 0.0641),
        (0.025,  10.651, -0.1409,  0.1212,  12.12, 1.162),
        (0.05,   9.227,  -0.4306,  0.1838,  11.30, 2.342),
        (0.1,    8.198,  -0.6860,  0.2338,  10.70, 2.933),
        (0.25,   7.824,  -0.7798,  0.2521,  10.46, 3.092),
        (INF,    7.817,  -0.7817,  0.2525,  10.45, 3.095),
    ],
    0.25: [
        (0.0001, 31.9,  None,     0.0038,  32.1,  None),
        (0.001,  15.84, None,     0.0183,  16.1,  None),
        (0.0025, 12.14, None,     0.0346,  12.57, None),
        (0.005,  9.978, None,     0.0564,  10.57, None),
        (0.01,   8.238, -0.00763, 0.0923,  9.075, 0.0827),
        (0.025,  6.421, -0.2242,  0.1735,  7.769, 1.292),
        (0.05,   5.314, -0.6398,  0.2533,  7.118, 2.525),
        (0.1,    4.566, -0.9744,  0.3123,  6.640, 3.120),
        (0.25,   4.331, -1.080,   0.3309,  6.473, 3.265),
        (INF,    4.328, -1.082,   0.3312,  6.471, 3.267),
    ],
    0.5: [
        (0.0001, 28.3,  None,    0.0058,  28.5,  None),
        (0.001,  13.34, None,    0.0266,  13.70, None),
        (0.0025, 9.916, None,    0.0492,  10.43, None),
        (0.005,  7.930, None,    0.0784,  8.605, None),
        (0.01,   6.340, -0.0116, 0.1251,  7.247, 0.0928),
        (0.025,  4.697, -0.3212, 0.2267,  6.074, 1.417),
        (0.05,   3.713, -0.8845, 0.3225,  5.481, 2.742),
        (0.1,    3.072, -1.315,  0.3901,  5.038, 3.372),   # misprint corrected
        (0.25,   2.887, -1.441,  0.4097,  4.892, 3.517),   # misprint corrected
        (INF,    2.885, -1.442,  0.4099,  4.890, 3.518),   # misprint corrected
    ],
    1.0: [
        (0.00025, 19.1,  None,    0.0145, 19.4,  None),
        (0.0025,  8.64,  None,    0.0660, 9.25,  None),
        (0.01,    5.242, -0.0170, 0.1624, 6.259, 0.105),
        (0.025,   3.687, -0.4571, 0.2858, 5.163, 1.599),
        (0.05,    2.761, -1.242,  0.3992, 4.597, 3.111),
        (0.075,   2.357, -1.642,  0.4526, 4.306, 3.629),
        (0.10,    2.168, -1.831,  0.4777, 4.151, 3.834),
        (0.250,   2.001, -1.998,  0.4997, 4.001, 3.998),
        (INF,     2.000, -2.000,  0.5000, 4.000, 4.000),
    ],
}

# ---------------------------------------------------------------------------
# Table 18: fourth kind, outer wall heated  O(q_w, T_e)
#   inner wall held at the entrance temperature, outer wall carries the step in
#   heat flux (Phi_oo = 1 by normalisation).
# Row: (x, theta_oo, Phi_io, theta_mo, Nu_oo, Nu_io)
# ---------------------------------------------------------------------------
TABLE18_COLUMNS = ("x", "theta_oo", "Phi_io", "theta_mo", "Nu_oo", "Nu_io")

TABLE18_FOURTH_KIND_OUTER_HEATED = {
    0.02: [
        (0.0001, 0.0375, None,    3.921e-4, 33.2,  None),
        (0.001,  0.08053, None,   0.003921, 14.37, None),
        (0.0025, 0.1123, None,    0.009803, 10.47, None),
        (0.005,  0.1463, None,    0.01907,  8.357, None),
        (0.01,   0.1930, None,    0.03921,  6.808, None),
        (0.025,  0.2867, -0.663,  0.09803,  5.489, 6.34),
        (0.05,   0.4017, -3.013,  0.1960,   4.937, 15.12),   # x printed '0.5' (misprint)
        (0.1,    0.5934, -8.482,  0.3726,   4.529, 22.76),
        (0.25,   1.0373, -21.617, 0.7789,   3.871, 27.75),
        (INF,    1.9959, -50.000, 1.656,    2.947, 30.18),
    ],
    0.05: [
        (0.0001, 0.0366, None,    3.809e-4, 27.2,  None),
        (0.001,  0.0794, None,    0.003809, 13.1,  None),
        (0.0025, 0.1108, None,    0.009523, 9.817, None),
        (0.005,  0.1442, None,    0.01904,  7.950, None),
        (0.01,   0.1901, None,    0.03750,  6.552, None),
        (0.025,  0.2817, -0.286,  0.09438,  5.337, 3.03),
        (0.05,   0.3934, -1.549,  0.1854,   4.807, 8.355),
        (0.1,    0.5760, -4.326,  0.3477,   4.379, 12.44),
        (0.25,   0.9691, -10.482, 0.7003,   3.720, 14.96),
        (INF,    1.5767, -20.000, 1.2455,   3.018, 16.05),
    ],
    0.1: [
        (0.0001, 0.0355, None,    3.636e-4, 28.3,  None),
        (0.001,  0.0782, None,    0.003636, 13.4,  None),
        (0.0025, 0.1091, None,    0.009090, 9.984, None),
        (0.005,  0.1419, None,    0.01818,  8.074, None),
        (0.01,   0.1867, None,    0.03625,  6.646, None),
        (0.025,  0.2755, -0.2029, 0.09040,  5.401, 2.244),
        (0.05,   0.3827, -1.010,  0.1760,   4.835, 5.738),
        (0.1,    0.5536, -2.690,  0.3237,   4.349, 8.309),
        (0.25,   0.8930, -6.108,  0.6195,   3.656, 9.860),
        (INF,    1.2792, -10.000, 0.9561,   3.111, 10.45),
    ],
    0.25: [
        (0.0001, 0.0336, None,    3.200e-4, 30.0,  None),
        (0.001,  0.0758, None,    0.003200, 13.8,  None),
        (0.0025, 0.1056, None,    0.008000, 10.24, None),
        (0.005,  0.1369, None,    0.01600,  8.27,  None),
        (0.01,   0.1790, None,    0.03198,  6.801, None),
        (0.025,  0.2611, -0.1269, 0.07941,  5.504, 1.598),
        (0.05,   0.3574, -0.5796, 0.1525,   4.879, 3.800),
        (0.1,    0.5027, -1.444,  0.2713,   4.320, 5.322),
        (0.25,   0.7501, -2.944,  0.4749,   3.632, 6.200),
        (INF,    0.9242, -4.000,  0.6181,   3.267, 6.471),
    ],
    0.5: [
        (0.0001, 0.0322, None,    2.666e-4, 31.2,  None),
        (0.001,  0.0729, None,    0.002666, 14.2,  None),
        (0.0025, 0.1012, None,    0.006666, 10.56, None),
        (0.005,  0.1303, None,    0.01333,  8.539, None),
        (0.01,   0.1689, None,    0.02654,  7.020, None),
        (0.025,  0.2423, -0.0869, 0.06588,  5.667, 1.320),
        (0.05,   0.3251, -0.3761, 0.1249,   4.995, 3.010),
        (0.1,    0.4425, -0.8881, 0.2151,   4.398, 4.127),
        (0.25,   0.6136, -1.647,  0.3474,   3.757, 4.740),
        (INF,    0.6931, -2.000,  0.4089,   3.518, 4.890),
    ],
}


# ---------------------------------------------------------------------------
# Convenience accessors
# ---------------------------------------------------------------------------
def table_rows(table, r_star):
    """Return ``table[r_star]`` as a list of dicts keyed by the column names."""
    if table is TABLE11_FIRST_KIND_INNER_STEP:
        cols = TABLE11_COLUMNS
    elif table is TABLE18_FOURTH_KIND_OUTER_HEATED:
        cols = TABLE18_COLUMNS
    else:
        raise ValueError("table_rows only supports Table 11 and Table 18 dictionaries")
    return [dict(zip(cols, row)) for row in table[r_star]]
