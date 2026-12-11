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
    ("T12", 0.02, 0.1, "Phi_oo"): (
        8.346, 0.8346,
        "decimal point slip; Nu_oo*(1-theta_mo) = 3.439*0.2427 = 0.8347"),
    ("T12", 0.02, 0.25, "Phi_oo"): (
        5.123, 0.5123,
        "decimal point slip; Nu_oo*(1-theta_mo) = 2.971*0.1725 = 0.5125"),
    ("T12", 0.02, INF, "Phi_oo"): (
        5.010, 0.5010,
        "decimal point slip; Nu_oo*(1-theta_mo) = 2.947*0.1700 = 0.5010"),
    ("T12", 0.25, 0.0025, "Nu_oo"): (
        1.300, 8.300,
        "printed '1.300'; Phi_oo/(1-theta_mo) = 7.514/0.905 = 8.303 (and 7.862, 6.341 on neighbouring rows)"),
    ("T12", 0.1, 0.05, "theta_mo"): (
        0.5148, 0.575,
        "printed '0.5148'; 1 - Phi_oo/Nu_oo = 1 - 1.669/3.927 = 0.5750 (neighbours 0.4148, 0.7005)"),
    ("T17", 0.25, 0.1, "theta_mi"): (
        0.05780, 0.05575,
        "digit slip; theta_ii - 1/Nu_ii = 0.1978 - 1/7.040 = 0.05575 (neighbours 0.03572, 0.07380)"),
    ("T12", 0.5, 0.1, "x"): (
        0.01, 0.1,
        "x_bar printed as '0.01' between 0.05 and 0.25; must be 0.1"),
    ("T17", 0.05, 0.025, "x"): (
        0.25, 0.025,
        "x_bar printed as '0.25' between 0.01 and 0.05 (and 0.25 appears again two rows later); must be 0.025"),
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
    ("T11", 0.1, 0.01, "Phi_oi"):
        "printed -0.00303 but Nu_oi*theta_mi = 0.0641*0.0613 = 0.00393. "
        "VERDICT (SciPy): Phi_oi = -0.003927 and Nu_oi = 0.06405, so the printed Nu_oi is "
        "right and the printed Phi_oi is the misprint.",
    ("T12", 0.25, 0.005, "theta_mo"):
        "printed 0.144, but 1 - Phi_oo/Nu_oo = 1 - 5.717/6.698 = 0.1465. "
        "VERDICT (SciPy): theta_mo = 0.1466, so the printed 0.144 is a misprint.",
    ("T12", 0.5, 0.025, "Nu_io"):
        "printed 1.835, but -Phi_io/theta_mo = 0.6424/0.3407 = 1.886. "
        "VERDICT (SciPy): Nu_io = 1.884, so the printed 1.835 is a digit slip; kept as printed.",
    ("T12", 0.02, 0.01, "Nu_io"):
        "printed Nu_io = 0.467 but -Phi_io/theta_mo = 0.146/0.2566 = 0.569. SciPy gives Phi_io = -0.0710, "
        "Nu_io = 0.277: neither printed value is confirmed (exponentially small quantity at small r*, "
        "Lundberg quotes 1-5 % at best); kept as printed.",
    ("T12", 0.25, 0.01, "Phi_io"):
        "printed -0.9292, but Nu_io*theta_mo = 0.1301*0.225 = 0.0293 (the row below is -0.8961 at x=0.025). "
        "VERDICT (SciPy): Phi_io = -0.0296, so the printed value is a misprint (digits '0.0293' garbled); "
        "kept as printed.",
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
# Table 12: first kind, temperature step at the OUTER wall  O(T_w, T_e)
#   outer wall at theta = 1, inner wall and inlet at theta = 0.
# Row: (x, Phi_oo, Phi_io, theta_mo, Nu_oo, Nu_io)
# (The r* = 1.0 block, printed on the next page, is not transcribed: r* = 1 is
#  the parallel-plate limit, which the annulus code does not cover.)
# ---------------------------------------------------------------------------
TABLE12_COLUMNS = ("x", "Phi_oo", "Phi_io", "theta_mo", "Nu_oo", "Nu_io")

TABLE12_FIRST_KIND_OUTER_STEP = {
    0.02: [
        (0.0001, 23.0,   None,   0.015,  23.3,  None),
        (0.001,  9.961,  None,   0.062,  10.6,  None),
        (0.0025, 6.996,  None,   0.110,  7.862, None),
        (0.005,  5.270,  None,   0.169,  6.341, None),
        (0.01,   3.880,  -0.146, 0.2566, 5.220, 0.467),
        (0.025,  2.434,  -3.545, 0.4324, 4.288, 8.199),
        (0.05,   1.537,  -12.08, 0.6053, 3.895, 19.69),
        (0.1,    0.8346, -20.82, 0.7573, 3.439, 27.50),   # Phi_oo: see PAPER_MISPRINTS
        (0.25,   0.5123, -24.90, 0.8275, 2.971, 30.09),   # Phi_oo: see PAPER_MISPRINTS
        (INF,    0.5010, -25.05, 0.8300, 2.947, 30.18),   # Phi_oo: see PAPER_MISPRINTS
    ],
    0.05: [
        (0.0001, 23.3,   None,   0.014,  23.6,  None),
        (0.001,  10.1,   None,   0.060,  10.8,  None),
        (0.0025, 7.103,  None,   0.108,  7.962, None),
        (0.005,  5.355,  None,   0.1669, 6.420, None),
        (0.01,   3.951,  -0.0419, 0.2525, 5.286, 0.166),
        (0.025,  2.491,  -2.0299, 0.4261, 4.341, 4.763),
        (0.05,   1.590,  -6.577, 0.5933, 3.910, 11.08),
        (0.1,    0.9151, -10.87, 0.7319, 3.413, 14.85),
        (0.25,   0.6414, -12.63, 0.7884, 3.031, 16.03),   # minus sign not legible in the scan; sign from physics
        (INF,    0.6342, -12.68, 0.7899, 3.018, 16.05),
    ],
    0.1: [
        (0.0001, 23.6,   None,   0.013,  23.9,  None),
        (0.001,  10.27,  None,   0.058,  10.9,  None),
        (0.0025, 7.227,  None,   0.104,  8.070, None),
        (0.005,  5.461,  None,   0.161,  6.508, None),
        (0.01,   4.044,  -0.0379, 0.2453, 5.358, 0.154),
        (0.025,  2.571,  -1.408, 0.4148, 4.394, 3.394),
        (0.05,   1.669,  -4.306, 0.575,  3.927, 7.490),   # theta_mo: see PAPER_MISPRINTS
        (0.1,    1.021,  -6.859, 0.7005, 3.413, 9.791),
        (0.25,   0.7865, -7.779, 0.7465, 3.102, 10.44),
        (INF,    0.7817, -7.817, 0.7474, 3.095, 10.45),   # minus sign not legible; sign from physics
    ],
    0.25: [
        (0.0001, 24.1,   None,   0.01176, 24.4,  None),
        (0.001,  10.61,  None,   0.053,  11.20, None),
        (0.0025, 7.514,  None,   0.095,  8.300, None),    # Nu_oo: see PAPER_MISPRINTS
        (0.005,  5.717,  None,   0.144,  6.698, None),
        (0.01,   4.277,  -0.9292, 0.225, 5.517, 0.1301),
        (0.025,  2.786,  -0.8961, 0.3827, 4.513, 2.341),
        (0.05,   1.884,  -2.559, 0.5283, 3.995, 4.843),
        (0.1,    1.276,  -3.897, 0.6347, 3.493, 6.140),   # minus sign not legible; sign from physics
        (0.25,   1.084,  -4.321, 0.6683, 3.270, 6.466),
        (INF,    1.082,  -4.328, 0.6688, 3.267, 6.471),
    ],
    0.5: [
        (0.0001, 25.0,   None,   0.0098, 25.2,  None),
        (0.001,  11.08,  None,   0.045,  11.6,  None),
        (0.0025, 7.919,  None,   0.082,  8.627, None),
        (0.005,  6.086,  None,   0.128,  6.978, None),
        (0.01,   4.621,  -0.0232, 0.198, 5.760, 0.117),
        (0.025,  3.108,  -0.6424, 0.3407, 4.716, 1.835),
        (0.05,   2.203,  -1.769, 0.4714, 4.169, 3.752),
        (0.1,    1.615,  -2.631, 0.5631, 3.696, 4.672),   # x: see PAPER_MISPRINTS
        (0.25,   1.444,  -2.882, 0.5897, 3.521, 4.888),
        (INF,    1.442,  -2.885, 0.5900, 3.518, 4.890),
    ],
}

# ---------------------------------------------------------------------------
# Table 17: fourth kind, INNER wall heated  I(q_w, T_e)
#   unit heat flux at the inner wall (Phi_ii = 1), outer wall at the entrance
#   temperature (theta_oi = 0).
# Row: (x, theta_ii, Phi_oi, theta_mi, Nu_ii, Nu_oi)
# "0.0_5 7848" (subscript = number of zeros) is stored as 7.848e-6.
# ---------------------------------------------------------------------------
TABLE17_COLUMNS = ("x", "theta_ii", "Phi_oi", "theta_mi", "Nu_ii", "Nu_oi")

TABLE17_FOURTH_KIND_INNER_HEATED = {
    0.02: [
        (0.0001, 0.0103,  None,      7.848e-6, 97.3,  None),
        (0.001,  0.0181,  None,      7.843e-5, 55.4,  None),
        (0.0025, 0.02159, None,      1.960e-4, 46.75, None),
        (0.005,  0.02427, None,      3.921e-4, 41.88, None),
        (0.01,   0.02703, -2.38e-5,  7.843e-4, 38.09, 0.0302),
        (0.025,  0.03090, -0.001645, 0.001926, 34.51, 0.8541),
        (0.05,   0.03406, -0.006855, 0.003470, 32.69, 1.975),
        (0.1,    0.03725, -0.01394,  0.005268, 31.26, 2.646),
        (0.25,   0.03966, -0.01942,  0.006640, 30.28, 2.924),
        (INF,    0.03991, -0.02000,  0.006785, 30.18, 2.947),
    ],
    0.05: [
        (0.0001, 0.0160,  None,      1.904e-5, 62.4,  None),
        (0.001,  0.0298,  None,      1.904e-4, 33.8,  None),
        (0.0025, 0.03658, None,      4.761e-4, 27.70, None),
        (0.005,  0.04253, None,      9.523e-4, 24.21, None),
        (0.01,   0.04837, -6.96e-5,  0.001904, 21.52, 0.0365),
        (0.025,  0.05722, -0.004218, 0.004671, 19.02, 0.9028),   # x: see PAPER_MISPRINTS
        (0.05,   0.06467, -0.01715,  0.008415, 17.77, 2.038),
        (0.1,    0.07232, -0.03472,  0.01279,  16.79, 2.713),
        (0.25,   0.07819, -0.04849,  0.01619,  16.12, 2.995),
        (INF,    0.07883, -0.05000,  0.01656,  16.05, 3.018),
    ],
    0.1: [
        (0.0001, 0.0195,  None,      3.636e-5, 51.5,  None),
        (0.001,  0.0399,  None,      3.636e-4, 25.3,  None),
        (0.0025, 0.05083, None,      9.090e-4, 20.03, None),
        (0.005,  0.06023, None,      0.001818, 17.12, None),
        (0.01,   0.07074, -1.52e-4,  0.003636, 14.90, 0.0418),
        (0.025,  0.08658, -0.008401, 0.008916, 12.87, 0.9422),
        (0.05,   0.1003,  -0.03368,  0.01609,  11.86, 2.093),
        (0.1,    0.1149,  -0.06840,  0.02462,  11.07, 2.777),
        (0.25,   0.1265,  -0.09664,  0.03149,  10.52, 3.069),
        (INF,    0.1279,  -0.10000,  0.03230,  10.45, 3.095),
    ],
    0.25: [
        (0.0001, 0.0247,  None,      8.000e-5, 40.6,  None),
        (0.001,  0.0535,  None,      8.000e-4, 19.0,  None),
        (0.0025, 0.07081, None,      0.002000, 14.53, None),
        (0.005,  0.08679, None,      0.004000, 12.08, None),
        (0.01,   0.1058,  -3.97e-4,  0.007998, 10.225, 0.0497),
        (0.025,  0.1366,  -0.01961,  0.01963,  8.548, 0.9989),
        (0.05,   0.1654,  -0.07824,  0.03572,  7.709, 2.189),
        (0.1,    0.1978,  -0.1622,   0.05575,  7.040, 2.908),   # theta_mi: see PAPER_MISPRINTS
        (0.25,   0.2266,  -0.2384,   0.07380,  6.540, 3.231),
        (INF,    0.2310,  -0.2500,   0.07652,  6.471, 3.267),
    ],
    0.5: [
        (0.0001, 0.0289,  None,      1.333e-4, 34.9,  None),
        (0.001,  0.0623,  None,      0.001333, 16.41, None),
        (0.0025, 0.0842,  None,      0.003333, 12.38, None),
        (0.005,  0.1054,  None,      0.006666, 10.13, None),
        (0.01,   0.1319,  -7.29e-4,  0.01333,  8.437, 0.0545),
        (0.025,  0.1776,  -0.03466,  0.03285,  6.908, 1.055),
        (0.05,   0.2232,  -0.1398,   0.06040,  6.139, 2.315),
        (0.1,    0.2784,  -0.2994,   0.09680,  5.505, 3.093),
        (0.25,   0.3349,  -0.4658,   0.1343,   4.985, 3.466),
        (INF,    0.3465,  -0.5000,   0.1420,   4.890, 3.518),
    ],
}


# ---------------------------------------------------------------------------
# Convenience accessors
# ---------------------------------------------------------------------------
#: table column -> key of ``LundbergAnalytical.evaluate`` (and of the MOL / FEM solvers) for every table
RESULT_KEYS = {
    "T11": dict(Phi_ii="Phi_i", Phi_oi="Phi_o", theta_mi="theta_m", Nu_ii="Nu_i", Nu_oi="Nu_o"),
    "T12": dict(Phi_oo="Phi_o", Phi_io="Phi_i", theta_mo="theta_m", Nu_oo="Nu_o", Nu_io="Nu_i"),
    "T17": dict(theta_ii="theta_i", Phi_oi="Phi_o", theta_mi="theta_m", Nu_ii="Nu_i", Nu_oi="Nu_o"),
    "T18": dict(theta_oo="theta_o", Phi_io="Phi_i", theta_mo="theta_m", Nu_oo="Nu_o", Nu_io="Nu_i"),
}

_TABLES = {
    "T11": (TABLE11_FIRST_KIND_INNER_STEP, TABLE11_COLUMNS),
    "T12": (TABLE12_FIRST_KIND_OUTER_STEP, TABLE12_COLUMNS),
    "T17": (TABLE17_FOURTH_KIND_INNER_HEATED, TABLE17_COLUMNS),
    "T18": (TABLE18_FOURTH_KIND_OUTER_HEATED, TABLE18_COLUMNS),
}

#: Lundberg's four fundamental solutions -> (table name, analytical-solver kind key)
KIND_TO_TABLE = {"1i": "T11", "1o": "T12", "4i": "T17", "4o": "T18"}


def table_rows(table, r_star):
    """Return ``table[r_star]`` as a list of dicts keyed by the column names.

    ``table`` is one of the table dictionaries, or its name ("T11", "T12", "T17", "T18").
    """
    if isinstance(table, str):
        table = _TABLES[table][0]
    for tdict, cols in _TABLES.values():
        if table is tdict:
            return [dict(zip(cols, row)) for row in table[r_star]]
    raise ValueError("table_rows supports Tables 11, 12, 17 and 18 only")
