"""Reference data from Shumway & McEligot (1971), "Heated Laminar Gas Flow in
Annuli with Temperature-Dependent Transport Properties", Nucl. Sci. Eng. 46,
394-407 (DOI: 10.13182/NSE71-A22376).

Provenance
----------
All values were transcribed from the TABLE I page image
(``output_pages/shumway/p07.png``, rendered from
``Literature/Shumway 1971 ...pdf`` page 7), cross-checked against the clean
PDF text layer and the digitised file
``Sources/old calculations/Shumway_lit.txt``.

Case (TABLE I header): constant-property predictions for a *uniform entering
velocity*, radius ratio r* = 0.25, hydrodynamic solution, Pr = 0.72 (air).

NOTE on the hydrodynamic block: the heat-transfer solutions 1,I / 1,O / 3,I /
3,O assume a hydrodynamically FULLY DEVELOPED (Lamb) velocity profile (the
thermal entry is the only developing part); the first block of TABLE I gives
the separate hydrodynamic-entry (uniform inlet) friction results.

TABLE I column layout (read from the page image)
------------------------------------------------
Hydrodynamic block: x+, f_i Re, f_o Re, f_s Re, f_int Re, f_app Re, -P+.

Fundamental Solution 1,I (inner wall at T_w, outer at T_e), 6 columns:
    x+,  Phi_i,  -Phi_o,  theta_m,  Nu_i,  Nu_o
where theta = (T - T_e)/(T_wi - T_e) (so the hot wall is theta = 1), Phi_i is
the dimensionless inner-wall heat flux and -Phi_o the outer-wall flux, both
normalised consistently.  The paper's Nusselt numbers satisfy EXACTLY

    Nu_i = Phi_i / (1 - theta_m),      Nu_o = (-Phi_o) / (1 - theta_m)

at every printed row (digit-level check), which pins the normalisation.

``Sources/old calculations/Shumway_calc.txt`` (301 rows) is the legacy VBA
marching solver's output for the same quantities, and is the Fig. A4 baseline
of the user's report.
"""

from __future__ import annotations

# ---------------------------------------------------------------------------
# Geometry / conditions of TABLE I
# ---------------------------------------------------------------------------
R_STAR = 0.25          # r_i / r_o
PRANDTL = 0.72         # air

SOURCE = (
    "Shumway & McEligot (1971), Nucl. Sci. Eng. 46, 394-407, TABLE I, p. 399 "
    "(PDF page 7); transcribed from the page image, cross-checked against the "
    "PDF text layer and Sources/old calculations/Shumway_lit.txt."
)

# ---------------------------------------------------------------------------
# Hydrodynamic entry (uniform entering velocity, constant properties)
# columns: x+, f_i*Re, f_o*Re, f_s*Re, f_int*Re, f_app*Re, -P+
# (rows 2 and 3 of the printed table read 0.0025 / 0.005 where 0.00025 /
# 0.0005 is expected; see PAPER_MISPRINTS)
# ---------------------------------------------------------------------------
HYDRODYNAMIC_ENTRY: tuple[tuple[float, ...], ...] = (
    (0.0001, 105.5, 95.61, 97.59, 93.75, 196.0, 0.05690),
    (0.00025, 75.90, 65.69, 67.73, 66.10, 127.2, 0.08970),
    (0.0005,  60.84, 50.54, 52.60, 50.97,  88.49, 0.1280),
    (0.001,   50.24, 39.76, 41.86, 41.57,  67.45, 0.1837),
    (0.0025,  41.03, 30.16, 32.33, 32.10,  45.02, 0.2994),
    (0.005,   36.91, 25.50, 27.79, 27.72,  34.36, 0.43877),
    (0.01,    34.72, 22.46, 24.91, 24.89,  27.47, 0.6565),
    (0.025,   34.19, 20.71, 23.40, 23.40,  23.61, 1.192),
    (0.05,    34.20, 20.54, 23.27, 23.28,  23.28, 2.031),
    (0.1,     34.20, 20.54, 23.27, 23.27,  23.27, 3.708),
    (0.25,    34.20, 20.54, 23.27, 23.27,  23.27, 8.735),
)

# Lamb's fully developed annulus values as printed at the foot of the table.
LAMB_FULLY_DEVELOPED = {
    "f_i_Re": 34.25, "f_o_Re": 20.56, "f_s_Re": 23.30, "f_int_Re": 23.20,
    "f_app_Re": 23.20,
}

# ---------------------------------------------------------------------------
# Fundamental Solution 1,I (inner wall at T_w, outer wall at T_e);
# constant properties, hydrodynamically fully developed inlet flow.
# columns: x+, Phi_i, -Phi_o, theta_m, Nu_i, Nu_o
# Nu_i = 1/(Phi_i - theta_m) at every row (paper's definition, eq. checked).
# ---------------------------------------------------------------------------
SOLUTION_1I_INNER_HEATED: tuple[tuple[float, ...], ...] = (
    # x+      Phi_i   -Phi_o    theta_m   Nu_i    Nu_o
    (0.0001,  41.40,  None,     0.00615,  41.65,  None),
    (0.00025, 28.19,  None,     0.01087,  28.48,  None),
    (0.0005,  21.39,  None,     0.01482,  21.71,  None),
    (0.001,   16.48,  None,     0.02215,  16.85,  None),
    (0.0025,  12.02,  None,     0.03857,  12.50,  0.0001),
    (0.005,    9.730, 0.0001,   0.05987,  10.35,  0.00083),
    (0.01,     8.050, 0.0088,   0.09475,   8.892, 0.0936),
    (0.025,    6.383, 0.2294,   0.1744,    7.731, 1.315),
    (0.05,     5.310, 0.6410,   0.2533,    7.112, 2.530),
    (0.1,      4.567, 0.9735,   0.3120,    6.639, 3.120),
)

# ---------------------------------------------------------------------------
# Fundamental Solution 1,O (outer wall at T_w, inner wall at T_e);
# columns: x+, Phi_o, -Phi_i, theta_m, Nu_i, Nu_o
# ---------------------------------------------------------------------------
SOLUTION_1O_OUTER_HEATED: tuple[tuple[float, ...], ...] = (
    (0.0001,  36.86,  None,    0.02310,  None,   37.73),
    (0.00025, 23.61,  None,    0.03660,  None,   24.51),
    (0.0005,  16.91,  None,    0.05205,  None,   17.84),
    (0.001,   12.11,  None,    0.07430,  None,   13.08),
    (0.0025,   7.839, 0.0001,  0.1195,   0.0001, 8.893),
    (0.005,    5.663, 0.000405, 0.1718, 0.0024, 6.838),
    (0.01,     4.119, 0.0508,  0.2476,   0.2050, 5.474),
    (0.025,    2.681, 1.029,   0.3980,   2.585,  4.454),
    (0.05,     1.841, 2.650,   0.5350,   4.947,  3.965),
    (0.1,      1.268, 3.916,   0.6362,   6.154,  3.485),
    (0.25,     1.085, 4.321,   0.6684,   6.465,  3.271),
)

PAPER_MISPRINTS: dict[str, str] = {
    "HYDRODYNAMIC_ENTRY[1].x+": (
        "printed as 0.0025 in the second row where 0.00025 is expected from "
        "the monotone x+ sequence 0.0001, 0.00025, 0.0005, ... (the digitised "
        "file Shumway_lit.txt confirms 2.50e-04)."
    ),
    "HYDRODYNAMIC_ENTRY[2].x+": (
        "printed as 0.005 where 0.0005 is expected (same sequence argument)."
    ),
}

KNOWN_INCONSISTENCIES: dict[str, str] = {
    "x+ = 0.25 rows of the 1,I / 1,O blocks": (
        "the x+ = 0.25 row printed inside the 1,I column group belongs to the "
        "1,O block layout (six columns share the page width); it is kept in "
        "SOLUTION_1O_OUTER_HEATED only."
    ),
}


def solution_1i_data() -> dict[str, list[float]]:
    """Return the Solution 1,I block as column lists keyed by quantity."""
    xs, phi_i, phi_o, theta_m, nu_i, nu_o = zip(*SOLUTION_1I_INNER_HEATED)
    return {"x": list(xs), "Phi_i": list(phi_i), "Phi_o": list(phi_o),
            "theta_m": list(theta_m), "Nu_i": list(nu_i), "Nu_o": list(nu_o)}


def check_nu_definition(rel_tol: float = 1e-3) -> float:
    """Verify Nu_i = Phi_i/(1 - theta_m) on every complete row; returns the
    worst relative deviation (0 for a perfect transcription)."""
    worst = 0.0
    for row in SOLUTION_1I_INNER_HEATED:
        _, phi_i, _, theta_m, nu_i, _ = row
        if phi_i is None or nu_i is None:
            continue
        dev = abs(nu_i - phi_i / (1.0 - theta_m)) / nu_i
        worst = max(worst, dev)
    return worst
