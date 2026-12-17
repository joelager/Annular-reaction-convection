"""Reference data transcribed from Nouar, Ould-Rouis & Salem (1995),
Int. J. Engng Sci. 33, 1517-1534 (pages rendered to output_pages/nouar/).

The paper solves the annular hydrodynamic entrance problem with the FULL
Navier-Stokes equations (axial momentum diffusion retained), Re in 10-500,
uniform inlet.  It is the independent full-NS benchmark for
``DevelopingFlowSolver`` (Heaton 1964 and Shah & Farnia 1974 are
boundary-layer methods and cannot show the entrance bulge physics).

Normalisation (their section 2, p. 1519) and conversion to project conventions:
    R = r/r_o,  Z_N = z/r_o,  U = u/u0,  Re_N = u0 r_o / nu
    project:  rbar = r/r_o,  Z = (z/D_h)/Re_Dh,  Re_Dh = u0 D_h / nu
with D_h = 2 (r_o - r_i) = 2 r_o (1 - N), N = r_i/r_o = r*:
    Re_Dh = 2 (1 - N) Re_N
    Z_N   = 2 (1 - N) Re_Dh Z  =  4 (1 - N)^2 Re_N Z
i.e. the project zbar = 2 (1 - r*) Re Z is exactly the paper's Z_N.
The velocity scale (uniform inlet U = 1) is identical, so U profiles compare
directly; only the axial coordinate is rescaled.

Table 2 (p. 1527): bulge measure Delta = U_max - U_min (x 100) of the
developing profile, N = 0.8, at axial stations Z_N = 0.016, 0.032, 0.048.
A dash means the concavity has already vanished.

Table 3 (p. 1528): radial position R of the bulge maximum (U_max).
"""
from __future__ import annotations

import numpy as np

# ---------------------------------------------------------------- constants
N_DEFAULT = 0.8          # radius ratio used throughout the paper's results

# Table 2: Delta x 100 at Z_N in {0.016, 0.032, 0.048}
TABLE2_Z = np.array([0.016, 0.032, 0.048])
TABLE2_RE = (20, 100, 500)
# rows: Re; columns: Z_N; None = no concavity detected (printed as dash)
TABLE2_DELTA = {
    20:  np.array([5.2, 1.3, np.nan]) * 1e-2,
    100: np.array([7.7, 6.7, 3.9]) * 1e-2,
    500: np.array([8.46, 9.55, 8.90]) * 1e-2,
}

# Table 3: radial position R of U_max, N = 0.8
TABLE3_R = {
    20:  np.array([0.833, 0.853, np.nan]),
    100: np.array([0.826, 0.833, 0.856]),
    500: np.array([0.820, 0.826, 0.833]),
}

# Fig. 3(a): axial stations of the full-NS profiles, N = 0.8, Re_N = 100
FIG3A_RE_N = 100.0
FIG3A_Z = np.array([0.0, 0.016, 0.033, 0.066, 0.108, 0.245])


def re_dh(Re_N, N=N_DEFAULT):
    """Reynolds number based on hydraulic diameter: Re_Dh = 2 (1 - N) Re_N."""
    return 2.0 * (1.0 - N) * float(Re_N)


def to_project_Z(Z_N, Re_N, N=N_DEFAULT):
    """Convert the paper's Z = z/r_o (at Re_N = u0 r_o/nu) to the project
    Z = (z/D_h)/Re_Dh = Z_N / (2 (1 - N) Re_Dh)."""
    Re_Dh = re_dh(Re_N, N)
    return np.asarray(Z_N, dtype=float) / (2.0 * (1.0 - N) * Re_Dh)


def to_paper_Z(Z, Re_Dh, N=N_DEFAULT):
    """Inverse conversion (project Z -> the paper's Z_N = z/r_o at Re_N)."""
    Re_N = Re_Dh * (1.0 - N)
    return np.asarray(Z, dtype=float) * 2.0 * (1.0 - N) * Re_Dh
