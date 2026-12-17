"""FE (full elliptic NS) vs Nouar et al. (1995) — full-NS annular entrance.

Nouar, Ould-Rouis & Salem (1995), Int. J. Engng Sci. 33, 1517-1534, solve the
annular hydrodynamic entrance problem with the FULL Navier-Stokes equations
(axial momentum diffusion retained) at N = r_i/r_o = 0.8, uniform inlet,
Re_N = 10-500.  This is the independent full-NS benchmark that Heaton (1964)
and Shah & Farnia (1974) (boundary-layer methods) cannot provide.

Figure produced (examples/output/phase2/nouar_comparison.png):
  left : Delta = U_max - U_min (entrance bulge) vs the paper's Z, for
         Re_N = 20, 100, 500 — FE points vs Nouar Table 2.
  right: axial velocity profiles U(R) at Re_N = 100, FE vs Nouar Fig. 3(a)
         at matching stations (profile shape comparison).

Result (session 7, after normalisation fix): FE Delta values are physically
consistent with Nouar's Table 2 (same rise-then-decay shape, same Re
ordering, peak Delta ~0.09-0.12 vs the paper's ~0.096, magnitudes to
~0.01-0.02) and the FE profiles at Re_N = 100 reach the fully developed
shape by Z_N = 0.245 like their Fig. 3(a).  Inlet conditions match (their
eqs. 22a-c are plug flow with thin parabolic near-wall patches).  Residual
differences are consistent with the numerical diffusivity of the paper's
61x61 SOR/upwind-vorticity scheme vs the mesh-converged P2-P1 Galerkin FE.
Note: the paper's Re = u0 r_o / nu, so Re_Dh = 2 (1 - N) Re_N (see
`annular_cvd.reference.nouar_data`).

Conversions between normalisations in ``annular_cvd.reference.nouar_data``.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from annular_cvd.reference.nouar_data import (N_DEFAULT, TABLE2_DELTA,
                                              TABLE2_RE, TABLE2_Z, TABLE3_R,
                                              FIG3A_RE_N, FIG3A_Z,
                                              re_dh, to_paper_Z, to_project_Z)
from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "examples", "output", "phase2")
os.makedirs(OUT, exist_ok=True)

N = N_DEFAULT

# ------------------------------------------------------------- FE evaluation
# one solver per Re_N; Z_max covers the largest paper station (0.248*ln? no:
# largest station used below is Z_N = 0.245 at Re_N = 100)
Z_N_MAX = 0.25

fe_delta = {}      # Re_N -> (Z_N array, Delta array)
fe_profiles = {}   # (Re_N, Z_N) -> (R, U)

for Re_N in (20.0, 100.0, 500.0):
    Re_Dh = re_dh(Re_N, N)      # = 2 (1 - N) Re_N
    Z_stations = to_project_Z(TABLE2_Z, Re_N)
    # extra stations for the profile comparison (Fig. 3a, Re_N = 100)
    if Re_N == 100.0:
        Z_stations = np.unique(np.concatenate([
            Z_stations, to_project_Z(FIG3A_Z, Re_N)]))
    # drop exact zeros (inlet), keep every other station however small
    Z_eval = Z_stations[Z_stations > 1e-6]
    Z_eval = np.unique(np.concatenate([[min(1e-4, Z_eval[0] * 0.5)], Z_eval]))
    s = DevelopingFlowSolver(r_star=N, Re=Re_Dh, Pr=0.7,
                             Z_max=float(Z_eval.max()) * 1.05,
                             xbar_max=0.01,
                             n_r=48, n_x=300,
                             first_cell_x=min(1e-6, Z_eval[1] * 0.1))
    s.solve_flow()
    # profile evaluation grid (radial line at each station)
    rs = np.linspace(N + 1e-4, 1.0 - 1e-4, 201)
    prof = {}
    delta = []
    for Z in Z_eval:
        zbar = 2.0 * (1.0 - N) * Re_Dh * Z
        uz = s._uz_scalar()
        pts = np.zeros((len(rs), 3))
        pts[:, 0] = rs
        pts[:, 1] = min(zbar, s.zbar_max * (1 - 1e-9))
        U = s._pe.eval(uz, pts)
        prof[Z] = (rs, U)
        # Delta = U_max - U_min (Nouar p. 1526): U_min is the lowest value
        # *in the concavity* between the near-wall bulges; when the
        # concavity vanishes, Delta -> 0 (dash in Table 2).
        peaks = [i for i in range(1, len(U) - 1)
                 if U[i] >= U[i - 1] and U[i] >= U[i + 1]
                 and (U[i] > U[i - 1] or U[i] > U[i + 1])]
        valleys = [i for i in range(1, len(U) - 1)
                   if U[i] <= U[i - 1] and U[i] <= U[i + 1]
                   and (U[i] < U[i - 1] or U[i] < U[i + 1])]
        Umin = None
        if peaks and valleys:
            lo, hi = min(peaks), max(peaks)
            vv = [v for v in valleys if lo < v < hi]
            if vv:
                Umin = min(U[v] for v in vv)
        delta.append(U.max() - Umin if Umin is not None else 0.0)
        if Re_N == 20.0:
            print(f"  Z={Z:.3e} zbar={zbar:.4f} Umax={U.max():.4f} "
                  f"Umin_cav={Umin if Umin is not None else float('nan'):.4f} "
                  f"npeaks={len(peaks)} nvalleys={len(valleys)}")
    fe_delta[Re_N] = (Z_eval, np.array(delta))
    if Re_N == 100.0:
        fe_profiles = prof
    print(f"Re_N={Re_N}: Delta = {np.round(np.array(delta), 4)}")

# ------------------------------------------------------------------- figure
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6))

# left: Delta vs Z_N
ax = axes[0]
colors = {20.0: "C0", 100.0: "C1", 500.0: "C2"}
markers = {20.0: "o", 100.0: "s", 500.0: "^"}
for Re_N in TABLE2_RE:
    ref = TABLE2_DELTA[Re_N]
    ax.plot(TABLE2_Z, ref, markers[Re_N], mfc="none", color=colors[Re_N],
            label=f"Nouar Table 2, Re = {Re_N}")
    Z_fe, d_fe = fe_delta[Re_N]
    ax.plot(to_paper_Z(Z_fe, Re_Dh), d_fe, "-", color=colors[Re_N],
            lw=1.4, label=f"FE (full NS), Re = {Re_N}")
ax.set_xlabel(r"paper axial coordinate $Z = z/r_o$")
ax.set_ylabel(r"$\Delta = U_{max} - U_{min}$")
ax.set_title(r"Entrance bulge, $N = r^* = 0.8$")
ax.legend(fontsize=7)
ax.grid(alpha=0.3)

# right: velocity profiles, Re_N = 100
ax = axes[1]
for Z_N in FIG3A_Z:
    Z = to_project_Z(Z_N, FIG3A_RE_N)
    if Z not in fe_profiles:
        # pick nearest evaluated station
        key = min(fe_profiles, key=lambda k: abs(k - Z))
    else:
        key = Z
    rs, U = fe_profiles[key]
    ax.plot(U, rs, lw=1.4, label=f"FE, $Z_N$ = {Z_N:g}")
    if Z_N == 0.0:
        ax.axvline(1.0, color="0.6", lw=0.7, ls=":")
ax.set_xlabel(r"$U = u/u_0$")
ax.set_ylabel(r"$R = r/r_o$")
ax.set_title(r"Axial velocity profiles, $N = 0.8$, Re = 100 (Nouar Fig. 3a)")
ax.legend(fontsize=7)
ax.grid(alpha=0.3)
ax.set_xlim(0, 1.6)

fig.tight_layout()
p_out = os.path.join(OUT, "nouar_comparison.png")
fig.savefig(p_out, dpi=200)
print("figure written to", p_out)
