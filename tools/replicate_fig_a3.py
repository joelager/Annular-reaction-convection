"""Fig. A3 of LBNL-56760: literature points, the report's own FD line, and the
Phase 2 FEniCSx FE model at three Reynolds numbers.

Reference data come from the old VBA-era calculations (not hand digitisation):

    Sources/old calculations/v_Del_data_lit.txt
        columns 1-2: Heaton, Reynolds & Kays (1964) points   (plateau 1.567)
        columns 3-4: Shah & Farnia (1971) points             (plateau 1.568)
    Sources/old calculations/v_Del_data_calc.txt
        two columns (Z, u_max/U_m): the report's own v_r = 0 FD line
        (dense, plateau 1.575)

Output (old figures removed):
    examples/output/phase2/fig_a3_replica.png
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from annular_cvd.parameters import AnnulusParameters
from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "examples", "output", "phase2")
os.makedirs(OUT, exist_ok=True)
for stale in ("fig_a3_re_dependence.png", "u_max_r01.png", "nu_ii_r05.png"):
    p = os.path.join(OUT, stale)
    if os.path.exists(p):
        os.remove(p)

from annular_cvd.solvers.parabolic_vr0 import ParabolicVR0FDSolver

# ------------------------------------------------------------- reference data
lit = np.loadtxt(os.path.join(ROOT, "Sources", "old calculations",
                              "v_Del_data_lit.txt"))
heaton = np.column_stack([lit[:, 0], lit[:, 1]])
shah = np.column_stack([lit[:, 2], lit[:, 3]])
fd = np.loadtxt(os.path.join(ROOT, "Sources", "old calculations",
                             "v_Del_data_calc.txt"))
# keep every ~20th point of the dense FD curve for a clean legend line
fd_plot = fd[::20]

Z_EVAL = np.logspace(-4, -1, 13)

fig, ax = plt.subplots(figsize=(7.6, 5.2))

# scipy replication of the legacy v_r = 0 parabolic FD solver (the solid
# black line of Fig. A3)
fd_scipy = ParabolicVR0FDSolver(r_star=0.1, Re=100.0, n_r=300, n_z=1500,
                                Z_max=0.15, first_cell_Z=1e-5).solve()
ax.plot(fd_scipy["Z"], fd_scipy["u_max"], "-", color="0.3", lw=1.6,
        label="FD $v_r=0$, scipy replication")
for re, color, n_x, fc in ((100.0, "C0", 600, 2e-5),
                           (400.0, "C1", 600, 5e-6),
                           (1000.0, "C2", 600, 2e-6)):
    s = DevelopingFlowSolver(r_star=0.1, Re=re, Pr=0.7,
                             Z_max=0.15, xbar_max=0.1,
                             n_r=80, n_x=n_x, first_cell_x=fc)
    s.solve_flow()
    res = s.evaluate_flow(Z_EVAL)
    ax.plot(res["Z"], res["u_max"], "-", color=color, lw=1.6,
            label=f"FE (full NS), Re = {re:.0f}")
    print(f"Re={re}: ", np.round(res["u_max"], 4))

ax.plot(*fd_plot.T, "--", color="k", lw=1.4,
        label="LBNL-56760 FD line ($v_r = 0$)")
ax.plot(*heaton.T, "o", mfc="none", color="0.35", label="Heaton et al., 1964")
ax.plot(*shah.T, "s", mfc="none", color="C3", label="Shah and Farnia, 1971")

lam = AnnulusParameters(r_star=0.1, Re=100.0, Pr=0.7)
um_fd = lam.ubar(np.linspace(0.1, 1.0, 4001)).max()
ax.axhline(um_fd, color="0.7", lw=0.8, ls=":")
ax.annotate(f"fully developed {um_fd:.3f} (Lamb)", (1.1e-4, um_fd + 0.004),
            fontsize=8, color="0.4")
ax.set_xscale("log")
ax.set_xlim(1e-4, 1e-1)
ax.set_ylim(1.0, 1.6)
ax.set_xlabel(r"$Z = (z/D_h)/Re$")
ax.set_ylabel(r"$v_{\mathrm{crit}}/\bar{v} = u_{max}/U_m$")
ax.set_title(r"Replica of LBNL-56760 Fig. A3: developing velocity, $r^* = 0.1$")
ax.legend(fontsize=7, loc="lower right")
# note explaining why the FE lags the parabolic curves at small Z (upper left)
ax.annotate(
    "FE (full elliptic NS) lags at small $Z$: axial\n"
    "momentum diffusion, absent in the parabolic\n"
    "FD/literature methods, delays boundary-layer\n"
    "growth; gap shrinks with increasing $Re$.",
    xy=(3e-4, 1.19), xytext=(1.3e-4, 1.50),
    fontsize=6.5, color="0.25",
    arrowprops=dict(arrowstyle="->", color="0.5", lw=0.8))
fig.tight_layout()
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig_a3_replica.png"), dpi=150)
print("figure written to", os.path.join(OUT, "fig_a3_replica.png"))
