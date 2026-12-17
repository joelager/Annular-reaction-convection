"""Diagnostic: Re-dependence of the u_max/U_m development curve.

The references in Fig. A3 use the boundary-layer approximation (no axial
momentum diffusion), where the curve is universal in Z. The FE solves the
full elliptic NS, where axial diffusion delays development at finite Re.
Running at increasing Re should collapse onto the references.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

OUT = os.path.join(os.path.dirname(__file__), "..", "examples", "output", "phase2")
os.makedirs(OUT, exist_ok=True)

Z_EVAL = np.logspace(-4, -1, 10)

fig, ax = plt.subplots(figsize=(6.4, 4.6))
for re, n_x, fc in ((100.0, 600, 2e-5), (400.0, 600, 5e-6), (1000.0, 600, 2e-6)):
    s = DevelopingFlowSolver(r_star=0.1, Re=re, Pr=0.7,
                             Z_max=0.15, xbar_max=0.1,
                             n_r=80, n_x=n_x, first_cell_x=fc)
    s.solve_flow()
    res = s.evaluate_flow(Z_EVAL)
    ax.plot(res["Z"], res["u_max"], "-o", ms=3, label=f"FE, Re = {re:.0f}")
    print(f"Re={re}: ", np.round(res["u_max"], 4))

HEATON = np.array([
    (1.5e-4, 1.13), (4e-4, 1.17), (7e-4, 1.21), (2e-3, 1.25),
    (5e-3, 1.45), (8e-3, 1.50), (1.3e-2, 1.55), (2e-2, 1.56),
    (5e-2, 1.57), (1e-1, 1.575),
])
SHAH = np.array([
    (5e-4, 1.17), (1e-3, 1.19), (2e-3, 1.21), (3e-3, 1.26),
    (5e-3, 1.33), (7e-3, 1.44), (1e-2, 1.48), (1.5e-2, 1.53),
    (2e-2, 1.55), (3e-2, 1.56), (5e-2, 1.57), (1e-1, 1.575),
])
ax.plot(HEATON[:, 0], HEATON[:, 1], "o", mfc="none", color="0.35",
        label="Heaton et al., 1964")
ax.plot(SHAH[:, 0], SHAH[:, 1], "s", mfc="none", color="C3",
        label="Shah and Farnia, 1971")
ax.set_xscale("log")
ax.set_xlim(1e-4, 1e-1)
ax.set_ylim(1.0, 1.6)
ax.set_xlabel(r"$Z = (z/D_h)/Re$")
ax.set_ylabel(r"$u_{max}/U_m$")
ax.legend(fontsize=8, loc="lower right")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig_a3_re_dependence.png"), dpi=150)
print("written", os.path.join(OUT, "fig_a3_re_dependence.png"))
