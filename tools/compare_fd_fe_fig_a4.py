"""FD vs FE comparison for the LBNL Fig. A4 case (same gas, same flow).

Case (identical for both solvers):
    H2 (legacy VBA correlations), r_i = 3 mm, r_o = 12.5 mm, L = 0.15 m,
    T_in = T_outer = 293 K, T_inner (rod) = 1003.15 K (730 C),
    flow = 3.3333333e-5 m3/s  ->  uniform inlet u = Q / (pi (ro^2 - ri^2)).

    FD : ParabolicVR0CoupledSolver  (v_r = 0, parabolic marching, scipy)          [this host]
    FE : VariablePropertySolver     (full 2-D elliptic (u, p, T), FEniCSx SNES)   [WSL]

The FE run is expensive; run it under WSL:
    ~/miniforge3/envs/fenicsx-011/bin/python tools/compare_fd_fe_fig_a4.py

Output: examples/output/phase3/fig_a4_fd_vs_fe.png (+ .txt with both curves).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "examples", "output", "phase3")
os.makedirs(OUT, exist_ok=True)

# ------------------------------------------------------------------ case
R_STAR = 3.0 / 12.5
FLOW = 3.3333333e-5
T_IN, T_I, T_O = 293.0, 1003.15, 293.0
L = 0.15
R_O = 12.5e-3
R_I = R_STAR * R_O
U_IN = FLOW / (np.pi * (R_O**2 - R_I**2))

NPZ = os.path.join(OUT, "fig_a4_fe_theta_m.npz")

# ------------------------------------------------------------------ FD
from annular_cvd.solvers.parabolic_vr0_coupled import (
    ParabolicVR0CoupledSolver, rho_h2, cp_h2, k_h2, mu_h2)

fd = ParabolicVR0CoupledSolver(r_star=R_STAR, flow=FLOW, T_in=T_IN,
                               T_inner=T_I, T_outer=T_O, L=L,
                               n_r=501, n_z=2000)
res = fd.solve()
zbar_fd, theta_fd = fd.reduced_bulk_temperature()
print("FD done: theta_m end %.4f" % theta_fd[-1])

# ------------------------------------------------------------------ FE
npz = os.environ.get("FE_NPZ", NPZ)
if os.environ.get("RUN_FE", "1") == "1" and not os.path.exists(npz):
    from annular_cvd.properties import H2Properties
    from annular_cvd.solvers.variable_property import VariablePropertySolver

    n_r = int(os.environ.get("FE_NR", "48"))
    n_x = int(os.environ.get("FE_NX", "240"))
    fe = VariablePropertySolver(r_i=R_I, r_o=R_O, L=L, u_in=U_IN,
                                T_in=T_IN, T_wall=T_I,
                                props=H2Properties(T_ref=T_IN),
                                n_r=n_r, n_x=n_x, first_cell_x=1e-4,
                                n_cont=4, inlet_profile="uniform")
    fe.solve(verbose=True)

    # march axial stations, bulk temperature by rho-weighted quadrature
    z_st = np.unique(np.concatenate([
        np.geomspace(1e-4 * L, L, 60)]))
    Tm = np.array([fe.bulk(z)["T_m"] for z in z_st])

    # reduced quantities with inlet properties (A26 convention, same as FD)
    rho0 = rho_h2(T_IN)
    mu0 = mu_h2(T_IN)
    D_h = 2.0 * (R_O - R_I)
    Re = rho0 * U_IN * D_h / mu0
    Pr = mu0 * cp_h2(T_IN) / k_h2(T_IN)
    zbar_fe = (z_st / D_h) / (Re * Pr)
    theta_fe = (Tm - T_O) / (T_I - T_O)
    np.savez(npz, z=zbar_fe, theta=theta_fe)
    print("FE done: theta_m end %.4f (saved to %s)" % (theta_fe[-1], npz))

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(figsize=(5.6, 4.2))
m = zbar_fd > 0
ax.loglog(zbar_fd[m], theta_fd[m], "k-", lw=1.4, label="legacy FD (parabolic, scipy)")
if os.path.exists(NPZ):
    d = np.load(NPZ)
    ax.loglog(d["z"], d["theta"], color="C0", lw=1.4, ls="--",
              label="FE (full NS+T, FEniCSx)")
else:
    ax.text(0.02, 0.95, "FE data not found\n(run under WSL)", transform=ax.transAxes,
            va="top", fontsize=9, color="C0")
ax.set_xlim(1e-4, 1e-1)
ax.set_ylim(1e-3, 1)
ax.set_xlabel(r"$\bar{z}$")
ax.set_ylabel(r"reduced bulk temperature $\theta_m$")
ax.grid(which="both", alpha=0.25)
ax.legend(fontsize=9, loc="lower right")
ax.set_title("Fig. A4 case: FD vs FE (H2, 2 slpm, $T_i$ = 730 °C)", fontsize=10)
fig.tight_layout()
p_out = os.path.join(OUT, "fig_a4_fd_vs_fe.png")
fig.savefig(p_out, dpi=200)
print("figure written to", p_out)

np.savetxt(os.path.join(OUT, "fig_a4_fd_vs_fe_fd.txt"),
           np.column_stack([zbar_fd, theta_fd]), header="zbar theta_m (FD)")
