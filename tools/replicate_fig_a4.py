"""Replicate LBNL-56760 Fig. A4 with the scipy replication of the legacy FD
solver (`annular_cvd.solvers.parabolic_vr0_coupled.ParabolicVR0CoupledSolver`).

Fig. A4 shows simultaneous T + v development in the reactor annulus
(r_i = 3 mm rod at 730 C, r_o = 12.5 mm wall at 20 C, flat cool inlet),
plotted vs zbar = (z/Dh)/(Re Pr) with inlet properties:
  left  : reduced bulk temperature theta_m = (T_b - T_o)/(T_i - T_o)
  center: pressure defect p+ = (p - p_e)/(rho vbar^2)
  right : reduced bulk heat flux (inner and outer wall)

Run on Windows (pure numpy/scipy, no FEniCSx needed):
    python tools/replicate_fig_a4.py
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from annular_cvd.solvers.parabolic_vr0_coupled import (
    ParabolicVR0CoupledSolver, rho_h2, cp_h2, k_h2, mu_h2)

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "examples", "output", "phase3")
os.makedirs(OUT, exist_ok=True)

s = ParabolicVR0CoupledSolver(r_star=3.0 / 12.5, flow=3.3333333e-5,
                              T_in=293.0, T_inner=1003.15, T_outer=293.0,
                              L=0.15, n_r=501, n_z=2000)
res = s.solve()
zbar, theta_m = s.reduced_bulk_temperature()
print("theta_m: start %.3e end %.4f" % (theta_m[1], theta_m[-1]))
print("zbar range: %.3e .. %.3e" % (zbar[1], zbar[-1]))

# ---- pressure defect p+ -----------------------------------------------------
# p(z) from the marched pressure gradient: p+ = (p - p_e)/(rho vbar^2),
# p - p_e = -int_z^L G dz'  (G = dp/dz, negative).  rho, vbar evaluated at
# z = 0 (A26).
G = res["G"]
T0 = s.T_in
rho0 = rho_h2(T0)
v2 = s.v_bar ** 2
# cumulative pressure drop from the inlet: p(z) - p(0) = int_0^z G dz
p_drop = np.concatenate([[0.0], np.cumsum(0.5 * (G[1:] + G[:-1]) * np.diff(s.z))])
p_plus = -p_drop / (rho0 * v2)          # p_e = p at z = 0 -> p+ <= 0 growing
# LBNL plots p+ positive on a log axis -> plot the magnitude of the drop
p_plus = np.abs(p_plus)

# ---- reduced bulk heat flux -------------------------------------------------
qi, qo = s.wall_fluxes()
# "reduced bulk heat flux": flux normalised by rho Cp vbar (T_i - T_o)
scale = rho0 * cp_h2(T0) * s.v_bar * (s.T_inner - s.T_outer)
qi_red = qi / scale
qo_red = qo / scale
good = (zbar > 0) & (qi_red > 1e-12) & (qo_red > 1e-12)

# ---- Shumway & McEligot (1971) digitised points (qualitative overlay) -------
# Sources/old calculations/Shumway_lit.txt: cols = x+, theta_m, wall excess, Nu_i, p+-like.
# Shumway's case is air, r* = 0.25 with a heated wall; the LBNL replica is H2, r* = 0.24,
# so the symbols are a qualitative comparison of the same reduced quantities, not a
# pass/fail target. Heat flux: TABLE I identity Nu_i = Phi_i/(1 - theta_m) gives the
# reduced inner-wall flux Phi_i = Nu_i (1 - theta_m).
sh = np.loadtxt(os.path.join(ROOT, "Sources", "old calculations", "Shumway_lit.txt"))
sh_x, sh_theta, sh_p = sh[:, 0], sh[:, 1], sh[:, 4]
sh_phi_i = sh[:, 3] * (1.0 - sh_theta)      # reduced inner-wall heat flux
sh_mask = (sh_phi_i > 0) & (sh_p > 0)

# VBA baseline: the old solver run on a Shumway-like case (301 rows, same columns).
# Col 2 = theta_m, col 3 = wall excess (p+-like in the LBNL plot), col 4 = Nu_i.
vb = np.loadtxt(os.path.join(ROOT, "Sources", "old calculations", "Shumway_calc.txt"))
vb_x, vb_theta, vb_p, vb_phi = vb[:, 0], vb[:, 1], vb[:, 2], vb[:, 3] * (1.0 - vb[:, 1])
vb_m = (vb_x > 0) & (vb_theta > 0) & (vb_phi > 0) & (vb_p > 0)

# ------------------------------------------------------------------- figure
fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.9))
mask = zbar > 0
XL = (1e-4, 1e-1)

ax = axes[0]
ax.loglog(zbar[mask], theta_m[mask], "k-", lw=1.2, label="FD replica (H2)")
ax.loglog(vb_x[vb_m], vb_theta[vb_m], color="0.4", ls="--", lw=1.0,
          label="VBA baseline")
ax.loglog(sh_x, sh_theta, "o", mfc="none", color="C3", ms=5,
          label="Shumway 1971 (air)")
ax.set_xlim(*XL); ax.set_ylim(1e-3, 1)
ax.set_xlabel(r"$\bar{z}$")
ax.set_ylabel("reduced bulk temperature")
ax.legend(fontsize=8, loc="lower right")
ax.grid(which="both", alpha=0.25)

ax = axes[1]
ax.loglog(zbar[mask], p_plus[mask], "k-", lw=1.2, label="FD replica (H2)")
ax.loglog(vb_x[vb_m], vb_p[vb_m], color="0.4", ls="--", lw=1.0,
          label="VBA baseline")
ax.loglog(sh_x[sh_mask], sh_p[sh_mask], "s", mfc="none", color="C0", ms=5,
          label=r"Shumway col. 5 ($p^+$-like?)")
ax.set_xlim(*XL); ax.set_ylim(1e-2, 3e1)
ax.set_xlabel(r"$\bar{z}$")
ax.set_ylabel(r"$p^+$")
ax.legend(fontsize=8, loc="upper left")
ax.grid(which="both", alpha=0.25)

ax = axes[2]
ax.loglog(zbar[good], qo_red[good], "k-", lw=1.2, label="outer wall")
ax.loglog(zbar[good], qi_red[good], "k--", lw=1.2, label="inner wall")
ax.loglog(vb_x[vb_m], vb_phi[vb_m], color="0.4", ls="--", lw=1.0,
          label="VBA baseline")
ax.loglog(sh_x[sh_mask], sh_phi_i[sh_mask], "o", mfc="none", color="C3", ms=5,
          label=r"Shumway $\Phi_i$ (air)")
ax.set_ylim(1e-4, 2e1)
ax.set_xlim(*XL); ax.set_ylim(1e-4, 1e1)
ax.set_xlabel(r"$\bar{z}$")
ax.set_ylabel("reduced bulk heat flux")
ax.legend(fontsize=8)
ax.grid(which="both", alpha=0.25)

fig.suptitle("Fig. A4 replica — legacy FD scheme (scipy), r* = 0.24, H2, "
             "T_i = 730 °C", fontsize=10)
fig.tight_layout()
p_out = os.path.join(OUT, "fig_a4_fd_replica.png")
fig.savefig(p_out, dpi=200)
print("figure written to", p_out)

# also dump the reduced bulk temperature curve for comparison with Shumway data
np.savetxt(os.path.join(OUT, "fig_a4_fd_replica_theta_m.txt"),
           np.column_stack([zbar, theta_m, p_plus, qi_red, qo_red]),
           header="zbar theta_m p+ qi_red qo_red")
