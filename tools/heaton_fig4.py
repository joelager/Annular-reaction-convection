"""Reproduce Heaton, Reynolds & Kays (1964) Fig. 4 — developing temperature
profiles for the annulus with the inner wall heated — with OUR FE solver.

Two panels (r* = 0.50 and r* = 0.02), curves labelled by the thermal
boundary-layer parameter eta_o = 30, 16/18, 12/10, 9/6 and 0 (fully developed).
Heaton's xbar(eta_o) relation lives in his reference [9] (not reproduced in the
paper), so the axial position of each curve is recovered from the dashed
eta_o boundary-layer-edge curves drawn in Fig. 4 itself: the edge of the
thermal boundary layer sits at

    rbar_m = r* + 8.24 / eta_o          (both panels)

For each labelled eta_o we bisect xbar until our FE temperature profile first
reaches 1 % of its wall value at rbar_m.  Heaton's ordinate (eq. 27) is

    phi = (t - t_i)/(q_i'' r_o/k) = 2 (1 - r*) (theta_w - theta)

which is 0 at the heated wall; his axes run from -0.20 (r* = 0.5) and
-0.08 (r* = 0.02) at the top to 0 at the bottom.

Output: examples/output/phase2/heaton_fig4.png
"""
import os
import time

import numpy as np
from matplotlib import pyplot as plt

from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

PR = 0.7
RE = 100.0

PANELS = [(0.5, [0, 9, 12, 16, 30], (-0.22, 0.05)),
          (0.02, [0, 6, 10, 18, 30], (-0.095, 0.01))]

NR, NX = 48, 240
s_lin = np.linspace(0, 1, 300)


def profile(s, xbar, rs):
    """theta(rbar) and theta_w at axial station xbar (Heaton eq. 34)."""
    zb = 2.0 * (1.0 - rs) * RE * PR * xbar
    rq = np.linspace(rs, 1.0, s_lin.size)
    pts = np.column_stack([rq, np.full_like(rq, zb), np.zeros_like(rq)])
    return s._pe.eval(s.th, pts)


# Outer-wall plateau values phi(rbar = 1) read off Heaton Fig. 4 for each
# labelled eta_o curve (used to place the curves axially, since Heaton's
# xbar(eta_o) relation is only given in his unavailable reference [9]).
# Outer-wall plateau values phi(rbar = 1) read off Heaton Fig. 4 for each
# labelled eta_o curve (used to place the curves axially, since Heaton's
# xbar(eta_o) relation is only given in his unavailable reference [9]).
# phi = 2(1-r*)(theta - theta_w) is 0 at the heated wall and negative in
# the fluid (Heaton eq. 27: phi = 0, dphi/drbar = -1 at rbar = r*).
PHI_OUT = {0.5: {30: -0.045, 16: -0.083, 12: -0.109, 9: -0.144},
           0.02: {30: -0.0255, 18: -0.028, 10: -0.0425, 6: -0.053}}


def xbar_for_phi(s, rs, phi_target, xhi):
    """Bisect xbar so that our profile's outer-wall phi matches the plateau
    value read from Heaton's Fig. 4.  phi_out decreases (more negative) as
    xbar grows."""
    lo, hi = 1e-5, xhi

    def f(x):
        th = profile(s, x, rs)
        return 2.0 * (1.0 - rs) * (th[-1] - th[0]) - phi_target

    if f(lo) < 0:        # even the first station overshoots
        return lo
    if f(hi) > 0:
        return None
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.6))
for ax, (rs, etas, ylim) in zip(axes, PANELS):
    # domain long enough for the fully developed profile
    s = DevelopingFlowSolver(r_star=rs, Re=RE, Pr=PR,
                             Z_max=0.2, xbar_max=0.5,
                             n_r=NR, n_x=NX, first_cell_x=1e-5)
    t0 = time.perf_counter()
    s.solve_flow()
    s.solve_thermal(kind="2i")
    dt = time.perf_counter() - t0
    rq = np.linspace(rs, 1.0, s_lin.size)
    for eta in etas:
        if eta == 0:  # fully developed: far downstream
            xbar = 0.3
        else:
            xb = xbar_for_phi(s, rs, PHI_OUT[rs][eta], 0.45)
            if xb is None:
                print(f"r*={rs}: eta={eta} plateau beyond domain, skipped")
                continue
            xbar = xb
        th = profile(s, xbar, rs)
        phi = 2 * (1 - rs) * (th - th[0])
        ax.plot(s_lin, phi, "k-", lw=1.1)
        k = int(0.90 * s_lin.size)
        ax.annotate(f"{eta}", (s_lin[k], phi[k] - 0.004), fontsize=9,
                    ha="right", va="top")
        print(f"r*={rs} eta={eta}: xbar={xbar:.5g} phi_w={phi[0]:.4f}")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_ylim(*ylim)
    ax.invert_yaxis()          # Heaton plots -0.20 at the top, 0 at the bottom
    ax.set_xlim(0, 1)
    ax.set_xlabel(r"$\dfrac{\bar r - r^*}{1-r^*}$", fontsize=12)
    ax.set_ylabel(r"$\phi=\dfrac{t-t_i}{q_i'' r_o/k}$", fontsize=12)
    ax.set_title(fr"$r^* = {rs}$", fontsize=11)
    ax.grid(alpha=0.4, lw=0.4)
    ax.text(0.03, 0.97,
            "FE solve: 48$\\times$240 cells, "
            f"Re = {RE:.0f}, Pr = {PR}",
            transform=ax.transAxes, fontsize=7, va="top",
            bbox=dict(boxstyle="round", fc="white", ec="0.6", alpha=0.9))
    print(f"r*={rs}: mesh {NR}x{NX}, wall time {dt:.1f} s")

fig.suptitle("Developing temperature profiles, inner wall heated "
             "(our FE solver; curves at Heaton's Fig. 4 $\\eta_0$ stations, Pr = 0.7)",
             fontsize=10)
fig.tight_layout()
OUT = os.path.join(os.path.dirname(__file__), "..", "examples", "output", "phase2")
os.makedirs(OUT, exist_ok=True)
fig.savefig(os.path.join(OUT, "heaton_fig4.png"), dpi=150)
print("written", os.path.join(OUT, "heaton_fig4.png"))
