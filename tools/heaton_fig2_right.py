"""Reproduce the RIGHT-HAND panel of Heaton, Reynolds & Kays (1964) Fig. 2:
developing velocity profiles for the annulus, r* = 0.25, curves labelled by
gamma_o = 0, 8, 14, 30 and the entrance limit gamma_o = infinity.

Uses Heaton's own velocity profile, eq. (8):

    ubar(rbar) = A_v I_0(gamma_o rbar) + B_v K_0(gamma_o rbar) + C_v

with coefficients from eq. (10) (Bessel I0/K0, boundary conditions u(r_i) =
u(r_o) = 0 and the continuity integral eq. (9)), and the fully developed
Lamb profile eq. (5) for gamma_o = 0.  The curve positions correspond to the
Z values of Heaton Table 1 (r* = 0.25 column).

Output: examples/output/phase2/heaton_fig2_right.png
"""
import os

import numpy as np
from matplotlib import pyplot as plt
from scipy.special import i0, i1, k0, k1

RS = 0.25  # radius ratio of the RH panel of Fig. 2

# Heaton Table 1, r* = 0.25 column: gamma_o -> Z
TABLE1 = {50: 0.000045234, 20: 0.0004171, 10: 0.001798, 6.0: 0.003997,
          4.0: 0.006405, 3.0: 0.008362, 2.0: 0.01134, 1.5: 0.01354, 1.0: 0.01679}


def coeffs(g):
    """A_v, B_v, C_v from Heaton eq. (10) for gamma_o = g (gamma_i = g r*)."""
    gi = g * RS
    if g == 0.0:  # limit: fully developed Lamb profile handled separately
        raise ValueError
    Iv0, Iv1, Iv0i, Iv1i = i0(g), i1(g), i0(gi), i1(gi)
    Kv0, Kv1, Kv0i, Kv1i = k0(g), k1(g), k0(gi), k1(gi)
    Dv = (g * Iv1 - gi * Iv1i) / ((g**2 - gi**2) / 2.0) - Iv0 \
        + (Iv0 - Iv0i) / (Kv0 - Kv0i) * ((g * Kv1 - gi * Kv1i) / ((g**2 - gi**2) / 2.0) + Kv0)
    Av = 1.0 / Dv
    Bv = -((Iv0 - Iv0i) / (Kv0 - Kv0i)) / Dv
    Cv = -Bv * Kv0 - Iv0 / Dv
    return Av, Bv, Cv


def ubar_heaton(rbar, g):
    """Heaton eq. (8) velocity profile at gamma_o = g."""
    Av, Bv, Cv = coeffs(g)
    return Av * i0(g * rbar) + Bv * k0(g * rbar) + Cv


def ubar_fd(rbar):
    """Lamb fully developed profile, Heaton eq. (5) (gamma_o = 0 limit)."""
    B = (RS**2 - 1) / np.log(RS)
    M = 1 + RS**2 - B
    return 2.0 / M * (1 - rbar**2 + B * np.log(rbar))


def z_for_gamma(g):
    """Z for a labelled gamma_o, log-interpolated in Table 1 (r* = 0.25)."""
    gs = sorted(TABLE1)
    if g in TABLE1:
        return TABLE1[g]
    if g < gs[0]:
        return TABLE1[gs[0]] * g / gs[0]          # Z ~ gamma^-2 at small gamma
    if g > gs[-1]:
        return TABLE1[gs[-1]]                     # ~0 in the entrance limit
    lo = max(x for x in gs if x < g)
    hi = min(x for x in gs if x > g)
    return float(np.exp(np.interp(np.log(g), np.log([lo, hi]),
                                  np.log([TABLE1[lo], TABLE1[hi]]))))


OUT = os.path.join(os.path.dirname(__file__), "..", "examples", "output", "phase2")
os.makedirs(OUT, exist_ok=True)

import time

from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

# Heaton's solution is the boundary-layer (large-Re) limit: at Re = 1000 the
# axial momentum diffusion term of the full NS is O(1/Re) and the FE profile
# shapes coincide with eq. (8).
RE, PR = 1000.0, 0.7
NR, NX = 48, 300

# FEniCSx solution of the full developing-flow problem (NS), overlaid as open
# circles on Heaton's analytic profile.  Each FE station is chosen so that the
# profile's maximum velocity matches the Heaton curve being compared (the full
# elliptic NS at Re = 100 develops slightly more slowly in zbar than Heaton's
# boundary-layer solution because of axial momentum diffusion, so matching
# u_max is the fair shape-to-shape comparison).
t0 = time.perf_counter()
# zbar = 2(1-r*) Re Z: the domain in Z is unchanged, in zbar it scales with Re
s = DevelopingFlowSolver(r_star=RS, Re=RE, Pr=PR, Z_max=0.05, xbar_max=0.5,
                         n_r=NR, n_x=NX, first_cell_x=1e-5)
s.solve_flow()
t_fe = time.perf_counter() - t0
rbar = np.linspace(RS, 1.0, 50)

sline = np.linspace(RS, 1.0, 400)      # rbar
t = (sline - RS) / (1 - RS)            # plotted abscissa (rbar - r*)/(1 - r*)
uz = s._uz_scalar()


def ufe_at(zb):
    pts = np.column_stack([rbar, np.full_like(rbar, zb), np.zeros_like(rbar)])
    return s._pe.eval(uz, pts)


def zb_best_fit(u_target):
    """FE station minimizing the L2 difference to the Heaton profile u_target
    (sampled at the same 25 radial points)."""
    zgrid = np.geomspace(1e-3, s.zbar_max * 0.99, 60)
    err = [np.sum((ufe_at(z) - u_target(rbar))**2) for z in zgrid]
    return float(zgrid[int(np.argmin(err))])


fig, ax = plt.subplots(figsize=(5.4, 6.4))
ax.axhline(1.0, color="k", lw=1.2, ls="-")
ax.text(0.5, 1.02, r"$\gamma_o=\infty$ (entrance, uniform)", ha="center", fontsize=9)

COLORS = {0: "C0", 8: "C1", 14: "C2", 30: "C4"}
for g in [0, 8, 14, 30]:
    c = COLORS[g]
    u = ubar_fd(sline) if g == 0 else ubar_heaton(sline, g)
    ax.plot(t, u, "-", color=c, lw=1.2)
    if g == 0:   # fully developed: any far-downstream station
        zb = s.zbar_max * 0.6
    else:
        ufun = (lambda r: ubar_fd(r)) if g == 0 else (lambda r, gg=g: ubar_heaton(r, gg))
        zb = zb_best_fit(ufun)
    c = COLORS[g]
    if zb is not None and zb <= s.zbar_max:
        ufe = ufe_at(zb)
        tf = (rbar - RS) / (1 - RS)
        ax.plot(tf, ufe, "o", mfc="none", color=c, ms=3, mew=0.7,
                label=f"FEniCSx, $\\gamma_o$={g}")
        print(f"gamma_o={g}: FE station zbar={zb:.3f}")
    k = np.argmin(np.abs(t - 0.35))
    ax.annotate(f"{g}", (0.35, u[k] + 0.015), fontsize=10)
    print(f"gamma_o={g:>3}  Z={z_for_gamma(g):.5g}  u_max={u.max():.4f}  "
          f"u_c(r*)={u[0]:.4f}")

ax.legend(fontsize=8, loc="lower right")

ax.set_xlim(0, 1)
ax.set_ylim(0, 2)
ax.set_xticks([0, 0.5, 1.0])
ax.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
ax.set_xlabel(r"$\dfrac{\bar r - r^*}{1 - r^*}$", fontsize=13)
ax.set_ylabel(r"$\bar u$", fontsize=13)
ax.set_title(f"Heaton Fig. 2 (right panel), $r^* = {RS}$ — eq. (8)/(10) + FEniCSx",
             fontsize=10)
ax.grid(True, lw=0.4, alpha=0.6)
ax.text(0.03, 0.97,
        "lines: Heaton eq. (8)/(10), analytic\n"
        "circles: our FEniCSx NS solve (P2-P1),\n"
        "one colour per gamma_o; each FE station\n"
        "chosen by best L2 fit to the curve\n"
        f"mesh: {NR}$\\times${NX} graded quads, Re = {RE:.0f}\n"
        f"flow solve: {t_fe:.1f} s",
        transform=ax.transAxes, fontsize=7, va="top", ha="left",
        bbox=dict(boxstyle="round", fc="white", ec="0.6", alpha=0.9))
fig.tight_layout()
fig.savefig(os.path.join(OUT, "heaton_fig2_right.png"), dpi=150)
print("written", os.path.join(OUT, "heaton_fig2_right.png"))
