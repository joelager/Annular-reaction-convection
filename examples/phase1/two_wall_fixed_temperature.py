"""Analytical (SciPy) thermal entry solution, annulus r* = 0.25, fixed wall temperatures on BOTH walls.

Set-up
------
Gas enters at uniform T_e.  From the inlet on, the inner wall is held at T_i and the outer wall at T_o
(constant properties, hydrodynamically fully developed Lamb flow, axial conduction neglected).

The problem is linear, so it is the superposition of Lundberg's two first-kind fundamental solutions:

    theta = a * theta^(1i) + b * theta^(1o),     a = (T_i - T_e)/(T_ref - T_e),   b = (T_o - T_e)/(T_ref - T_e)

    "1i": inner wall at 1, outer wall at 0, inlet at 0
    "1o": outer wall at 1, inner wall at 0, inlet at 0

Reduced temperature: theta = (T - T_e) / (T_ref - T_e).  The default case below is both walls at the same
temperature T_w (a = b = 1, T_ref = T_w), so theta -> 1 far downstream.

Axial coordinate: z* = (z/D_h) / (Re Pr)   (Lundberg's xbar).

Run from anywhere:   <python of the fenicsx env> examples/phase1/two_wall_fixed_temperature.py
Output: examples/output/phase1/two_wall_fixed_T_r025.png  (+ .csv with the curves)
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import matplotlib

matplotlib.use("Agg")          # headless (WSL, CI)
import matplotlib.pyplot as plt
import numpy as np

from annular_cvd.analytical.lundberg import LundbergAnalytical
from annular_cvd.reference import lundberg_tables as LT

R_STAR = 0.25


def two_wall_solution(z_star, r_star=R_STAR, a=1.0, b=1.0, solvers=None):
    """Bulk/wall temperatures and Nusselt numbers for wall temperatures a (inner), b (outer), inlet 0.

    ``a``, ``b`` are the reduced wall temperatures (T_w - T_e)/(T_ref - T_e).
    Returns a dict of arrays (theta_m, theta_i, theta_o, Phi_i, Phi_o, Nu_i, Nu_o) plus the single-wall parts.
    """
    if solvers is None:
        solvers = {k: LundbergAnalytical(r_star, kind=k) for k in ("1i", "1o")}
    ri = solvers["1i"].evaluate(z_star)
    ro = solvers["1o"].evaluate(z_star)
    out = {"z_star": np.atleast_1d(np.asarray(z_star, dtype=float)),
           "resolved": ri["resolved"] & ro["resolved"],
           "theta_m_inner_only": ri["theta_m"], "theta_m_outer_only": ro["theta_m"]}
    for key in ("theta_m", "theta_i", "theta_o", "Phi_i", "Phi_o"):
        out[key] = a * ri[key] + b * ro[key]
    with np.errstate(divide="ignore", invalid="ignore"):
        out["Nu_i"] = out["Phi_i"] / (out["theta_i"] - out["theta_m"])
        out["Nu_o"] = out["Phi_o"] / (out["theta_o"] - out["theta_m"])
    return out


def main():
    solvers = {k: LundbergAnalytical(R_STAR, kind=k) for k in ("1i", "1o")}
    z = np.logspace(-4, np.log10(2.0), 400)

    equal = two_wall_solution(z, a=1.0, b=1.0, solvers=solvers)
    # extra curves: hot inner / cold outer inlet-temperature walls, for context
    inner_hot = two_wall_solution(z, a=1.0, b=0.0, solvers=solvers)

    fd = equal["theta_m"][-1]
    print(f"r* = {R_STAR}: bulk theta at z* = {z[-1]:.1f}: {fd:.6f} (both walls at T_w -> 1)")
    print(f"           inner-wall step only, fully developed theta_m = {inner_hot['theta_m'][-1]:.6f} "
          f"(Lundberg Table 11: 0.3312)")
    for zz in (1e-3, 1e-2, 0.05, 0.1):
        k = np.argmin(abs(z - zz))
        print(f"  z* = {z[k]:.4g}:  both walls theta_m = {equal['theta_m'][k]:.4f}   "
              f"Nu_i = {equal['Nu_i'][k]:.3f}  Nu_o = {equal['Nu_o'][k]:.3f}")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))

    ax1.semilogx(z, equal["theta_m"], "k-", lw=2, label=r"both walls at $T_w$ (inner + outer step)")
    ax1.semilogx(z, equal["theta_m_inner_only"], "C0--", lw=1.3, label=r"inner wall only ($\theta_m^{(1i)}$)")
    ax1.semilogx(z, equal["theta_m_outer_only"], "C3--", lw=1.3, label=r"outer wall only ($\theta_m^{(1o)}$)")
    pts = [(r["x"], r["theta_mi"])
           for r in LT.table_rows(LT.TABLE11_FIRST_KIND_INNER_STEP, R_STAR)
           if np.isfinite(r["x"]) and r["theta_mi"] is not None]
    if pts:
        px, py = zip(*pts)
        ax1.semilogx(px, py, "o", mfc="none", color="C0", ms=5, label="Lundberg 1963, Table 11 (inner only)")
    ax1.axhline(1.0, color="grey", lw=0.6)
    ax1.set_xlabel(r"$z^* = (z/D_h)/(Re\,Pr)$")
    ax1.set_ylabel(r"reduced bulk temperature $(T_m - T_e)/(T_w - T_e)$")
    ax1.set_title(rf"Annulus $r^*={R_STAR}$, fixed wall temperatures")
    ax1.set_ylim(0, 1.05)
    ax1.legend(fontsize=8, loc="upper left")
    ax1.grid(True, which="both", alpha=0.3)

    # Nu = Phi/(theta_w - theta_m) becomes 0/0 once the gas reaches T_w: only plot where 1 - theta_m > 1e-5
    ok = (1.0 - equal["theta_m"]) > 1e-5
    ax2.semilogx(z[ok], equal["Nu_i"][ok], "C0-", label=r"$Nu_i$ (inner wall)")
    ax2.semilogx(z[ok], equal["Nu_o"][ok], "C3-", label=r"$Nu_o$ (outer wall)")
    ax2.set_xlabel(r"$z^* = (z/D_h)/(Re\,Pr)$")
    ax2.set_ylabel(r"Nusselt number ($D_h$ basis), both walls at $T_w$")
    ax2.set_title("Local Nusselt numbers")
    ax2.set_ylim(0, 30)
    ax2.legend(fontsize=8)
    ax2.grid(True, which="both", alpha=0.3)

    note = ("What this shows: both walls held at the same fixed temperature T_w - a\n"
            "linear superposition of Lundberg's two first-kind solutions.\n"
            "Left: reduced bulk temperature rises from 0 toward 1 (gas approaches T_w);\n"
            "the 'both walls' curve is the sum of the inner-only and outer-only steps.\n"
            "Open circles: Lundberg Table 11 values for the inner-only case.\n"
            "Right: local Nusselt numbers decay from the thermal-entry value toward\n"
            "the fully developed limit as the gas heats up. Axial diffusion OFF.")
    fig.text(0.5, 0.995, note, fontsize=7.4, va="top", ha="center",
             bbox=dict(boxstyle="round", fc="lightyellow", ec="0.5", alpha=0.95))
    fig.tight_layout(rect=(0, 0, 1, 0.78))
    outdir = ROOT / "examples" / "output" / "phase1"
    outdir.mkdir(parents=True, exist_ok=True)
    png = outdir / "two_wall_fixed_T_r025.png"
    fig.savefig(png, dpi=200)
    np.savetxt(outdir / "two_wall_fixed_T_r025.csv",
               np.column_stack([z, equal["theta_m"], equal["theta_m_inner_only"], equal["theta_m_outer_only"],
                                equal["Nu_i"], equal["Nu_o"]]),
               delimiter=",", header="z_star,theta_m_both,theta_m_inner_only,theta_m_outer_only,Nu_i,Nu_o",
               comments="")
    print("wrote", png)


if __name__ == "__main__":
    main()
