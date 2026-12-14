"""Effect of axial conduction on the thermal entry of the annular reactor (r* = 0.25, inner wall hot).

Reactor case taken from the notebook: r_i = 2 mm, r_o = 8 mm (D_h = 12 mm), H2 at 2 L/min and 300 K properties
(alpha = 1.554e-4 m2/s)  ->  Pe = Re Pr = U_m D_h / alpha = 13.66.   Constant properties (Phase 1).

Three models, all with the inner wall at T_i, the outer wall at the inlet temperature T_e:
  P  parabolic (axial conduction neglected), analytical Lundberg solution      [reference]
  D  axial conduction ON, inlet Dirichlet (T = T_e) AT the start of the hot wall  (the notebook's FEM set-up)
  U  axial conduction ON, gas enters far upstream, walls adiabatic upstream of the step (gas can be pre-heated
     by conduction ahead of the hot section)

Output (examples/output/phase1/): axial_diffusion_reactor.png, axial_diffusion_pe_sweep.png, axial_diffusion_summary.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from annular_cvd.analytical.lundberg import LundbergAnalytical
from annular_cvd.parameters import AnnulusParameters
from annular_cvd.solvers.lundberg import LundbergSolver

R_STAR = 0.25
PE_REACTOR = 13.66
D_H_MM = 12.0
THETA_FD = 0.331197             # fully developed bulk value, r* = 0.25, inner wall step
X_MAX = 0.5
PE_SWEEP = [1.0, 3.0, 13.66, 30.0, 100.0, 300.0, 1000.0]


def x_max_for(Pe):
    """Domain long enough (in z/D_h) that the natural outlet condition is harmless: at least 4 D_h downstream."""
    return max(X_MAX, 4.0 / Pe)


def make_params(Pe, upstream: bool, n_r=40, n_x=150, n_x_up=80):
    p = AnnulusParameters(r_star=R_STAR, Pe=Pe, include_axial_diffusion=True, n_r=n_r, n_x=n_x,
                          x_max=x_max_for(Pe), first_cell_x=2e-5)
    if upstream:
        c = p.axial_coefficient
        p.x_min = -max(0.02, 27.0 * c)        # about 12 upstream decay lengths (decay length ~ c / 0.444)
        p.n_x_up = n_x_up
        p.upstream_wall = "adiabatic"
    return p


def first_crossing(x, y, level):
    """Smallest x where y crosses ``level`` (log-linear interpolation of the monotone rising part)."""
    idx = np.nonzero((y[:-1] < level) & (y[1:] >= level))[0]
    if len(idx) == 0:
        return np.nan
    i = idx[0]
    t = (level - y[i]) / (y[i + 1] - y[i])
    return x[i] + t * (x[i + 1] - x[i])


def run(Pe, n_r=40, n_x=150, n_x_up=80):
    xs = np.unique(np.concatenate([np.logspace(-5, np.log10(x_max_for(Pe)), 250), [0.01]]))   # 0.01 exactly
    ref = LundbergAnalytical(R_STAR, "1i").evaluate(xs)
    sD = LundbergSolver(make_params(Pe, False, n_r, n_x, n_x_up))
    eD = sD.evaluate(xs)
    pU = make_params(Pe, True, n_r, n_x, n_x_up)
    sU = LundbergSolver(AnnulusParameters(**{k: getattr(pU, k) for k in pU.__dataclass_fields__ if pU.__dataclass_fields__[k].init}))
    xu = -np.logspace(-5, np.log10(-pU.x_min), 150)[::-1]
    eU_down = sU.evaluate(xs)
    eU_up = sU.evaluate(xu)
    return dict(Pe=Pe, c=pU.axial_coefficient, xs=xs, ref=ref, D=eD, U=eU_down, xu=xu, U_up=eU_up, x_min=pU.x_min)


def main():
    outdir = ROOT / "examples" / "output" / "phase1"
    outdir.mkdir(parents=True, exist_ok=True)
    results = {}
    rows = []
    print(f"{'Pe':>7} {'c':>9} | {'theta_m(x=0.01) P / D / U':>28} | {'x90 P / D / U':>26} | "
          f"{'theta_m(0-)/fd':>14} {'preheat 1% (Dh)':>16}")
    for Pe in PE_SWEEP:
        r = run(Pe)
        results[Pe] = r
        xs = r["xs"]
        thP, thD, thU = r["ref"]["theta_m"], r["D"]["theta_m"], r["U"]["theta_m"]
        k = int(np.nonzero(xs == 0.01)[0][0])
        x90 = [first_crossing(xs, th, 0.9 * THETA_FD) for th in (thP, thD, thU)]
        th_step = r["U_up"]["theta_m"][-1]                 # theta_m just upstream of the step (x = -1e-5)
        # distance upstream of the step (in D_h) at which theta_m has fallen to 1 % of the fully developed value
        up = r["U_up"]["theta_m"][::-1]                    # from the step going upstream
        xu = -r["xu"][::-1]
        if up[0] < 0.01 * THETA_FD:
            pre = 0.0                                      # already below 1 % at the step
        else:
            pre = first_crossing(xu, -up, -0.01 * THETA_FD) * Pe
        rows.append((Pe, r["c"], thP[k], thD[k], thU[k], *x90, th_step / THETA_FD, pre))
        print(f"{Pe:7.2f} {r['c']:9.2e} | {thP[k]:8.4f} {thD[k]:8.4f} {thU[k]:8.4f} | "
              f"{x90[0]:8.4f} {x90[1]:8.4f} {x90[2]:8.4f} | {th_step / THETA_FD:14.4f} {pre:16.3f}")
    np.savetxt(outdir / "axial_diffusion_summary.csv", np.array(rows), delimiter=",", comments="",
               header="Pe,c,theta_m_x0.01_parabolic,theta_m_x0.01_dirichlet,theta_m_x0.01_upstream,"
                      "x90_parabolic,x90_dirichlet,x90_upstream,theta_m_step_over_fd,preheat_len_1pct_in_Dh")

    # ------------------------------------------------------------------ reactor figure (Pe = 13.66)
    r = results[PE_REACTOR]
    scale = D_H_MM * PE_REACTOR                       # z[mm] = xbar * D_h * Pe
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.4))
    a1.plot(r["xs"] * scale, r["ref"]["theta_m"], "k-", lw=2, label="parabolic (no axial conduction)")
    a1.plot(r["xs"] * scale, r["D"]["theta_m"], "C3--", lw=1.8, label="axial conduction, inlet at step (notebook set-up)")
    a1.plot(np.concatenate([r["xu"], r["xs"]]) * scale,
            np.concatenate([r["U_up"]["theta_m"], r["U"]["theta_m"]]), "C0-.", lw=1.8,
            label="axial conduction, gas enters far upstream")
    a1.axvline(0, color="grey", lw=0.8)
    a1.axhline(THETA_FD, color="grey", ls=":", lw=0.8)
    a1.set_xlim(-10, 60)
    a1.set_xlabel("z [mm]  (hot inner wall starts at z = 0)")
    a1.set_ylabel(r"$(T_m - T_e)/(T_i - T_e)$")
    a1.set_title(f"Reactor case: r*=0.25, D_h = 12 mm, Pe = {PE_REACTOR}")
    a1.legend(fontsize=8, loc="upper right")
    a1.grid(alpha=0.3)

    a2.semilogx(r["xs"], r["ref"]["theta_m"], "k-", lw=2, label="parabolic")
    a2.semilogx(r["xs"], r["D"]["theta_m"], "C3--", lw=1.8, label="axial, inlet at step")
    a2.semilogx(r["xs"], r["U"]["theta_m"], "C0-.", lw=1.8, label="axial, far upstream inlet")
    a2.set_xlabel(r"$z^* = (z/D_h)/(Re\,Pr)$")
    a2.set_ylabel(r"$(T_m - T_e)/(T_i - T_e)$")
    a2.set_title("Same, in Lundberg's coordinate")
    a2.legend(fontsize=8)
    a2.grid(True, which="both", alpha=0.3)
    note = ("What this shows: bulk gas temperature in the reactor geometry (D_h = 12 mm,\n"
            "Pe = 13.66, inner wall hot from z = 0). Three models:\n"
            "  black - parabolic, axial conduction OFF (Lundberg reference);\n"
            "  red   - axial conduction ON, inlet Dirichlet at the step (old notebook set-up);\n"
            "  blue  - axial conduction ON, gas enters far upstream (adiabatic upstream walls,\n"
            "          gas pre-heats by conduction ahead of the hot section).\n"
            "Left: physical coordinate z; right: Lundberg's z*. At this Pe axial conduction\n"
            "shifts the heating downstream and matters at the few-percent level.")
    fig.text(0.5, 0.995, note, fontsize=7.4, va="top", ha="center",
             bbox=dict(boxstyle="round", fc="lightyellow", ec="0.5", alpha=0.95))
    fig.tight_layout(rect=(0, 0, 1, 0.78))
    fig.savefig(outdir / "axial_diffusion_reactor.png", dpi=200)

    # ------------------------------------------------------------------ Pe sweep figure
    fig, (b1, b2) = plt.subplots(1, 2, figsize=(12, 4.4))
    for Pe, col in zip(PE_SWEEP, plt.cm.viridis(np.linspace(0, 0.9, len(PE_SWEEP)))):
        rr = results[Pe]
        b1.semilogx(rr["xs"] * Pe, rr["D"]["theta_m"] / rr["ref"]["theta_m"], color=col, label=f"Pe = {Pe:g}")
    b1.set_xlabel(r"$z/D_h$")
    b1.set_ylabel(r"$\theta_m^{axial} / \theta_m^{parabolic}$  (inlet at step)")
    b1.set_title("Axial conduction slows the heating (inlet at the step)")
    b1.set_ylim(0, 1.05)
    b1.legend(fontsize=8)
    b1.grid(True, which="both", alpha=0.3)

    arr = np.array(rows)
    b2.loglog(arr[:, 0], np.abs(arr[:, 3] / arr[:, 2] - 1), "o-", color="C3", label=r"inlet at step, $\theta_m(z^*=0.01)$")
    b2.loglog(arr[:, 0], np.abs(arr[:, 4] / arr[:, 2] - 1), "s-", color="C0", label=r"far upstream, $\theta_m(z^*=0.01)$")
    b2.loglog(arr[:, 0], np.abs(arr[:, 6] / arr[:, 5] - 1), "o--", color="C3", mfc="none", label=r"inlet at step, $z^*_{90}$")
    b2.loglog(arr[:, 0], np.abs(arr[:, 7] / arr[:, 5] - 1), "s--", color="C0", mfc="none", label=r"far upstream, $z^*_{90}$")
    b2.axvline(PE_REACTOR, color="grey", lw=0.8)
    b2.text(PE_REACTOR * 1.05, b2.get_ylim()[0] * 3, "reactor", rotation=90, fontsize=8)
    b2.set_xlabel("Pe = Re Pr")
    b2.set_ylabel("relative difference to the parabolic solution")
    b2.set_title("Effect of axial conduction vs Pe")
    b2.legend(fontsize=8)
    b2.grid(True, which="both", alpha=0.3)
    note = ("What this shows: when does axial conduction matter? Left: ratio of bulk\n"
            "temperature with axial conduction (inlet at step) to the parabolic solution,\n"
            "vs z/D_h - values below 1 mean axial conduction slows the heating. Right:\n"
            "relative difference to parabolic at z*=0.01 and at the 90% heating point,\n"
            "vs Pe = Re*Pr; grey line = the reactor value Pe = 13.66. Effect shrinks as\n"
            "1/Pe and is negligible for Pe > ~100.")
    fig.text(0.012, 0.985, note, fontsize=7.4, va="top", ha="left",
             bbox=dict(boxstyle="round", fc="lightyellow", ec="0.5", alpha=0.95))
    fig.tight_layout(rect=(0, 0, 1, 0.78))
    fig.savefig(outdir / "axial_diffusion_pe_sweep.png", dpi=200)
    print("wrote figures and csv to", outdir)


if __name__ == "__main__":
    main()
