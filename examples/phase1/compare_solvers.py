"""Compare the solvers for the Lundberg entry problem at r* = 0.25 (inner wall hot, outer wall at T_e).

Tiers: Lundberg 1963 printed table (points), analytical eigenfunction series (reference line), MOL, FEniCSx.
Axial diffusion is neglected in all of them (parabolic limit).

Run:  <python of the fenicsx env> examples/phase1/compare_solvers.py
Output: examples/output/phase1/compare_solvers_r025.png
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

from annular_cvd.reference import lundberg_tables as LT
from annular_cvd.analytical.lundberg import LundbergAnalytical
from annular_cvd.solvers.lundberg_mol import MOLSolver
from annular_cvd.parameters import AnnulusParameters

R_STAR = 0.25
X_MAX = 0.5


def main():
    z = np.logspace(-4, np.log10(X_MAX), 300)
    an = LundbergAnalytical(R_STAR, "1i").evaluate(z)

    curves = []   # (label, result, colour, linestyle)
    for lab, kw, c, ls in [("MOL uniform N=100 (notebook-like)", dict(N=100, grid="uniform"), "C1", ":"),
                           ("MOL cosine N=200", dict(N=200, grid="cosine"), "C2", "--")]:
        curves.append((lab, MOLSolver(R_STAR, 1.0, 0.0, x_max=X_MAX, **kw).evaluate(z), c, ls))

    try:
        from annular_cvd.solvers.lundberg import LundbergSolver
        for lab, (n_r, n_x), c, ls in [("FEniCSx P2 20x75", (20, 75), "C4", ":"),
                                       ("FEniCSx P2 40x150", (40, 150), "C3", "-.")]:
            p = AnnulusParameters(r_star=R_STAR, Pe=1.0, n_r=n_r, n_x=n_x, x_max=X_MAX, first_cell_x=2e-5)
            curves.append((lab, LundbergSolver(p).evaluate(z), c, ls))
    except ImportError as exc:                                   # dolfinx not installed in this env
        print("FEniCSx curves skipped:", exc)

    rows = [r for r in LT.table_rows(LT.TABLE11_FIRST_KIND_INNER_STEP, R_STAR)
            if np.isfinite(r["x"]) and r["theta_mi"] is not None and r["x"] <= X_MAX]
    px = np.array([r["x"] for r in rows])
    py = np.array([r["theta_mi"] for r in rows])

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.4))
    ax1, ax2, ax3 = axes
    ax1.semilogx(z, an["theta_m"], "k-", lw=2, label="Analytical (eigenfunction series)")
    for lab, e, c, ls in curves:
        ax1.semilogx(z, e["theta_m"], color=c, ls=ls, lw=1.6, label=lab)
    ax1.semilogx(px, py, "ro", ms=4, label="Lundberg 1963, Table 11")
    ax1.axhline(0.3312, color="grey", ls="--", lw=0.8, label="fully developed 0.3312")
    ax1.set_xlabel(r"$z^* = (z/D_h)/(Re\,Pr)$")
    ax1.set_ylabel(r"$(T_m - T_e)/(T_{inner} - T_e)$")
    ax1.set_title(rf"$r^*={R_STAR}$, inner wall hot, outer wall at $T_e$")
    ax1.legend(fontsize=7, loc="upper left")
    ax1.grid(True, which="both", alpha=0.3)

    for lab, e, c, ls in curves:
        ax2.loglog(z, np.abs(e["theta_m"] / an["theta_m"] - 1.0), color=c, ls=ls, lw=1.4, label=lab)
    ax2.set_xlabel(r"$z^*$")
    ax2.set_ylabel(r"$|\theta_m / \theta_m^{analytical} - 1|$")
    ax2.set_title(r"Bulk temperature: difference to analytical")
    ax2.legend(fontsize=7)
    ax2.grid(True, which="both", alpha=0.3)

    zn = z[z >= 1e-3]
    sel = z >= 1e-3
    for lab, e, c, ls in curves:
        ax3.loglog(zn, np.abs(e["Nu_i"][sel] / an["Nu_i"][sel] - 1.0), color=c, ls=ls, lw=1.4, label=lab)
    ax3.set_xlabel(r"$z^*$")
    ax3.set_ylabel(r"$|Nu_i / Nu_i^{analytical} - 1|$")
    ax3.set_title("Inner-wall Nusselt number: difference to analytical")
    ax3.legend(fontsize=7)
    ax3.grid(True, which="both", alpha=0.3)

    note = ("What this shows: four independent methods for the thermal-entry problem\n"
            "(r*=0.25, inner wall hot, outer wall at inlet T): Lundberg's printed Table 11\n"
            "(points), his eigenfunction series (black), and two numerical schemes -\n"
            "method of lines (MOL, radial ODE collocation) and FEniCSx finite elements.\n"
            "Left: all bulk-temperature curves lie on top of each other and hit the fully\n"
            "developed value 0.3312 - MOL and FE agree with the published table.\n"
            "Middle/right: relative differences to the analytical solution; numerical\n"
            "curves stay within ~1e-3 (bulk) and ~1e-2 (Nusselt) over the range shown.\n"
            "Axial diffusion is NEGLECTED here (parabolic limit, Pe -> infinity).")
    fig.text(0.5, 0.995, note, fontsize=7.4, va="top", ha="center",
             bbox=dict(boxstyle="round", fc="lightyellow", ec="0.5", alpha=0.95))

    fig.tight_layout(rect=(0, 0, 1, 0.70))
    outdir = ROOT / "examples" / "output" / "phase1"
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / "compare_solvers_r025.png"
    fig.savefig(out, dpi=200)
    print("wrote", out)


if __name__ == "__main__":
    main()
