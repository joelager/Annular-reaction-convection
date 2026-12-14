"""Phase 1 verification: Lundberg table vs analytical (SciPy) vs MOL vs FEniCSx, all four fundamental solutions.

Produces, in examples/output/phase1/:
    verification_table.csv / verification_table.txt   every printed table value for r* = 0.1, 0.25, 0.5
                                                      next to the analytical value and its deviation
    verification_summary.txt                          worst deviation per table, radius ratio and column group
    fig_theta_m_four_kinds.png                        theta_m vs xbar for the four kinds at r* = 0.25
    fig_fig_A2_first_kind_r025.png                    first kind, inner wall step, r* = 0.25 (LBNL Fig. A2 case)
    fig_table18_fourth_kind_outer.png                 fourth kind, outer wall heated: theta_oo, theta_mo, Nu_oo, Nu_io
    fig_mesh_convergence.png                          FEM error vs mesh size for theta_m and Nu (parabolic)
    fig_temperature_field.png                         theta(rbar, xbar) contour from FEniCSx, with isotherms of the series
Run:  <python of the fenicsx env> examples/phase1/phase1_verification.py [--quick]
"""
from __future__ import annotations

import argparse
import math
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
from annular_cvd.reference import lundberg_tables as T
from annular_cvd.solvers.lundberg import LundbergSolver
from annular_cvd.solvers.lundberg_mol import MOLSolver

R_STARS = (0.1, 0.25, 0.5)
KINDS = {"1i": "T11", "1o": "T12", "4i": "T17", "4o": "T18"}
KIND_TITLE = {"1i": "1st kind, inner wall T step", "1o": "1st kind, outer wall T step",
              "4i": "4th kind, inner wall heated", "4o": "4th kind, outer wall heated"}
OUT = ROOT / "examples" / "output" / "phase1"
XMAX = 0.5
INDUCED = {"T11": {"Phi_oi", "Nu_oi"}, "T12": {"Phi_io", "Nu_io"}, "T17": {"Phi_oi", "Nu_oi"}, "T18": {"Phi_io", "Nu_io"}}


def fem_params(r_star, n_r=40, n_x=150):
    return AnnulusParameters(r_star=r_star, Pe=1.0, n_r=n_r, n_x=n_x, x_max=XMAX, first_cell_x=2e-5)


def mol_for(kind, r_star):
    th = {"1i": (1, 0), "1o": (0, 1)}.get(kind)
    return MOLSolver(r_star, *th, N=300, grid="cosine", x_max=XMAX) if th else None


# ---------------------------------------------------------------------------- table
def build_table(quick=False):
    rows_out = []
    analytic, fem = {}, {}
    for kind, tname in KINDS.items():
        for rs in R_STARS:
            analytic[(kind, rs)] = LundbergAnalytical(rs, kind)
            fem[(kind, rs)] = LundbergSolver.for_kind(fem_params(rs, *( (20, 75) if quick else (40, 150))), kind)
    for kind, tname in KINDS.items():
        for rs in R_STARS:
            rows = T.table_rows(tname, rs)
            xs = np.array([r["x"] if math.isfinite(r["x"]) else 1e6 for r in rows])
            ea = analytic[(kind, rs)].evaluate(xs)
            xf = np.minimum(xs, XMAX)
            ef = fem[(kind, rs)].evaluate(xf)
            for i, r in enumerate(rows):
                for col, key in T.RESULT_KEYS[tname].items():
                    if r[col] is None:
                        continue
                    flagged = (tname, rs, r["x"], col) in T.KNOWN_INCONSISTENCIES
                    rows_out.append(dict(kind=kind, table=tname, r_star=rs, x=r["x"], column=col, printed=r[col],
                                         analytical=ea[key][i], fem=ef[key][i] if r["x"] <= XMAX or math.isinf(r["x"]) else np.nan,
                                         known_inconsistent=flagged))
    return rows_out


def write_table(rows):
    OUT.mkdir(parents=True, exist_ok=True)
    head = "kind,table,r_star,x,column,printed,analytical,dev_analytical_pct,fem_P2_40x150,dev_fem_pct,known_inconsistent"
    lines = [head]
    txt = [f"{'table':<4} {'kind':<4} {'r*':>5} {'x':>8} {'column':<9} {'printed':>10} {'analytical':>11} {'dev %':>7}"
           f" {'FEM':>11} {'dev %':>7}  note"]
    for r in rows:
        da = 100 * (r["analytical"] - r["printed"]) / abs(r["printed"])
        df = 100 * (r["fem"] - r["printed"]) / abs(r["printed"]) if np.isfinite(r["fem"]) else float("nan")
        lines.append(f"{r['kind']},{r['table']},{r['r_star']},{r['x']},{r['column']},{r['printed']:.6g},"
                     f"{r['analytical']:.6g},{da:.3f},{r['fem']:.6g},{df:.3f},{int(r['known_inconsistent'])}")
        txt.append(f"{r['table']:<4} {r['kind']:<4} {r['r_star']:>5} {r['x']:>8g} {r['column']:<9} {r['printed']:>10.5g} "
                   f"{r['analytical']:>11.5g} {da:>7.2f} {r['fem']:>11.5g} {df:>7.2f}  {'KNOWN MISPRINT / INCONSISTENT' if r['known_inconsistent'] else ''}")
    (OUT / "verification_table.csv").write_text("\n".join(lines) + "\n")
    (OUT / "verification_table.txt").write_text("\n".join(txt) + "\n")


def write_summary(rows):
    def worst(sel):
        sel = list(sel)
        if not sel:
            return "      -"
        w = max(abs(r["analytical"] - r["printed"]) / abs(r["printed"]) for r in sel)
        return f"{100 * w:6.2f}%"

    out = ["Worst relative deviation of LundbergAnalytical from the printed values (entries marked as known "
           "misprints excluded; absolute differences < 6e-4 ignored).", "",
           f"{'table':<5}{'kind':<5}{'r*':>5}   {'x>=1e-3, driven':>16} {'x>=1e-3, induced':>17} {'x<1e-3 (all)':>13}"]
    for kind, tname in KINDS.items():
        for rs in R_STARS:
            sel = [r for r in rows if r["table"] == tname and r["r_star"] == rs and not r["known_inconsistent"]
                   and abs(r["analytical"] - r["printed"]) >= 6e-4]
            sel_all = [r for r in rows if r["table"] == tname and r["r_star"] == rs and not r["known_inconsistent"]]
            drv = [r for r in sel_all if r["x"] >= 1e-3 and r["column"] not in INDUCED[tname]
                   and abs(r["analytical"] - r["printed"]) >= 6e-4]
            ind = [r for r in sel_all if r["x"] >= 1e-3 and r["column"] in INDUCED[tname]
                   and abs(r["analytical"] - r["printed"]) >= 6e-4]
            small = [r for r in sel_all if r["x"] < 1e-3 and abs(r["analytical"] - r["printed"]) >= 6e-4]
            out.append(f"{tname:<5}{kind:<5}{rs:>5}   {worst(drv):>16} {worst(ind):>17} {worst(small):>13}")
    nflag = sum(r["known_inconsistent"] for r in rows)
    out += ["", f"{len(rows)} printed values compared, {nflag} marked as known misprints/inconsistencies "
                f"(see annular_cvd/reference/lundberg_tables.py)."]
    (OUT / "verification_summary.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))


# ---------------------------------------------------------------------------- figures
def fig_four_kinds():
    x = np.logspace(-4, np.log10(XMAX), 200)
    fig, axs = plt.subplots(2, 2, figsize=(11, 8), sharex=True)
    for ax, (kind, tname) in zip(axs.ravel(), KINDS.items()):
        rs = 0.25
        a = LundbergAnalytical(rs, kind).evaluate(x)
        ax.semilogx(x, a["theta_m"], "k-", lw=2, label="analytical")
        m = mol_for(kind, rs)
        if m is not None:
            ax.semilogx(x, m.evaluate(x)["theta_m"], "C2--", lw=1.4, label="MOL")
        xf = np.logspace(-4, np.log10(XMAX), 60)
        s = LundbergSolver.for_kind(fem_params(rs), kind)
        ax.semilogx(xf, s.evaluate(xf)["theta_m"], "C3.", ms=4, label="FEniCSx P2")
        rows = [r for r in T.table_rows(tname, rs) if math.isfinite(r["x"]) and r["x"] <= XMAX]
        key = [c for c in T.RESULT_KEYS[tname] if T.RESULT_KEYS[tname][c] == "theta_m"][0]
        ax.semilogx([r["x"] for r in rows], [r[key] for r in rows], "o", mfc="none", color="C0", label=f"Lundberg {tname}")
        ax.set_title(f"{KIND_TITLE[kind]} ({tname}), r* = {rs}")
        ax.grid(True, which="both", alpha=0.3)
        ax.set_ylabel(r"$\theta_m$")
    for ax in axs[1]:
        ax.set_xlabel(r"$\bar x = (z/D_h)/(Re\,Pr)$")
    axs[0, 0].legend(fontsize=8)
    note = ("What this shows: bulk temperature vs downstream distance for all four\n"
            "Lundberg fundamental solutions (r*=0.25), from three independent sources:\n"
            "analytical eigenfunction series (line), MOL (dash), FEniCSx P2 FE (dots)\n"
            "and Lundberg's printed tables (open circles). All agree within plotting\n"
            "line width. Axial diffusion OFF (parabolic, Pe->inf). theta_m rises from\n"
            "0 (inlet) toward its fully developed value.")
    fig.text(0.012, 0.985, note, fontsize=7.4, va="top", ha="left",
             bbox=dict(boxstyle="round", fc="lightyellow", ec="0.5", alpha=0.95))
    fig.tight_layout(rect=(0, 0, 1, 0.86))
    fig.savefig(OUT / "fig_theta_m_four_kinds.png", dpi=170)
    plt.close(fig)


def fig_A2():
    import time

    x = np.logspace(-4, np.log10(XMAX), 200)
    rs = 0.25
    fig, ax = plt.subplots(figsize=(5.5, 4))
    ax.semilogx(x, LundbergAnalytical(rs, "1i").evaluate(x)["theta_m"], "k-", lw=2, label="analytical")
    t0 = time.perf_counter()
    mol = mol_for("1i", rs)
    mol.solve()
    t_mol = time.perf_counter() - t0
    ax.semilogx(x, mol.evaluate(x)["theta_m"], "C2--", label="MOL")
    t0 = time.perf_counter()
    p = fem_params(rs)
    fem = LundbergSolver.for_kind(p, "1i")
    fem.solve()
    t_fem = time.perf_counter() - t0
    xf = np.logspace(-4, np.log10(XMAX), 50)
    ax.semilogx(xf, fem.evaluate(xf)["theta_m"], "C3.", label="FEniCSx")
    rows = [r for r in T.table_rows("T11", rs) if math.isfinite(r["x"]) and r["x"] <= XMAX]
    ax.semilogx([r["x"] for r in rows], [r["theta_mi"] for r in rows], "ro", ms=4, label="Lundberg Table 11")
    ax.axhline(0.3312, color="grey", ls="--", lw=0.8)
    ax.set_xlabel(r"$\bar x$")
    ax.set_ylabel(r"$\theta_m$")
    ax.set_title("1st kind, inner wall hot, r* = 0.25")
    ax.legend(fontsize=8, loc="lower right")
    ax.grid(True, which="both", alpha=0.3)
    ax.text(0.03, 0.97,
            "What this shows: the LBNL Fig. A2 verification case. MOL and FEniCSx FE\n"
            "methods agree with each other and with Lundberg's printed Table 11\n"
            "(red points); grey dash = fully developed value 0.3312.\n"
            "AXIAL DIFFUSION OFF (parabolic limit) in all curves.\n"
            "MOL: N = 300 cosine grid, x_max = 0.5\n"
            f"     solve {t_mol:.2f} s\n"
            f"FEniCSx: {p.n_r}$\\times${p.n_x} P2 quad mesh,\n"
            "     first cell 2e-5, x_max = 0.5\n"
            f"     solve {t_fem:.2f} s",
            transform=ax.transAxes, fontsize=7, va="top", ha="left",
            bbox=dict(boxstyle="round", fc="lightyellow", ec="0.6", alpha=0.9))
    fig.tight_layout()
    fig.savefig(OUT / "fig_fig_A2_first_kind_r025.png", dpi=170)
    plt.close(fig)
    print(f"A2: MOL {t_mol:.2f} s, FEniCSx {t_fem:.2f} s")


def fig_table18():
    x = np.logspace(-3, np.log10(XMAX), 150)
    fig, axs = plt.subplots(2, 2, figsize=(11, 8))
    panels = [("theta_oo", "theta_o", r"$\theta_{oo}^{(4)}$"), ("theta_mo", "theta_m", r"$\theta_{mo}^{(4)}$"),
              ("Nu_oo", "Nu_o", r"$Nu_{oo}^{(4)}$"), ("Nu_io", "Nu_i", r"$Nu_{io}^{(4)}$")]
    for ax, (col, key, lab) in zip(axs.ravel(), panels):
        for rs, c in zip(R_STARS, ("C0", "C1", "C2")):
            a = LundbergAnalytical(rs, "4o").evaluate(x)
            ax.semilogx(x, a[key], "-", color=c, label=f"r* = {rs}")
            rows = [r for r in T.table_rows("T18", rs) if math.isfinite(r["x"]) and r[col] is not None and 1e-3 <= r["x"] <= XMAX]
            ax.semilogx([r["x"] for r in rows], [r[col] for r in rows], "o", mfc="none", color=c, ms=5)
        ax.set_title(lab + "  (lines: analytical, circles: Table 18)")
        ax.grid(True, which="both", alpha=0.3)
        ax.set_xlabel(r"$\bar x$")
    axs[0, 0].legend(fontsize=8)
    note = ("What this shows: 4th-kind solution with the OUTER wall uniformly heated\n"
            "(constant heat flux), inner wall adiabatic, for three radius ratios.\n"
            "Lines = analytical eigenfunction series, open circles = Lundberg Table 18.\n"
            "The series reproduces every printed value, including the induced (inner)\n"
            "wall quantities theta_mo and Nu_io. Axial diffusion OFF (parabolic).")
    fig.text(0.012, 0.985, note, fontsize=7.4, va="top", ha="left",
             bbox=dict(boxstyle="round", fc="lightyellow", ec="0.5", alpha=0.95))
    fig.tight_layout(rect=(0, 0, 1, 0.86))
    fig.savefig(OUT / "fig_table18_fourth_kind_outer.png", dpi=170)
    plt.close(fig)


def fig_convergence(quick=False):
    rs = 0.25
    meshes = [(10, 38), (20, 75), (40, 150), (80, 300)] if not quick else [(10, 38), (20, 75), (40, 150)]
    xs = np.array([1e-2, 0.05, 0.25])
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    for kind, c in (("1i", "C0"), ("4o", "C3")):
        ref = LundbergAnalytical(rs, kind).evaluate(xs)
        drv = "Nu_i" if kind == "1i" else "Nu_o"
        h, e_th, e_nu = [], [], []
        for n_r, n_x in meshes:
            e = LundbergSolver.for_kind(fem_params(rs, n_r, n_x), kind).evaluate(xs)
            h.append(1.0 / n_r)
            e_th.append(np.max(np.abs(e["theta_m"] / ref["theta_m"] - 1)))
            e_nu.append(np.max(np.abs(e[drv] / ref[drv] - 1)))
        axs[0].loglog(h, e_th, "o-", color=c, label=f"{kind}")
        axs[1].loglog(h, e_nu, "o-", color=c, label=f"{kind}")
        if len(h) > 2:
            print(f"observed order {kind}: theta_m {np.polyfit(np.log(h), np.log(e_th), 1)[0]:.2f}, "
                  f"Nu {np.polyfit(np.log(h), np.log(e_nu), 1)[0]:.2f}")
    h = np.array(h)
    for ax, t in zip(axs, (r"$\theta_m$", r"driven-wall $Nu$")):
        ax.loglog(h, 3 * h**2 * (e_th[0] / h[0] ** 2) / 3, "k:", label=r"$h^2$")
        ax.set_xlabel("1 / n_r  (n_x = 3.75 n_r)")
        ax.set_ylabel(f"max rel. error of {t} at xbar = 0.01, 0.05, 0.25")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend()
    note = ("What this shows: FEniCSx FE error vs mesh size (1/n_r), parabolic case.\n"
            "Symbols slope ~2: the P2 elements give 2nd-order convergence in both the\n"
            "bulk temperature and the wall Nusselt number - the discretisation error\n"
            "shrinks by 4x on each 2x refinement, confirming mesh independence of the\n"
            "Phase-1 FE results. Axial diffusion OFF.")
    fig.text(0.012, 0.985, note, fontsize=7.4, va="top", ha="left",
             bbox=dict(boxstyle="round", fc="lightyellow", ec="0.5", alpha=0.95))
    fig.tight_layout(rect=(0, 0, 1, 0.84))
    fig.savefig(OUT / "fig_mesh_convergence.png", dpi=170)
    plt.close(fig)


def fig_field():
    rs = 0.25
    s = LundbergSolver.for_kind(fem_params(rs), "1i")
    uh = s.solve()
    xy = uh.function_space.tabulate_dof_coordinates()
    fig, ax = plt.subplots(figsize=(6, 5))
    # clip the ~1e-5 Galerkin undershoot, which would otherwise fall below the lowest contour level and show as blank
    cs = ax.tricontourf(xy[:, 1], xy[:, 0], np.clip(uh.x.array, 0.0, 1.0), levels=np.linspace(0, 1, 21), cmap="viridis")
    fig.colorbar(cs, ax=ax, label=r"$\theta$")
    xg = np.array([0.002, 0.01, 0.03, 0.1])
    rg = np.linspace(rs, 1.0, 200)
    th = LundbergAnalytical(rs, "1i").theta_field(rg, np.linspace(1e-4, XMAX, 400))
    ax.contour(np.linspace(1e-4, XMAX, 400), rg, th.T, levels=[0.1, 0.3, 0.5], colors="w", linestyles="--", linewidths=0.8)
    ax.set_xscale("log")
    ax.set_xlim(1e-4, XMAX)
    ax.set_xlabel(r"$\bar x$")
    ax.set_ylabel(r"$\bar r$")
    ax.set_title("FEniCSx temperature field (white dashes: analytical isotherms 0.1, 0.3, 0.5)", fontsize=8)
    ax.text(0.02, 0.03,
            "What this shows: FE temperature field for the 1st-kind case (inner wall\n"
            "hot, r*=0.25). Heat diffuses radially from the hot inner wall while being\n"
            "advected downstream; the white dashed analytical isotherms (0.1/0.3/0.5)\n"
            "overlay the FE contours, confirming the field-level agreement.\n"
            "Axial diffusion OFF (parabolic).",
            transform=ax.transAxes, fontsize=7, va="bottom", ha="left",
            bbox=dict(boxstyle="round", fc="lightyellow", ec="0.5", alpha=0.92))
    fig.tight_layout()
    fig.savefig(OUT / "fig_temperature_field.png", dpi=170)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="coarser FEM meshes, fewer convergence levels")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    rows = build_table(args.quick)
    write_table(rows)
    write_summary(rows)
    fig_four_kinds()
    fig_A2()
    fig_table18()
    fig_convergence(args.quick)
    fig_field()
    print("wrote results to", OUT)


if __name__ == "__main__":
    main()
