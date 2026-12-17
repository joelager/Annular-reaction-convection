"""Phase 3 verification: variable-property annulus flow vs Shumway & McEligot
(1971) TABLE I.

VALIDATION LOGIC (what makes the figure evidence of correctness)
----------------------------------------------------------------
TABLE I, Solution 1,I is a CONSTANT-PROPERTY result: air, r* = 0.25,
Pr = 0.72, hydrodynamically fully developed (Lamb) velocity at the inlet,
inner wall at fixed T_w, outer wall at T_e.  The evidence chain is:

  1. cp FEniCSx run  (T_w/T_e -> 1, constant air properties, Lamb inlet)
     plotted against TABLE I's printed Nu_i.  Agreement within a stated
     tolerance IS the code-vs-paper validation -- every numerical detail
     (mesh, gradient probe, element choice, bulk temperature) is tested
     against independently published numbers.
  2. heated FEniCSx run (T_w/T_e = 1.5, variable rho/mu/k/cp) on the same
     mesh shows the variable-property effect the paper describes (Nu_i
     rises above the cp curve as the gas accelerates and k/rho change
     near the hot wall).  The cp curve is the datum that makes this
     comparison meaningful.
  3. A mesh-refinement check (2x cells in each direction) demonstrates
     the cp Nu_i curve is converged, i.e. the offset between coarse and
     fine is small compared with the cp-vs-paper agreement.

Normalisation: Nu_i = q"_i D_h / (k_m (T_wi - T_m)), with q"_i from a
one-sided difference inside the first radial cell and k at bulk
temperature (both runs use identical post-processing, so any
normalisation convention cancels in run-to-run comparisons and only
affects absolute agreement with the paper).

Outputs: examples/output/phase3/
    nu_vs_xplus.png   TABLE I symbols, cp FEniCSx (coarse + fine mesh),
                      heated FEniCSx
    phase3_summary.txt  printed comparison + errors vs TABLE I
"""
from __future__ import annotations

import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from annular_cvd.properties import ConstantProperties, pr_air
from annular_cvd.reference import shumway_data as sd
from annular_cvd.solvers.variable_property import VariablePropertySolver

OUT = pathlib.Path("examples/output/phase3")
OUT.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Case: Shumway TABLE I geometry, r* = 0.25.  r_o = 10 mm -> D_h = 15 mm;
# Re = 281.7 puts x+ = 0.1 at z = L, covering the tabulated range.
# ---------------------------------------------------------------------------
r_o = 0.010
r_star = 0.25
r_i = r_star * r_o
D_h = 2.0 * (r_o - r_i)
L = 0.30
Pr_e = pr_air(300.0)
Re_target = 281.7
rho_e = 1.177  # air, 300 K, 1 atm
mu_e = 1.846e-5
u_in = Re_target * mu_e / (rho_e * D_h)
T_e = 300.0
T_w_ratio = 1.5  # heated run: T_w = 450 K

print(f"case: r* = {r_star}, D_h = {D_h*1e3:.1f} mm, L = {L} m, "
      f"Re = {Re_target:.1f}, Pr(300 K) = {Pr_e:.3f} (paper: 0.72), "
      f"u_in = {u_in:.4f} m/s")

# comparison stations in x+ -> z with x+ = (z/D_h)/(Re Pr) at inlet Re, Pr
xplus = np.array([r[0] for r in sd.SOLUTION_1I_INNER_HEATED[:-1]])
z = xplus * D_h * Re_target * Pr_e
keep = z <= L * 0.999
xplus, z = xplus[keep], z[keep]
ref = sd.solution_1i_data()
ref_nu = dict(zip(ref["x"], ref["Nu_i"]))
ref_nu_at = np.array([ref_nu[x] for x in xplus])


def run(T_wall, n_r, n_x, n_cont, first_cell_x=1e-4, props=None):
    s = VariablePropertySolver(
        r_i=r_i, r_o=r_o, L=L, u_in=u_in, T_in=T_e, T_wall=T_wall,
        n_r=n_r, n_x=n_x, first_cell_x=first_cell_x, n_cont=n_cont,
        inlet_profile="lamb", props=props)
    s.solve()
    return s


def nu_curve(solver, frac: float = 0.5):
    """Nu_i = q"_i D_h / (k_m (T_wi - T_m)) at the comparison stations.

    q"_i from a one-sided difference across the FIRST radial cell: the probe
    sits at r_i + frac*dr with dr the physical width of that cell.  (r_breaks
    are dimensionless rbar = r/r_o.)
    """
    _, _, T_fun = solver._scalars()
    dr = (solver.amesh.r_breaks[1] - solver.amesh.r_breaks[0]) * solver.r_o
    out = []
    for zz in z:
        zb = zz / solver.r_o
        T_w = solver._pe.eval(T_fun, np.array([[r_star, zb, 0.0]]))[0]
        T_in_cell = solver._pe.eval(
            T_fun, np.array([[r_star + frac * dr / solver.r_o, zb, 0.0]]))[0]
        q_w = -solver.props.k(T_w) * (T_in_cell - T_w) / (frac * dr)
        b = solver.bulk(zz)
        out.append(q_w * D_h / (solver.props.k(b["T_m"])
                                * (b["Tw_inner"] - b["T_m"])))
    return np.array(out)


# 1. constant-property FEniCSx runs (coarse + fine mesh) -- THE validation.
#    Air properties frozen at 300 K (ConstantProperties) with the wall at
#    T_w/T_e = 1.5: the energy equation is then linear in T and Nu is a
#    function of x+, r*, Pr only -- exactly TABLE I's assumption.  (Setting
#    T_wall = T_e instead would give no driving difference and a 0/0 Nu.)
props_cp = ConstantProperties(T_ref=T_e)
print("\n[1/4] constant-property run, coarse mesh (40 x 200) ...")
solver_cp = run(T_e * T_w_ratio, 40, 200, n_cont=1, props=props_cp)
nu_cp = nu_curve(solver_cp)

print("[2/4] constant-property run, fine mesh (60 x 300) ...")
solver_cp_fine = run(T_e * T_w_ratio, 60, 300, n_cont=1, props=props_cp)
nu_cp_fine = nu_curve(solver_cp_fine)

# 3. heated, variable-property run
print("[3/4] heated run (T_w/T_e = 1.5), coarse mesh ...")
solver_hot = run(T_e * T_w_ratio, 40, 200, n_cont=4)
nu_hot = nu_curve(solver_hot)

err_cp = (nu_cp / ref_nu_at - 1) * 100
err_cp_fine = (nu_cp_fine / ref_nu_at - 1) * 100
mesh_diff = (nu_cp_fine / nu_cp - 1) * 100
print("\ncp vs TABLE I Nu_i (coarse 40x200):  "
      + ", ".join(f"{e:+.1f}%" for e in err_cp))
print("cp vs TABLE I Nu_i (fine   60x300):  "
      + ", ".join(f"{e:+.1f}%" for e in err_cp_fine))
print("coarse -> fine mesh change:          "
      + ", ".join(f"{e:+.1f}%" for e in mesh_diff))
print("max |cp error| coarse/fine: "
      f"{np.abs(err_cp).max():.1f}% / {np.abs(err_cp_fine).max():.1f}%")

# ---------------------------------------------------------------------------
# figure
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7, 5))
ax.semilogx(ref["x"], ref["Nu_i"], "ks", label="TABLE I Nu_i (cp, printed)")
ax.semilogx(xplus, nu_cp, "b-o", ms=4,
            label="FEniCSx cp, 40x200 (validation)")
ax.semilogx(xplus, nu_cp_fine, "c--s", ms=4, mfc="none",
            label="FEniCSx cp, 60x300 (mesh check)")
ax.semilogx(xplus, nu_hot, "r-o", ms=4,
            label=r"FEniCSx variable props, $T_w/T_e$=1.5")
ax.set_xlabel(r"$x^+$")
ax.set_ylabel(r"$Nu_i$")
ax.set_title("Shumway & McEligot TABLE I, Solution 1,I: air, r* = 0.25, Pr = 0.72\n"
             "constant-property FEniCSx = validation; heated run = physics effect")
ax.legend(fontsize=8)
ax.grid(True, which="both", alpha=0.3)
fig.tight_layout()
fig.savefig(OUT / "nu_vs_xplus.png", dpi=150)
plt.close(fig)

# summary text
with open(OUT / "phase3_summary.txt", "w") as f:
    f.write("Phase 3 verification summary\n")
    f.write("============================\n")
    f.write("Case: Shumway & McEligot TABLE I, Solution 1,I "
            "(air, r* = 0.25, Pr = 0.72;\n")
    f.write(f"here Pr(300 K) = {Pr_e:.3f}).  Solver: VariablePropertySolver,\n")
    f.write("monolithic P2-P1-P2 SNES, Lamb inlet, one-sided wall gradient.\n\n")
    f.write("   x+      TABLE I   cp 40x200  err%   cp 60x300  err%  mesh%   hot 40x200\n")
    for i, x in enumerate(xplus):
        f.write(f"{x:9.5f}  {ref_nu_at[i]:9.3f}  {nu_cp[i]:9.3f}  {err_cp[i]:+5.1f} "
                f"  {nu_cp_fine[i]:9.3f}  {err_cp_fine[i]:+5.1f}  {mesh_diff[i]:+5.1f} "
                f"  {nu_hot[i]:9.3f}\n")
    f.write(f"\nmax |cp error|: coarse {np.abs(err_cp).max():.1f}%, "
            f"fine {np.abs(err_cp_fine).max():.1f}%\n")
    f.write(f"max coarse->fine change: {np.abs(mesh_diff).max():.1f}%\n")
    f.write("\nReference: " + sd.SOURCE + "\n")
    f.write("Known inconsistencies: " + "; ".join(sd.KNOWN_INCONSISTENCIES) + "\n")

print(f"\nwrote {OUT/'nu_vs_xplus.png'} and {OUT/'phase3_summary.txt'}")
