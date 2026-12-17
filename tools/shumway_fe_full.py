"""Phase 3 headline target (plan step E.3): full variable-property FE run for the
Shumway & McEligot case, compared against the digitised literature file
``Sources/old calculations/Shumway_lit.txt`` (x+, theta_m, p+-like, Nu, last col)
and the legacy VBA baseline ``Shumway_calc.txt``.

Quantities computed from the FE solution:
  * theta_m(x+)  -- mass-weighted bulk temperature excess / (T_wi - T_e)
  * Nu_i(x+)     -- one-sided wall gradient, k at bulk T
  * Nu_i/Nu_i,cp -- variable-property ratio (Nu_i,cp from the constant-property
                    run, which is validated against TABLE I separately in
                    examples/phase3/phase3_verification.py)
  * f Re(x+)     -- apparent Fanning friction from the FE pressure field,
                    f_app = (-dp/dz) D_h / (0.5 rho_m u_m^2), Re = rho_e u_m D_h/mu_e

Outputs: examples/output/phase3/shumway_fe_full.{png,txt}
"""
from __future__ import annotations

import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from annular_cvd.properties import AirProperties, ConstantProperties, pr_air
from annular_cvd.solvers.variable_property import VariablePropertySolver

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "examples/output/phase3"
OUT.mkdir(parents=True, exist_ok=True)

# ---- case (same as phase3_verification) -------------------------------------
r_o = 0.010
r_star = 0.25
r_i = r_star * r_o
D_h = 2.0 * (r_o - r_i)
L = 0.30
Pr_e = pr_air(300.0)
Re_target = 281.7
rho_e, mu_e = 1.177, 1.846e-5
u_in = Re_target * mu_e / (rho_e * D_h)
T_e, T_w = 300.0, 450.0

props = AirProperties(P0=101325.0, T_ref=T_e)
props_cp = ConstantProperties(T_ref=T_e)

# stations: digitised literature rows
lit = np.loadtxt(ROOT / "Sources/old calculations/Shumway_lit.txt")
xplus_lit = lit[:, 0]
theta_lit, p_lit, nu_lit = lit[:, 1], lit[:, 2], lit[:, 3]
z_lit = xplus_lit * D_h * Re_target * Pr_e
keep = z_lit <= L * 0.999

vba = np.loadtxt(ROOT / "Sources/old calculations/Shumway_calc.txt")
vba_x, vba_th, vba_nu = vba[:, 0], vba[:, 1], vba[:, 3]

print("case: r* = %.2f, D_h = %.1f mm, Re = %.1f, u_in = %.4f m/s"
      % (r_star, D_h * 1e3, Re_target, u_in))

print("[1/3] constant-property run (40 x 200) ...")
s_cp = VariablePropertySolver(r_i=r_i, r_o=r_o, L=L, u_in=u_in, T_in=T_e,
                              T_wall=T_w, n_r=40, n_x=200, n_cont=1,
                              inlet_profile="lamb", props=props_cp)
s_cp.solve()

print("[2/3] variable-property run (40 x 200, continuation) ...")
s_hot = VariablePropertySolver(r_i=r_i, r_o=r_o, L=L, u_in=u_in, T_in=T_e,
                               T_wall=T_w, n_r=40, n_x=200, n_cont=4,
                               inlet_profile="lamb", props=props)
s_hot.solve()


def nu_at(solver, zz, props_x):
    _, _, T_fun = solver._scalars()
    dr = (solver.amesh.r_breaks[1] - solver.amesh.r_breaks[0]) * solver.r_o
    zb = zz / solver.r_o
    T_w_loc = solver._pe.eval(T_fun, np.array([[r_star, zb, 0.0]]))[0]
    T_in_cell = solver._pe.eval(
        T_fun, np.array([[r_star + 0.5 * dr / solver.r_o, zb, 0.0]]))[0]
    q_w = -props_x.k(T_w_loc) * (T_in_cell - T_w_loc) / (0.5 * dr)
    b = solver.bulk(zz)
    return q_w * D_h / (props_x.k(b["T_m"]) * (b["Tw_inner"] - b["T_m"]))


def fRe_at(solver, zz, props_x):
    """Apparent Fanning friction from the FE pressure gradient near station zz
    (central difference on the pressure field over +-1% of L)."""
    _, _, T_fun = solver._scalars()
    _, _, p_fun = solver._uz, solver._ur, None  # pressure handled below
    # evaluate pressure: interpolate from the mixed field
    from dolfinx import fem
    W = solver._W
    Vp_c, _ = W.sub(1).collapse()
    pf = fem.Function(Vp_c)
    pf.interpolate(fem.Expression(solver.solution.sub(1),
                                  __import__("annular_cvd.dolfinx_compat",
                                             fromlist=["interpolation_points"])
                                  .interpolation_points(Vp_c.element)))
    dz = 0.01 * L
    z1, z2 = max(zz - dz, 1e-4 * L), min(zz + dz, L)
    p1 = solver._pe.eval(pf, np.array([[0.6 * (r_star + 1.0), z1 / r_o, 0.0]]))[0]
    p2 = solver._pe.eval(pf, np.array([[0.6 * (r_star + 1.0), z2 / r_o, 0.0]]))[0]
    dpdz = (p2 - p1) / (z2 - z1)
    b = solver.bulk(zz)
    u_m = b["u_mean"]
    rho_m = props_x.rho(b["T_m"])
    f_app = -dpdz * D_h / (0.5 * rho_m * u_m ** 2)
    Re = rho_e * u_m * D_h / mu_e
    return f_app * Re


print("[3/3] post-processing ...")
rows = []
for k in np.where(keep)[0]:
    zz = z_lit[k]
    th_hot = (s_hot.bulk(zz)["T_m"] - T_e) / (T_w - T_e)
    nu_hot = nu_at(s_hot, zz, props)
    nu_cp = nu_at(s_cp, zz, props_cp)
    fre = fRe_at(s_hot, zz, props)
    rows.append((xplus_lit[k], theta_lit[k], th_hot, nu_lit[k], nu_hot,
                 nu_hot / nu_cp, fre))
    print("x+=%.5f  theta_m lit %.4f FE %.4f | Nu lit %.3f FE %.3f  "
          "Nu/Nu_cp %.3f | f Re %.1f" % rows[-1])

rows = np.array(rows)
fig, ax = plt.subplots(1, 3, figsize=(14, 4.5))
ax[0].semilogx(vba_x, vba_th, "0.6", lw=1.5, label="VBA baseline")
ax[0].semilogx(rows[:, 0], rows[:, 1], "ks", label="Shumway (digitised)")
ax[0].semilogx(rows[:, 0], rows[:, 2], "r-o", ms=4, label="FE variable props")
ax[0].set(xlabel=r"$x^+$", ylabel=r"$\theta_m$", title="bulk temperature")
ax[1].semilogx(vba_x, vba_nu, "0.6", lw=1.5, label="VBA baseline")
ax[1].semilogx(rows[:, 0], rows[:, 3], "ks", label="Shumway (digitised)")
ax[1].semilogx(rows[:, 0], rows[:, 4], "r-o", ms=4, label="FE variable props")
ax[1].semilogx(rows[:, 0], rows[:, 4] / rows[:, 5], "b--s", ms=4, mfc="none",
               label=r"FE $\times$ (Nu/Nu$_{cp}$)$^{-1}$ (cp-equivalent)")
ax[1].set(xlabel=r"$x^+$", ylabel=r"$Nu_i$", title="inner-wall Nusselt")
ax[2].semilogx(rows[:, 0], rows[:, 6], "r-o", ms=4, label="FE apparent f Re")
ax[2].set(xlabel=r"$x^+$", ylabel=r"$f_{app} Re$", title="friction")
for a in ax:
    a.legend(fontsize=8)
    a.grid(True, which="both", alpha=0.3)
fig.tight_layout()
fig.savefig(OUT / "shumway_fe_full.png", dpi=150)
plt.close(fig)

with open(OUT / "shumway_fe_full.txt", "w") as f:
    f.write("Shumway FE full comparison (variable-property run, 40x200)\n")
    f.write("x+  theta_m(lit) theta_m(FE)  Nu(lit) Nu(FE) Nu/Nu_cp  f Re(FE)\n")
    for r in rows:
        f.write("%.5f  %.4f  %.4f  %.3f  %.3f  %.3f  %.1f\n" % tuple(r))
print("\nwrote %s" % (OUT / "shumway_fe_full.png"))
