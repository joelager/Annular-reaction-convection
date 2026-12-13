"""Axial-resolution study of the theta_m balance at small xbar, Pr = 0.7.

If the theta_m excess (vs exact 4 r* Phi xbar/(1+r*)) shrinks with n_x /
first_cell_x, the small-xbar Nu excess is an inlet-corner discretization
artifact, not Heaton's error.
"""
from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

XBARS = [1e-3, 2.5e-3, 5e-3, 1e-2]

for n_x, first in [(320, 5e-5), (800, 2e-5), (1600, 1e-5), (3200, 5e-6)]:
    s = DevelopingFlowSolver(r_star=0.5, Re=100.0, Pr=0.7,
                             Z_max=0.05, xbar_max=0.15,
                             n_r=64, n_x=n_x, first_cell_x=first)
    s.solve_flow()
    out = s.evaluate(XBARS, kind="2i")
    print(f"\n--- n_x={n_x}, first_cell_x={first} ---")
    print("    xbar   theta_m   theta_exact   ratio    Nu")
    for xb, th_m, nu in zip(out["xbar"], out["theta_m"], out["Nu"]):
        exact = 4 * 0.5 * xb / 1.5
        print(f"  {xb:7.4f}  {th_m:10.5e}  {exact:10.5e}  {th_m/exact:7.3f}  {nu:8.3f}")
