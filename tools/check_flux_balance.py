"""Diagnose the small-xbar Nu excess: check the energy balance
theta_m vs 4 r* Phi xbar/(1+r*) (exact integral balance for uniform flux, Phi=1).
If theta_m exceeds the exact value at small xbar, the FE is losing/gaining
spurious heat near the inlet corner and Nu = 1/(theta_w - theta_m) is corrupted.
"""
from annular_cvd.reference.heaton_tables import TABLE_2
from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

XBARS = [1e-3, 2.5e-3, 5e-3, 1e-2, 2.5e-2]

for pr in (0.7, 10.0):
    s = DevelopingFlowSolver(r_star=0.5, Re=100.0, Pr=pr,
                             Z_max=0.05, xbar_max=0.15,
                             n_r=64, n_x=320, first_cell_x=5e-5)
    s.solve_flow()
    out = s.evaluate(XBARS, kind="2i")
    ref = TABLE_2[(0.5, "i", pr)]
    rows = [1e-4, 1e-3, 2.5e-3, 5e-3, 1e-2, 2.5e-2, 5e-2, 1e-1, 2.5e-1, 1.0]
    print(f"\n=== Pr = {pr} (r*=0.5, 64x320) ===")
    print("    xbar   theta_m   theta_exact   ratio    Nu_fe   Nu_Heaton")
    for xb, th_m, nu in zip(out["xbar"], out["theta_m"], out["Nu"]):
        i = min(range(len(rows)), key=lambda k: abs(rows[k] - xb))
        exact = 4 * 0.5 * xbar_ref / 1.5 if (xbar_ref := rows[i]) else float("nan")
        exact = 4 * 0.5 * xb / 1.5  # Phi = 1
        n = ref["Nu"][i]
        print(f"  {xb:7.4f}  {th_m:10.5e}  {exact:10.5e}  {th_m/exact:7.3f}  {nu:8.3f}  {n:8.2f}")
