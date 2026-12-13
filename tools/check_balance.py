"""Energy-balance sanity at the disputed small-xbar points (Pr = 0.7, r* = 0.5)."""
from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

s = DevelopingFlowSolver(r_star=0.5, Re=100.0, Pr=0.7, Z_max=0.05, xbar_max=0.15,
                         n_r=64, n_x=320, first_cell_x=5e-5)
s.solve_flow()
out = s.evaluate([1e-3, 2.5e-3, 5e-3, 1e-2], kind="2i")
for xb, tm, tw in zip(out["xbar"], out["theta_m"], out["theta_w"]):
    exact = 4 * 0.5 * xb / 1.5
    print(f"xbar {xb:7.4f}  theta_m {tm:.5f}  exact {exact:.5f}  "
          f"diff {tm - exact:+.2e}  theta_w {tw:.5f}  Nu_imp {1.0/(tw-tm):.3f}")
