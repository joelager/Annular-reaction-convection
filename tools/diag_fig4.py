"""Diagnose the Fig. 4 profile extraction for r* = 0.5."""
import numpy as np
from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

s = DevelopingFlowSolver(r_star=0.5, Re=100.0, Pr=0.7,
                         Z_max=0.2, xbar_max=0.5,
                         n_r=48, n_x=240, first_cell_x=1e-5)
s.solve_flow()
s.solve_thermal(kind="2i")
print("zbar_max =", s.zbar_max)
for xbar in [0.006, 0.05, 0.1, 0.3]:
    ev = s.evaluate(xbar)
    zb = 2 * (1 - 0.5) * 100 * 0.7 * xbar
    rq = np.linspace(0.5, 1.0, 300)
    pts = np.column_stack([rq, np.full_like(rq, zb), np.zeros_like(rq)])
    th = s._pe.eval(s.th, pts)
    print(f"xbar={xbar}: theta_m={ev['theta_m'][0]:.4f} theta_w={ev['theta_w'][0]:.4f} "
          f"Nu={ev['Nu'][0]:.3f} | profile min={th.min():.4f} max={th.max():.4f} "
          f"at inner={th[0]:.4f} outer={th[-1]:.4f}")
