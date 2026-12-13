"""Mesh-refinement check at small xbar (Pr = 0.7, Re = 100, r* = 0.5)."""
import numpy as np

from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

XBARS = [1e-3, 2.5e-3, 5e-3, 1e-2]
for tag, n_r, n_x, fc in (("coarse", 24, 120, 2e-4),
                          ("medium", 40, 200, 1e-4),
                          ("fine", 64, 320, 5e-5)):
    s = DevelopingFlowSolver(r_star=0.5, Re=100.0, Pr=0.7,
                             Z_max=0.02, xbar_max=0.05,
                             n_r=n_r, n_x=n_x, first_cell_x=fc)
    s.solve_flow()
    out = s.evaluate(XBARS, kind="2i")
    print(tag, np.round(out["Nu"], 3))
