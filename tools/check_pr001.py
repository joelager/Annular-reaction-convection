"""Pr = 0.01 resolution check: does Nu_ii converge with axial refinement?"""
import numpy as np

from annular_cvd.reference.heaton_tables import TABLE_2
from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

XBARS = [1e-2, 2.5e-2, 5e-2, 1e-1]
rows = np.array([1e-4, 1e-3, 2.5e-3, 5e-3, 1e-2, 2.5e-2, 5e-2, 1e-1, 2.5e-1, 1.0])
ref = TABLE_2[(0.5, "i", 0.01)]

for n_x in (320, 800):
    s = DevelopingFlowSolver(r_star=0.5, Re=100.0, Pr=0.01,
                             Z_max=0.05, xbar_max=0.15,
                             n_r=64, n_x=n_x, first_cell_x=1e-5)
    s.solve_flow()
    out = s.evaluate(XBARS, kind="2i")
    print(f"n_x = {n_x}")
    for xb, nu in zip(out["xbar"], out["Nu"]):
        i = int(np.argmin(np.abs(rows - xb)))
        n = ref["Nu"][i]
        print(f"  xbar {xb:7.4f}  Nu {nu:8.3f}  Heaton {n:6.2f}  rel {(nu - n) / n:7.1%}")
