"""Strong radial-refinement check at Pr = 0.7 and 0.01, r* = 0.5, small xbar."""
import numpy as np

from annular_cvd.reference.heaton_tables import TABLE_2
from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

rows = np.array([1e-4, 1e-3, 2.5e-3, 5e-3, 1e-2, 2.5e-2, 5e-2, 1e-1])
XBARS = [1e-3, 2.5e-3, 5e-3, 1e-2]

for pr in (0.7, 0.01):
    ref = TABLE_2[(0.5, "i", pr)]
    for n_r in (64, 128):
        s = DevelopingFlowSolver(r_star=0.5, Re=100.0, Pr=pr,
                                 Z_max=0.05, xbar_max=0.15,
                                 n_r=n_r, n_x=320, first_cell_x=5e-5)
        s.solve_flow()
        out = s.evaluate(XBARS, kind="2i")
        print(f"Pr = {pr}, n_r = {n_r}")
        for xb, nu in zip(out["xbar"], out["Nu"]):
            i = int(np.argmin(np.abs(rows - xb)))
            n = ref["Nu"][i]
            print(f"  xbar {xb:7.4f}  Nu {nu:8.3f}  Heaton {n:6.2f}  rel {(nu - n) / n:7.1%}")
