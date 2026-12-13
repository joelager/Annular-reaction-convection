"""Validation run: Nu_ii(xbar) for r* = 0.5 vs Heaton Table 2 (Pr = 0.01, 0.7, 10).

Re = 100 (typical CVD); fine mesh (n_r=64, n_x=320) to check convergence of the
simultaneous-development solution. Prints computed vs reference Nu and rel err.
"""
import numpy as np

from annular_cvd.reference.heaton_tables import TABLE_2
from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

XBARS = [1e-3, 2.5e-3, 5e-3, 1e-2, 2.5e-2, 5e-2, 1e-1]

for pr in (0.7, 10.0):
    # domain must reach zbar = 2(1-r*) Re Pr xbar_max; extend past the last xbar
    s = DevelopingFlowSolver(r_star=0.5, Re=100.0, Pr=pr,
                             Z_max=0.05, xbar_max=0.15,
                             n_r=64, n_x=320, first_cell_x=5e-5)
    s.solve_flow()
    out = s.evaluate(XBARS, kind="2i")
    ref = TABLE_2[(0.5, "i", pr)]
    print(f"\n=== Pr = {pr} (r* = 0.5, inner wall heated, Re = 100, 64x320) ===")
    print("    xbar  Nu_computed  Nu_Heaton  rel_err")
    import numpy as _np
    rows = _np.array([1e-4, 1e-3, 2.5e-3, 5e-3, 1e-2, 2.5e-2, 5e-2, 1e-1, 2.5e-1, 1.0])
    for xb, nu in zip(out["xbar"], out["Nu"]):
        i = int(_np.argmin(_np.abs(rows - xb)))
        n = ref["Nu"][i]
        rel = (nu - n) / n if n else float("nan")
        print(f"  {xb:7.4f}  {nu:10.3f}  {n:9.2f}  {rel:8.1%}")
