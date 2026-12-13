"""Smoke test for DevelopingFlowSolver: small mesh, moderate Re, thermal stage.

Run in WSL fenicsx-011 env.
"""
import time

import numpy as np

from annular_cvd.solvers.developing_flow import DevelopingFlowSolver

t0 = time.time()
s = DevelopingFlowSolver(r_star=0.5, Re=100.0, Pr=0.7,
                         Z_max=0.1, xbar_max=0.25,
                         n_r=20, n_x=80, first_cell_x=2e-3)
print("mesh built", time.time() - t0)

t0 = time.time()
s.solve_flow()
print("flow solved", time.time() - t0)

# checks: fully developed u_max/U_m for r*=0.5 -> 1.466 (Lamb profile)
res = s.evaluate_flow([0.002, 0.01, 0.05, 0.1])
print("u_max at Z:", res["u_max"])
print("fRe_i:", res["fRe_inner"], " fRe_o:", res["fRe_outer"])

t0 = time.time()
out = s.evaluate([0.01, 0.05, 0.1, 0.25], kind="2i")
print("thermal solved", time.time() - t0)
for k in ("xbar", "theta_m", "theta_w", "Nu"):
    print(k, np.round(out[k], 4))
