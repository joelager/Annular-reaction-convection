"""Compare the scipy replication of the legacy v_r = 0 FD solver against the
old VBA-era export `Sources/old calculations/v_Del_data_calc.txt`."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np
from annular_cvd.solvers.parabolic_vr0 import ParabolicVR0FDSolver

ref = np.loadtxt('Sources/old calculations/v_Del_data_calc.txt')
Zr, vr = ref[:, 0], ref[:, 1]

for nr in (100, 200, 500):
    s = ParabolicVR0FDSolver(r_star=0.1, Re=100.0, n_r=nr, n_z=800,
                             Z_max=0.15, first_cell_Z=1e-5)
    res = s.solve()
    mine = np.interp(Zr, res['Z'], res['u_max'])
    d = mine - vr
    print(f"n_r={nr}: max|d|={np.abs(d).max():.4f}  "
          f"plateau={res['u_max'][-1]:.4f} (ref {vr[-1]:.4f})")
    if nr == 500:
        for z, v, m in list(zip(Zr, vr, mine))[::40]:
            print(f'  {z:.3e}  ref={v:.4f}  mine={m:.4f}  d={m - v:+.4f}')
