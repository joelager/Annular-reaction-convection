"""Probe the FE theta_m and Nu balance vs Shumway TABLE I, Solution 1,I.

Run under WSL: PYTHONPATH=. ~/miniforge3/envs/fenicsx-011/bin/python tools/diag_theta_m.py
"""
import numpy as np
from annular_cvd.properties import ConstantProperties, pr_air
from annular_cvd.reference import shumway_data as sd
from annular_cvd.solvers.variable_property import VariablePropertySolver

r_o = 0.010; r_star = 0.25; r_i = r_star * r_o; D_h = 2 * (r_o - r_i); L = 0.30
Re = 281.7; rho_e = 1.177; mu_e = 1.846e-5
u_in = Re * mu_e / (rho_e * D_h); T_e = 300.0; T_w = 450.0
s = VariablePropertySolver(r_i=r_i, r_o=r_o, L=L, u_in=u_in, T_in=T_e,
                           T_wall=T_w, n_r=40, n_x=200, first_cell_x=1e-4,
                           n_cont=1, inlet_profile="lamb",
                           props=ConstantProperties(T_ref=T_e))
s.solve()
_, _, T_fun = s._scalars()
rho0 = rho_e
mdot = rho0 * u_in * np.pi * (r_o**2 - r_i**2)
cp = 1006.0

for xp, th_ref, nu_ref in [(0.0001, 0.00615, 41.65), (0.001, 0.02215, 16.85),
                           (0.01, 0.09475, 8.892), (0.05, 0.2533, 7.112)]:
    z = xp * D_h * Re * pr_air(300.0)
    zb = z / s.r_o
    b = s.bulk(z)
    Tm, Tw_i = b["T_m"], b["Tw_inner"]
    th = (Tm - T_e) / (T_w - T_e)
    # enthalpy-based Nu: Nu = (mdot cp dTm/dz /(2 pi r_i)) D_h/(k (Tw-Tm))
    # dTm/dz from finite difference of bulk()
    dz = 1e-4
    Tm2 = s.bulk(min(z + dz, L))["T_m"]
    dTm = (Tm2 - Tm) / dz
    q = mdot * cp * dTm / (2 * np.pi * r_i)
    k0 = 2.624e-2
    nu_h = q * D_h / (k0 * (Tw_i - Tm))
    print("x+=%.5f  Tm=%.2f  theta_m=%.5f (ref %.5f)  Nu(enthalpy)=%.2f (ref %.3f)"
          % (xp, Tm, th, th_ref, nu_h, nu_ref))
