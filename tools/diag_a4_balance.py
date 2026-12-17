"""Energy-balance diagnostic for the Fig. A4 case, FD and FE.

Checks: d/dz [ mdot cp (T_m - T_in) ]  =  perimeter-integrated wall heat flux.
For FD: uses wall_fluxes() and bulk_temperature() from the marched solution.
For FE: evaluates wall flux from the T field near the walls and the bulk from
VariablePropertySolver.bulk() at several stations.

Run FD part on Windows:  python tools/diag_a4_balance.py fd
Run FE part under WSL:   .../fenicsx-011/bin/python tools/diag_a4_balance.py fe
"""
from __future__ import annotations
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import numpy as np

R_STAR, FLOW = 3.0 / 12.5, 3.3333333e-5
T_IN, T_I, T_O, L = 293.0, 1003.15, 293.0, 0.15
R_O, R_I = 12.5e-3, R_STAR * 12.5e-3
U_IN = FLOW / (np.pi * (R_O**2 - R_I**2))
from annular_cvd.solvers.parabolic_vr0_coupled import rho_h2, cp_h2, k_h2, mu_h2

MDOT = rho_h2(T_IN) * U_IN * np.pi * (R_O**2 - R_I**2)
CP0 = cp_h2(T_IN)

def which(arg):
    if arg == "fd":
        from annular_cvd.solvers.parabolic_vr0_coupled import ParabolicVR0CoupledSolver
        s = ParabolicVR0CoupledSolver(r_star=R_STAR, flow=FLOW, T_in=T_IN,
                                      T_inner=T_I, T_outer=T_O, L=L,
                                      n_r=501, n_z=2000)
        s.solve()
        zbar, theta = s.reduced_bulk_temperature()
        qi, qo = s.wall_fluxes()
        # global: theta_m(L) vs total heat in / (mdot cp dT)
        # heat flux at wall rows: qi in W/m2; perimeter 2 pi r
        qz = 2*np.pi*R_I*qi + 2*np.pi*R_O*qo
        Qtot = np.trapezoid(qz, s.z)
        print("FD mdot cp (T_m - T_in) at outlet = %.4f W" %
              (MDOT*CP0*(theta[-1]*(T_I-T_O))))
        print("FD integral wall heat input      = %.4f W" % Qtot)
        print("FD ratio energy/theta            = %.4f" %
              (Qtot/(MDOT*CP0*(T_I-T_O))/max(theta[-1], 1e-30)))
        # local balance d theta/dz * mdot cp dT = qz
        dth = np.gradient(theta, s.z)
        lhs = MDOT*CP0*(T_I-T_O)*dth
        m = slice(5, -50)
        print("FD local: median qz vs lhs = %.4f vs %.4f W/m" %
              (np.median(qz[m]), np.median(lhs[m])))
    else:
        from annular_cvd.properties import H2Properties
        from annular_cvd.solvers.variable_property import VariablePropertySolver
        fe = VariablePropertySolver(r_i=R_I, r_o=R_O, L=L, u_in=U_IN,
                                    T_in=T_IN, T_wall=T_I,
                                    props=H2Properties(T_ref=T_IN),
                                    n_r=48, n_x=240, first_cell_x=1e-4,
                                    n_cont=4, inlet_profile="uniform")
        fe.solve(verbose=True)
        k0 = k_h2(T_IN)
        eps = 2e-3
        for z in (0.005, 0.02, 0.05, 0.10, 0.15):
            b = fe.bulk(z)
            zb = z/R_O
            Ti_w = fe._pe.eval(fe._scalars()[2], np.array([[R_I/R_O, zb, 0.0]]))[0]
            Ti_w2 = fe._pe.eval(fe._scalars()[2],
                                np.array([[R_I/R_O + eps, zb, 0.0]]))[0]
            qi = -k0*(Ti_w2 - Ti_w)/(eps*R_O)
            To_w = fe._pe.eval(fe._scalars()[2], np.array([[1.0, zb, 0.0]]))[0]
            To_w2 = fe._pe.eval(fe._scalars()[2],
                                np.array([[1.0 - eps, zb, 0.0]]))[0]
            qo = -k0*(To_w2 - To_w)/(eps*R_O)
            qz = 2*np.pi*R_I*qi + 2*np.pi*R_O*qo
            lhs = MDOT*CP0*(b["T_m"] - T_IN)/max(z, 1e-9)
            print("z=%.3f  T_m=%.1f  qi=%.2f qo=%.2f  qz=%.2f W/m  "
                  "mdotcp(T_m-Tin)/z=%.2f W/m" % (z, b["T_m"], qi, qo, qz, lhs))

if __name__ == "__main__":
    which(sys.argv[1] if len(sys.argv) > 1 else "fd")
