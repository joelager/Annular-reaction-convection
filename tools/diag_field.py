"""Debug probe 2: inspect the T field itself at z = L (profile across the gap).

Run under WSL: PYTHONPATH=. ~/miniforge3/envs/fenicsx-011/bin/python tools/diag_field.py
"""
import numpy as np
import ufl
from dolfinx import fem
from annular_cvd.dolfinx_compat import make_linear_problem, solve_linear_problem
from annular_cvd.properties import ConstantProperties
from annular_cvd.solvers.variable_property import VariablePropertySolver

r_o = 0.010; r_star = 0.25; r_i = r_star * r_o; D_h = 2 * (r_o - r_i); L = 0.30
Re = 281.7; rho_e = 1.177; mu_e = 1.846e-5
u_in = Re * mu_e / (rho_e * D_h); T_e = 300.0; T_w = 450.0

s = VariablePropertySolver(r_i=r_i, r_o=r_o, L=L, u_in=u_in, T_in=T_e,
                           T_wall=T_w, n_r=40, n_x=200, first_cell_x=1e-4,
                           n_cont=1, inlet_profile="lamb",
                           props=ConstantProperties(T_ref=T_e))
amesh = s.amesh
msh = amesh.mesh

import basix.ufl
V = fem.functionspace(msh, basix.ufl.element("Lagrange", msh.basix_cell(), 2))
Vz2 = fem.functionspace(msh, ("Lagrange", 2))

def lamb(x):
    rb = np.clip(x[0], r_star, 1.0)
    rm2 = (1.0 - r_star**2) / (2.0 * np.log(1.0 / r_star))
    D = 1.0 + r_star**2 - 2.0 * rm2
    prof = (1.0 - rb**2 - 2.0 * rm2 * np.log(1.0 / rb)) / D
    return 2.0 * u_in * prof

u_z = fem.Function(Vz2); u_z.interpolate(lamb)

v = ufl.TestFunction(V)
T_t = ufl.TrialFunction(V)
r, zc = ufl.SpatialCoordinate(msh)
dx = ufl.Measure("dx", domain=msh)
k0 = 2.624e-2
F_ab = (rho_e * 1006.0 * u_z * T_t.dx(1) * v * r * dx
        + k0 * r * (T_t.dx(0) * v.dx(0) + T_t.dx(1) * v.dx(1)) * dx)
L_f = fem.Constant(msh, 0.0) * v * r * dx

fdim = msh.topology.dim - 1
msh.topology.create_connectivity(fdim, msh.topology.dim)
ft = amesh.facet_tags
print("facet tag counts:", {t: len(ft.find(t)) for t in amesh.tags.values()})
bc_in = fem.dirichletbc(fem.Constant(msh, T_e),
                        fem.locate_dofs_topological(V, fdim, ft.find(amesh.tags["Inlet"])), V)
bc_i = fem.dirichletbc(fem.Constant(msh, T_w),
                       fem.locate_dofs_topological(V, fdim, ft.find(amesh.tags["InnerWall"])), V)
bc_o = fem.dirichletbc(fem.Constant(msh, T_e),
                       fem.locate_dofs_topological(V, fdim, ft.find(amesh.tags["OuterWall"])), V)

prob = make_linear_problem(F_ab, L_f, [bc_in, bc_i, bc_o], "diag_field_",
                           {"ksp_type": "preonly", "pc_type": "lu"})
T = solve_linear_problem(prob)
T.x.scatter_forward()

pe = s._pe
# profile across the gap at z = L and z = 0.1*L
for zf in (0.03, 0.15, 0.30):
    zb = zf / r_o
    rb = np.linspace(r_star, 1.0, 21)
    pts = np.ascontiguousarray(
        np.column_stack([rb, np.full_like(rb, zb), np.zeros_like(rb)]),
        dtype=np.float64)
    Tv = pe.eval(T, pts)
    print("\nz = %.3f m:" % zf)
    print("  rbar: ", np.round(rb, 3))
    print("  T   : ", np.round(Tv, 1))
