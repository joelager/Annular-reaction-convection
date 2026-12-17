"""Debug probe 1: verify bulk() quadrature with a manufactured temperature field.

Runs ONLY the thermal problem on a prescribed Lamb velocity with constant
properties, then checks:
  (a) bulk() reproduces the exact rho-weighted mean of the manufactured field,
  (b) global energy balance: int 2 pi r q_w dz  vs  mdot cp (Tm(L) - Tm(0)).

Also checks whether the FE solution of the pure thermal problem conserves
energy at all (it must: constant props, no sources, the weak form is exact).

Run under WSL: PYTHONPATH=. ~/miniforge3/envs/fenicsx-011/bin/python tools/diag_thermal.py
"""
import numpy as np
import ufl
from dolfinx import fem, mesh as dmesh
from dolfinx.fem.petsc import LinearProblem
from mpi4py import MPI

from annular_cvd.properties import ConstantProperties
from annular_cvd.solvers.variable_property import VariablePropertySolver

r_o = 0.010; r_star = 0.25; r_i = r_star * r_o; D_h = 2 * (r_o - r_i); L = 0.30
Re = 281.7; rho_e = 1.177; mu_e = 1.846e-5
u_in = Re * mu_e / (rho_e * D_h); T_e = 300.0; T_w = 450.0

# Build the mesh alone (no SNES solve) via the same builder the solver uses.
s = VariablePropertySolver(r_i=r_i, r_o=r_o, L=L, u_in=u_in, T_in=T_e,
                           T_wall=T_w, n_r=40, n_x=200, first_cell_x=1e-4,
                           n_cont=1, inlet_profile="lamb",
                           props=ConstantProperties(T_ref=T_e))
amesh = s.amesh
msh = amesh.mesh
print("mesh coords: x range %.4f..%.4f (zbar), y coords rbar %.4f..%.4f"
      % (msh.geometry.x[:, 1].min(), msh.geometry.x[:, 1].max(),
         msh.geometry.x[:, 0].min(), msh.geometry.x[:, 0].max()))

# Sanity: bulk() with a manufactured linear field T = a + b*rbar.
P2 = fem.functionspace(msh, ("Lagrange", 2))
Tf = fem.Function(P2)
a, b = 300.0, 100.0
Tf.interpolate(lambda x: a + b * x[0])
s._T = Tf
s._uz = None
# manufacture uz = u_in (uniform) to test the quadrature machinery itself
Vz = fem.functionspace(msh, ("Lagrange", 2))
uz = fem.Function(Vz)
uz.interpolate(lambda x: np.full(x.shape[1], u_in))
s._uz = uz
s._ur = uz  # unused in bulk()
s.solution = fem.Function(fem.functionspace(msh, ("Lagrange", 2)))  # placeholder
s._W = None

# Direct quadrature check, bypassing bulk(): rho-weighted mean of Tf at one z
z_test = 0.15
rq, wq = s._line_quadrature()
pts = np.zeros((len(rq), 3)); pts[:, 0] = rq; pts[:, 1] = z_test / r_o
T_vals = s._pe.eval(Tf, pts)
r_phys = rq * r_o
w_rho = r_phys * uz_vals if False else r_phys * u_in * wq
# exact answer: mean of a + b rbar with weight r dr over [r_i, r_o]
from scipy.integrate import quad
num_ex = quad(lambda rr: (a + b * rr / r_o) * rr, r_i, r_o)[0]
den_ex = quad(lambda rr: rr, r_i, r_o)[0]
print("bulk() manufactured T_m = %.4f   exact = %.4f"
      % (s.bulk(z_test)["T_m"], num_ex / den_ex))

# ---- now the real thermal solve: pure energy equation with prescribed Lamb u
# Reuse the solver's weak form pieces but solve linear T with fixed u.
import basix.ufl
from dolfinx.fem.petsc import LinearProblem as LP
el = basix.ufl.element("Lagrange", msh.basix_cell(), 2)
V = fem.functionspace(msh, el)

# Lamb profile on P2 vector collapsed to z-component
Vz2 = fem.functionspace(msh, ("Lagrange", 2))
def lamb(x):
    rb = np.clip(x[0], r_star, 1.0)
    rm2 = (1.0 - r_star**2) / (2.0 * np.log(1.0 / r_star))
    D = 1.0 + r_star**2 - 2.0 * rm2
    prof = (1.0 - rb**2 - 2.0 * rm2 * np.log(1.0 / rb)) / D
    return 2.0 * u_in * prof
u_z = fem.Function(Vz2); u_z.interpolate(lamb)

T = fem.Function(V)
T.interpolate(lambda x: np.full(x.shape[1], T_e))
v = ufl.TestFunction(V)
r, zc = ufl.SpatialCoordinate(msh)
dx = ufl.Measure("dx", domain=msh)
k0 = 2.624e-2
F = (rho_e * 1006.0 * u_z * T.dx(1) * v * r * dx
     + k0 * r * (T.dx(0) * v.dx(0) + T.dx(1) * v.dx(1)) * dx)

fdim = msh.topology.dim - 1
msh.topology.create_connectivity(fdim, msh.topology.dim)
ft = amesh.facet_tags
bc_in = fem.dirichletbc(fem.Constant(msh, T_e),
                        fem.locate_dofs_topological(V, fdim, ft.find(amesh.tags["Inlet"])), V)
bc_i = fem.dirichletbc(fem.Constant(msh, T_w),
                       fem.locate_dofs_topological(V, fdim, ft.find(amesh.tags["InnerWall"])), V)
bc_o = fem.dirichletbc(fem.Constant(msh, T_e),
                       fem.locate_dofs_topological(V, fdim, ft.find(amesh.tags["OuterWall"])), V)
from annular_cvd.dolfinx_compat import make_linear_problem, solve_linear_problem
# NOTE: dolfinx 0.11 does not accept a raw scalar function space in
# fem.Constant; and lhs/rhs on a form whose TrialFunction was created from a
# functionspace with a vector shape can silently produce empty forms. Build
# the form explicitly:
T_t = ufl.TrialFunction(V)
# advection carries a factor r_o: mesh coordinates are rbar,zbar = r/r_o,z/r_o
F_ab = (rho_e * 1006.0 * r_o * u_z * T_t.dx(1) * v * r * dx
        + k0 * r * (T_t.dx(0) * v.dx(0) + T_t.dx(1) * v.dx(1)) * dx)
L_f = fem.Constant(msh, 0.0) * v * r * dx   # zero rhs (no source)
prob = make_linear_problem(F_ab, L_f, [bc_in, bc_i, bc_o],
                           "diag_thermal_", {"ksp_type": "preonly", "pc_type": "lu"})
T = solve_linear_problem(prob)
T.x.scatter_forward()
prob.solve()

# rewire the solver post-processing to use this (u, T)
s._T = T
s._uz = u_z
s._ur = u_z

mdot = rho_e * u_in * np.pi * (r_o**2 - r_i**2)
cp0 = 1006.0
print("\nstation-wise:  theta_m(FE) vs TABLE I, and wall-flux vs enthalpy rise")
prev = None
for xp, th_ref in [(0.0001, 0.00615), (0.001, 0.02215), (0.01, 0.09475),
                   (0.05, 0.2533), (0.1, 0.3120)]:
    z = xp * D_h * Re * 0.708
    if z > L: continue
    bmid = s.bulk(z)
    # enthalpy rise from inlet: integrate mdot cp dTm/dz numerically
    zz = np.linspace(1e-4, min(z, L), 60)
    Tm_z = np.array([s.bulk(x)["T_m"] for x in zz])
    Q_enthalpy = mdot * cp0 * (Tm_z[-1] - T_e)
    # wall flux integral up to z (one-sided diff inside first cell)
    dr = (amesh.r_breaks[1] - amesh.r_breaks[0]) * r_o
    eps = 0.3 * dr / r_o
    zw = np.linspace(max(1e-4, 1e-3), min(z, L), 40)
    q = []
    for x in zw:
        xb = x / r_o
        Twl = s._pe.eval(T, np.array([[r_star, xb, 0.0]]))[0]
        Tl = s._pe.eval(T, np.array([[r_star + eps, xb, 0.0]]))[0]
        q.append(-k0 * (Tl - Twl) / (eps * r_o))
    Q_wall = np.trapezoid(2 * np.pi * r_i * np.array(q), zw)
    print("x+=%.5f  T_m=%.2f  theta_m=%.5f (ref %.5f)  Q_wall=%.3f W  Q_enthalpy=%.3f W  ratio=%.3f"
          % (xp, bmid["T_m"], (bmid["T_m"]-T_e)/(T_w-T_e), th_ref,
             Q_wall, Q_enthalpy, Q_wall/max(Q_enthalpy, 1e-12)))
