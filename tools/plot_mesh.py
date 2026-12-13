"""Plot a typical computational mesh of the annulus (graded toward the inlet
and both walls) as used by the FEniCSx solvers.

Output: examples/output/phase2/typical_mesh.png
"""
import os

import numpy as np
from matplotlib import pyplot as plt

from annular_cvd.mesh_builder import AnnulusMeshBuilder
from annular_cvd.parameters import AnnulusParameters

RS = 0.25
NR, NX = 24, 60          # coarser than production meshes so cells stay visible
ZBAR = 4.0

p = AnnulusParameters(r_star=RS, Pe=1.0, n_r=NR, n_x=NX, x_max=ZBAR,
                      first_cell_x=ZBAR / NX / 2.0)
amesh = AnnulusMeshBuilder(p).build()

mesh = amesh.mesh

# Extract cell corner vertices in physical coordinates for a quad wireframe
x = mesh.geometry.x
cells = mesh.geometry.dofmap[:, :4]  # quad cells: 4 corner dofs (P1 ordering)

fig, ax = plt.subplots(figsize=(7.5, 4.2))
for cell in cells:
    verts = x[cell][:, :2]
    # order vertices around the cell centroid
    c = verts.mean(axis=0)
    ang = np.arctan2(verts[:, 1] - c[1], verts[:, 0] - c[0])
    verts = verts[np.argsort(ang)]
    verts = np.vstack([verts, verts[:1]])
    ax.plot(verts[:, 0], verts[:, 1], "k-", lw=0.4)

r_in = RS
r_out = 1.0
ax.annotate("heated inner wall", (r_in, 0.85 * ZBAR), xytext=(r_in - 0.12, 0.85 * ZBAR),
            fontsize=8, ha="right", arrowprops=dict(arrowstyle="->", lw=0.7))
ax.annotate("adiabatic outer wall", (r_out, 0.85 * ZBAR), xytext=(r_out + 0.02, 0.85 * ZBAR),
            fontsize=8, ha="left", arrowprops=dict(arrowstyle="->", lw=0.7))
ax.annotate("inlet (uniform profile)", (0.5 * (r_in + r_out), 0.0),
            xytext=(0.62, ZBAR * 0.08), fontsize=8,
            arrowprops=dict(arrowstyle="->", lw=0.7))

ax.set_xlim(r_in - 0.18, r_out + 0.12)
ax.set_ylim(-0.15, ZBAR + 0.2)
ax.set_xlabel(r"$\bar r = r/r_o$", fontsize=11)
ax.set_ylabel(r"$\bar z = z/r_o$", fontsize=11)
ax.set_title(f"Typical structured mesh: {NR}$\\times${NX} graded quadrilaterals, "
             f"$r^* = {RS}$ (axial grading toward inlet)", fontsize=10)
ax.set_aspect("auto")
fig.tight_layout()
OUT = os.path.join(os.path.dirname(__file__), "..", "examples", "output", "phase2")
os.makedirs(OUT, exist_ok=True)
fig.savefig(os.path.join(OUT, "typical_mesh.png"), dpi=170)
print("written", os.path.join(OUT, "typical_mesh.png"))
