"""Tests for the scipy replication of the legacy v_r = 0 parabolic FD solver
(ParabolicVR0FDSolver), the solid black FD line of Fig. A3 of LBNL-56760."""
import os

import numpy as np
import pytest

from annular_cvd.solvers.parabolic_vr0 import ParabolicVR0FDSolver

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
REF = os.path.join(ROOT, "Sources", "old calculations", "v_Del_data_calc.txt")


def test_mass_flow_conserved():
    """The constant-mass-flow constraint holds at every marching step.

    The inlet row is exempt: the flat profile with zeroed wall points does
    not integrate exactly to the normalisation under the trapezoidal rule.
    """
    s = ParabolicVR0FDSolver(r_star=0.1, Re=100.0, n_r=120, n_z=200,
                             Z_max=0.05, first_cell_Z=1e-5)
    res = s.solve()
    w = s.rbar * (s.rbar[1] - s.rbar[0])
    w[0] *= 0.5
    w[-1] *= 0.5
    m = w @ res["U"].T
    norm = 0.5 * (1.0 - s.r_star ** 2)
    assert np.allclose(m[1:], norm, rtol=1e-10)


def test_walls_and_inlet():
    s = ParabolicVR0FDSolver(r_star=0.1, Re=100.0, n_r=80, n_z=100,
                             Z_max=0.05, first_cell_Z=1e-5)
    res = s.solve()
    assert np.allclose(res["U"][0][1:-1], 1.0)     # flat inlet U = 1
    assert np.allclose(res["U"][:, 0], 0.0)        # no slip
    assert np.allclose(res["U"][:, -1], 0.0)


def test_replicates_legacy_fd_export():
    """Fig. A3 replication: curve shape vs `v_Del_data_calc.txt` (r* = 0.1).

    The legacy export plateaus at 1.5752 while the r* = 0.1 parabolic FD
    solution converges to 1.5673 (the Lamb value); the legacy export's own
    plateau therefore reflects its normalisation, not the physics.  We test
    the *shape*: shift both curves to their plateau and compare.
    """
    ref = np.loadtxt(REF)
    Zr, vr = ref[:, 0], ref[:, 1]
    s = ParabolicVR0FDSolver(r_star=0.1, Re=100.0, n_r=300, n_z=800,
                             Z_max=0.15, first_cell_Z=1e-5)
    res = s.solve()
    mine = np.interp(Zr, res["Z"], res["u_max"])
    d_shape = (mine - mine[-1]) - (vr - vr[-1])
    assert np.abs(d_shape).max() < 0.02


def test_re_independence_of_shape():
    """In the parabolic limit the curve in Z is Re-universal."""
    a = ParabolicVR0FDSolver(r_star=0.1, Re=100.0, n_r=100, n_z=400,
                             Z_max=0.1, first_cell_Z=1e-5).solve()
    b = ParabolicVR0FDSolver(r_star=0.1, Re=1000.0, n_r=100, n_z=400,
                             Z_max=0.1, first_cell_Z=1e-5).solve()
    assert np.allclose(a["u_max"], b["u_max"], atol=1e-12)
