# Project Environment Notes

This project is developed on more than one computer, with more than one FEniCSx version and more than one OS
(macOS, Windows via WSL, Linux). Nothing in the code or docs may assume a particular machine, user name, path,
conda env name or FEniCSx version. Machine-specific facts live **only** in the "Known machines" table below.

## Rules for every machine

- **No `venv`.** The FEniCSx stack (dolfinx, basix, petsc4py, mpi4py) is installed from conda-forge into a conda env
  (miniforge/mamba). Do not `pip install` the FEniCSx stack.
- On Windows use **WSL** (conda-forge has no native Windows dolfinx). Work inside the WSL filesystem, e.g.
  `~/Developer/...`, not under `/mnt/c/...` (slow, and file-permission problems).
- Always run with the interpreter of the conda env for that machine. Do not rely on `python` on the PATH.
  Either use the full path to `bin/python` of the env, or `conda run -n <env> python ...`.
- Env names differ per machine and per FEniCSx version (e.g. `fenicsx-011`, `fenicsx-012`). Do not hard-code them in
  source files, tests or docs other than in the table below.
- Before doing anything on a machine that is not in the table, find the env (`conda env list`), check
  `python -c "import dolfinx; print(dolfinx.__version__)"`, and add a row.

## Running things (portable)

Set `PY` once per shell to the interpreter of the current machine (see table), then run from the project root:

```bash
PY=/path/to/miniforge3/envs/<env>/bin/python   # from the table below
cd <project root>
$PY -m pytest tests -q
```

Run from the project root. `pyproject.toml` puts the root on the Python path for pytest; the scripts in
`examples/` add it themselves. The code is the package `annular_cvd` (see `README.md`).

## Code portability policy

- Code must not depend on a single dolfinx minor version. Minor releases (0.9 -> 0.10 -> 0.11 -> 0.12) change the API.
  Keep all dolfinx calls that have changed between versions behind small wrappers in one module
  (`annular_cvd/dolfinx_compat.py`), so that a version
  difference is fixed in one place. Do not scatter `try/except ImportError` through the code.
- Pure-SciPy code (`annular_cvd/analytical/`, `annular_cvd/solvers/lundberg_mol.py`, `annular_cvd/parameters.py`,
  `annular_cvd/reference/`) must not import dolfinx at all, so that the analytical tests run in any env.
- Use `pathlib` and paths relative to the file or the project root. No absolute paths, no hard-coded `/tmp`
  (use `tempfile` or `tmp_path` in pytest), no OS-specific separators.
- Plotting must work headless (`matplotlib.use("Agg")` unless interactive output is requested); WSL often has no display.
- Mesh and output files go to a git-ignored directory. Line endings are LF. Do not commit meshes or results.
- Results are compared with tolerances, not bit-for-bit, because numpy/scipy/PETSc versions differ across machines.
- If a test passes on one version and fails on another, record it in "Version notes" below rather than loosening
  the test silently.

## Known machines

| Machine | OS / CPU | Env name | Interpreter | dolfinx |
|---------|----------|----------|-------------|---------|
| Intel Mac (jwager) | macOS, Intel x86_64 | `fenicsx-011` | `/Users/jwager/miniforge3/envs/fenicsx-011/bin/python` | 0.11.0 |
| Intel Mac 2 (jwager, `JWAger-m06`) | macOS 26 (Tahoe), Intel x86_64; 16" MacBook Pro 2019 | `fenicsx-011` | `/Users/jwager/miniforge3/envs/fenicsx-011/bin/python` | 0.11.0 |
| Windows 11 + WSL2 (jwager) | Ubuntu (WSL2), x86_64; project at `/mnt/c/Users/JWAger/Developer/Annular-reaction-convection` | `fenicsx-011` | `/home/jwager/miniforge3/envs/fenicsx-011/bin/python` | 0.11.0 |

Other envs seen on the Intel Mac: `fenics`, `fenicsx` (older, not used), `larch2024` (no dolfinx; rejected).
Other envs seen on the Intel Mac 2 (`JWAger-m06`): `fenics`, `fenicsx-010`, `fenicsx` (both dolfinx 0.10.0; not used), `cantera`, `isocor`, `uv_test`.
Note: on this machine `mamba search` could not resolve `fenics-dolfinx=0.11.0` (stale shard index); `conda create` worked.
The `gmsh` conda package did not ship its Python module into site-packages, so it was installed with pip (`pip install gmsh`).

## Verified package versions

Intel Mac, env `fenicsx-011` (Python 3.12.13):

| Package  | Version |
|----------|---------|
| dolfinx  | 0.11.0  |
| basix    | 0.11.0  |
| petsc4py | 3.25.4  |
| numpy    | 2.5.2   |
| scipy    | 1.18.0  |
| matplotlib | 3.11.1 |
| gmsh     | 4.15.2  |
| pyvista  | 0.48.4  |
| meshio   | 5.3.5   |
| pytest   | 9.1.1  |

Intel Mac 2 (`JWAger-m06`), env `fenicsx-011` (Python 3.12.16):

| Package  | Version |
|----------|---------|
| dolfinx  | 0.11.0  |
| petsc4py | 3.25.6  |
| numpy    | 2.5.5   |
| scipy    | 1.18.1  |
| matplotlib | 3.11.2 |
| gmsh     | 4.15.2 (pip) |
| pytest   | 9.2.0   |
| pymupdf  | 2.2     |
| pyvista / meshio | not installed |

Additional packages needed in any env: **PyMuPDF** (`import pymupdf`, install with mamba from conda-forge),
used only by `tools/render_pdf_pages.py` to render PDF pages (the text layer of the Lundberg PDF is unreliable).
It is not needed to run the tests or the solver.

## Version notes

- dolfinx 0.11 on both machines so far; no version differences recorded yet.
- dolfinx 0.11 API notes from Phase 2 (see STATUS.md "Phase 2" for details): `ufl.VectorElement` removed (use
  `basix.ufl.element(..., shape=(2,))` + `basix.ufl.mixed_element`); pressure gauge on a subspace needs
  `locate_dofs_topological((Vp, Vp_c), fdim, facets)` with the collapsed space; nonlinear problems via
  `fem.petsc.NonlinearProblem(F, w, bcs=..., petsc_options=...)` (SNES).
- MUMPS option warning (`-mat_mumps_icntl_14` unused when `pc_type lu`) is harmless.
- Running under `/mnt/c/...` in WSL works despite the "prefer WSL filesystem" rule above; the fenicsx-011 env
  on the WSL machine is used for all current development.

## Editor hint

The Pylance warning "Import pytest could not be resolved" only means VS Code points at another interpreter.
Select the conda env of the current machine as the interpreter. It does not affect command-line runs.
