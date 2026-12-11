# Project Status / Handoff

Last updated at the end of session 1. Read this first when resuming.

## TL;DR

- **Phase 1, Steps A and B are done and tested (101 tests passing).**
- **Steps C, D and E (mesh builder, DOLFINx solver, FEM-vs-analytical verification) have NOT been started.** You asked me to stop after A and B.
- Nothing has been committed to git. Nothing has been pushed.

## How to run things

Always use the conda env named in `ENVIRONMENT.md` (no venv, `larch2024` is not used):

```bash
PY=/Users/jwager/miniforge3/envs/fenicsx-011/bin/python
cd /Users/jwager/Developer/Annular-reaction-convection
$PY -m pytest tests -q                       # expect: 101 passed
$PY tools/render_pdf_pages.py "Literature/Lundberg 1963.pdf" /tmp/lund   # PNGs of every page
```

Tests must be run from the project root, because the modules import each other as top-level
names (`from parameters import ...`, `from data import ...`).

## What exists

| File | Purpose | State |
|---|---|---|
| `agentic_coding_prompt_annular_cvd_reactor_in_fenicsx.md` | Original multi-phase project prompt | Unchanged |
| `ENVIRONMENT.md` | Interpreter and package notes | Updated (PyMuPDF, pytest) |
| `PHASE1_PLAN.md` | Plan for Steps A-E with a status table at the top | Updated |
| `STATUS.md` | This handoff | New |
| `parameters.py` | `AnnulusParameters` dataclass: r*, Pe/Re/Pr, Lamb profile `ubar`, Lundberg weight `weight`, axial coefficient, mesh grading fields | Done, used by Step B; mesh fields are unused until Step C |
| `lundberg_analytical.py` | `LundbergAnalytical`: Chebyshev-collocation Sturm-Liouville solve plus eigenfunction series | Done |
| `data/lundberg_tables.py` | Reference values transcribed from page images of Lundberg 1963 | Done |
| `data/__init__.py`, `tests/__init__.py` | Package markers | Done |
| `tests/test_reference_data.py` | 38 self-consistency tests on the transcription (no solver) | Passing |
| `tests/test_lundberg_analytical.py` | 63 tests of the SciPy solution against the paper | Passing |
| `tools/render_pdf_pages.py` | Renders PDF pages to PNG with PyMuPDF | New |
| `Sources/*.ipynb` | Legacy classic-dolfin notebooks | Only the first was read |
| `Literature/*.pdf` | Six papers | Only Lundberg 1963 and LBNL-56760 were read |

Not created yet (planned): `mesh_builder.py`, `solvers/lundberg.py`, `examples/phase1_verification.py`.

## Results so far

Step B, `LundbergAnalytical` versus the published tables. The default solve uses N = 240 collocation points and keeps
about 110 certified modes at r* = 0.25.

| Quantity | Result |
|---|---|
| Eigenvalues lambda^2, Tables 2, 4, 5, r* = 0.1, 0.25, 0.5 | all within 0.15 % of the printed values |
| Table 11 (first kind, inner step), r* = 0.25: theta_m, Phi_ii, Nu_ii | within 0.5 % at every printed x_bar |
| Table 11, r* = 0.25: induced outer-wall flux Phi_oi, Nu_oi | within 0.5 % for x_bar > 0.01, 5 % at x_bar <= 0.01 (exponentially small difference of nearly equal terms) |
| Fully developed theta_m, first kind | 0.331197 vs printed 0.3312 at r* = 0.25; 0.40982 vs printed 0.4099 at r* = 0.5 |
| Table 18 (fourth kind, outer wall heated), r* = 0.1, 0.25, 0.5 | within 1.5 % for x_bar >= 0.001; 4 % at x_bar = 1e-4 |
| Heat balance theta_m = 4x/(1+r*) at small x, fourth kind | holds to 0.1 % |
| Terminal inner flux Phi_io = -1/r*, fourth kind | holds to 1e-6 |

The analytical solution is also the oracle for Step D: the FEniCSx solver should reproduce it.

## Findings you should know about

1. **The OCR text layer of `Lundberg 1963.pdf` is unreliable for digits.** All numbers were read from page
   images. The transcription is cross-checked with the paper's own relations (Nu definition, heat balance, lambda vs
   lambda^2, terminal values), and the 38 tests in `tests/test_reference_data.py` enforce those relations.
2. **The paper contains misprints.** They are recorded in `data/lundberg_tables.py`:
   - `PAPER_MISPRINTS` (value *corrected* in the data): Table 11 r* = 0.5 `Phi_oi` at x = 0.1, 0.25, inf (decimal-point
     slips), and Table 18 r* = 0.02 x_bar = 0.5 -> 0.05.
   - `KNOWN_INCONSISTENCIES` (value kept *as printed*, with the SciPy verdict in the note): Table 2 r* = 0.02 n = 2
     and r* = 0.05 n = 3 (lambda^2), Table 4 r* = 0.02 n = 0 (lambda), Table 11 r* = 0.1 x = 0.01 (`Phi_oi`; SciPy
     confirms Nu_oi = 0.0641 is right), and several Table 18 r* = 0.02 / 0.05 entries.
   - None of these rows are Phase 1 validation targets. A test (`test_phase1_target_rows_are_clean`) enforces that.
3. **Table 18 at r* = 0.02 and 0.05 differs from SciPy by up to ~23 % (r* = 0.02) and ~6 % (r* = 0.05) at small
   x_bar.** Lundberg says the high-mode constants for small r* were only graphically extrapolated (1-5 % at best).
   SciPy satisfies the exact heat balance, so I trust it more there. Those rows are not used as targets.
4. **Table mapping confirmed from the page images.** Prompt "first kind, inner wall heated, I(Tw,Te)" = Table 11;
   "fourth kind, outer wall heated, O(qw,Te)" = Table 18. The notebook's hard-coded r* = 0.25 list matches Table 11.
5. **Correction to my first chat summary:** the axial-conduction coefficient is
   `1 / (4 (1 - r*)^2 Pe^2)`, **not** `1/Pe^2`. It is already implemented in
   `AnnulusParameters.axial_coefficient` and the plan. **It has not yet been checked symbolically against the
   dimensional equation in the notebook.** Do that before relying on it in Step D (a 10-line sympy check).
6. The 0.5 % level agreement with the published tables, and the 1e-6 agreement with exact limits, mean Step B is
   trustworthy. The only physics not covered by a published number is the axial-conduction term.

## Decisions made

- Everything runs in `fenicsx-011` (dolfinx 0.11.0, basix 0.11.0, gmsh 4.15.2, scipy 1.18.0, numpy 2.x, matplotlib,
  pytest 9.1.1). `larch2024` is not used (no dolfinx there).
- PyMuPDF was installed into `fenicsx-011` by you with mamba (`conda-forge`).
- Solve in dimensionless variables: rbar in [r*, 1], xbar = (z/D_h)/(Re Pr). Pe enters only through the axial
  coefficient.
- Weight function: `w(rbar) = N rbar (1 - rbar^2 + B ln rbar)`, with `N = 1/(2 M (1 - r*)^2)`;
  `int w = (1 + r*)/(8 (1 - r*))` (checked numerically).
- Four fundamental kinds are implemented under the keys `"1i"`, `"1o"`, `"4i"`, `"4o"`
  (first kind inner/outer step, fourth kind inner/outer heated). Only `"1i"` and `"4o"` have published
  targets in Phase 1; the other two run and satisfy sanity checks.

## Open items / questions for you

- Agree numeric tolerances for the FEM comparison in Step E (the analytical-vs-paper tolerances are already set in
  the tests: 0.15 % eigenvalues, 0.5 % Table 11, 1.5 % Table 18).
- OK to use stabilisation (SUPG or a large Pe such as 1e4 as the "parabolic" case) if plain Galerkin oscillates in the
  parabolic limit?
- The other two notebooks (`Temperature evolution with FD velocity.ipynb`, `Velocity and temperature evolution in
  annulus.ipynb`) were not read. Do they contain code to reuse?
- Test stub for the analytical module at x_bar = 1e-4 uses a looser tolerance (4 %) because Lundberg himself
  extrapolated the higher modes there. Tighten later only if you want a stricter check.

## Next steps (resume here)

1. Sympy check of the axial coefficient against the dimensional equation in the legacy notebook (see finding 5).
2. **Step C:** `mesh_builder.py`, `AnnulusMeshBuilder` (Gmsh in-memory, transfinite, graded toward xbar = 0 and both
   radial walls; tags `Inlet`, `Outlet`, `InnerWall`, `OuterWall`; `import dolfinx.io.gmsh`; `synchronize()` before
   `addPhysicalGroup`; unpack `model_to_mesh` defensively).
3. **Step D:** `solvers/lundberg.py`, `LundbergSolver` (P2 on the dimensionless domain, weak form with every `dx`
   weighted by `r`, `include_axial_diffusion` toggle, `LinearProblem` with `petsc_options_prefix`, post-processing of
   theta_m via integrals, not point sums).
4. **Step E:** compare FEM vs `LundbergAnalytical` vs paper; Pe sweep (1, 10, 100, 1000) for the axial-diffusion
   toggle; mesh-convergence plot; plots matching LBNL Fig. A2 (r* = 0.25, first kind) and the Table 18 quantities;
   `examples/phase1_verification.py`.
5. Do **not** start Phase 2 before you sign off Phase 1 (per the project prompt).

## Suggested commit

```bash
cd /Users/jwager/Developer/Annular-reaction-convection
git add .gitignore ENVIRONMENT.md PHASE1_PLAN.md STATUS.md parameters.py lundberg_analytical.py data tests tools
git commit -m "Phase 1 steps A-B: Lundberg reference tables, SciPy analytical solution, tests"
```

`Literature/` PDFs and `Sources/` notebooks were already present and are not touched. If they are large and untracked,
check `git status` before adding them.
