# Phase 1 Plan: Lundberg, McCuen & Reynolds (1963) Thermal Entry Length

> **Status (end of session 2): Phase 1 is complete** (342 tests pass), pending your sign-off. This document is the
> original plan; file names below are from the original flat layout. They now live in the `annular_cvd/` package
> (see `README.md` for the layout and `STATUS.md` for results, findings and open items).

| Step | State |
|---|---|
| A  Reference data transcription (`annular_cvd/reference/lundberg_tables.py`) | Done: Tables 2, 4, 5, 11, 12, 17, 18 |
| B  `LundbergAnalytical` + `AnnulusParameters` | Done, verified against all four kinds |
| C  `AnnulusMeshBuilder` | Done (`annular_cvd/mesh_builder.py`, with optional upstream section) |
| D  `LundbergSolver` (DOLFINx) | Done: first and fourth kind, axial conduction on/off (`annular_cvd/solvers/lundberg.py`) |
| E  FEM verification, Pe sweep, plots | Done (`examples/phase1/`, `tests/phase1/`) |
| extra  MOL solver, two-wall case, axial-conduction study for the notebook reactor | Done |

Scope: constant properties, hydrodynamically fully developed (Lamb) annular flow, thermal development only.
Source of requirements: `agentic_coding_prompt_annular_cvd_reactor_in_fenicsx.md`, Phase 1.

## 0. Environment (decided)

- Use **only** the conda-env interpreter of the current machine (see `ENVIRONMENT.md`; on the Intel Mac this is `/Users/jwager/miniforge3/envs/fenicsx-011/bin/python`) for everything in Phase 1. This covers the SciPy analytical module, the DOLFINx solver, the plots and the tests. Other machines may use other dolfinx versions (e.g. 0.12) and OSes (e.g. WSL), so keep version-specific dolfinx calls behind thin wrappers and follow the portability policy in `ENVIRONMENT.md`.
- `larch2024` is not used. It has no dolfinx, basix, gmsh, petsc4py or pytest.
- Verified in `fenicsx-011`: dolfinx 0.11.0, basix 0.11.0, gmsh 4.15.2, scipy 1.18.0, matplotlib 3.11.1, pytest 9.1.1, PIL.
- PyMuPDF (`import pymupdf`) was installed later in session 1 and is used by `tools/render_pdf_pages.py`.
- No venv and no `pip install` of the FEniCSx stack.

## 1. Inputs reviewed

| Item | Status |
|---|---|
| `agentic_coding_prompt_annular_cvd_reactor_in_fenicsx.md` | Read fully |
| `ENVIRONMENT.md` | Read fully |
| `Literature/Lundberg 1963.pdf` | Read as OCR text. Equations are legible. Table digits are often garbled. |
| `Literature/LBNL-56760.pdf` | Read fully, including Appendix A and Fig. A2 |
| `Sources/Heat transfer in annulus with laminar flow.ipynb` | Read in detail. This is the legacy dolfin Lundberg script. |
| `Sources/Temperature evolution with FD velocity.ipynb` | Not yet read |
| `Sources/Velocity and temperature evolution in annulus.ipynb` | Not yet read |
| Heaton, Shah & Farnia, Shumway, J Electrochem Soc PDFs | Not yet opened. They are needed for Phases 2-3. |

Legacy notebook facts to carry over:

- Classic `dolfin`: `RectangleMesh`, `Expression`, `solve`, P2 elements.
- Lamb velocity profile and the fully developed temperature profile as helper functions.
- Reference values for r* = 0.25 (θm vs x̄, fully developed value 0.3312).
- A SciPy method-of-lines solver for cross-checking.

Legacy problems to fix in the port:

- The outlet is tagged at `x[1] == 1.0` regardless of the real domain length.
- The weak form has no consistent `r` weight.
- The bulk temperature is a crude point-sampled Riemann sum.
- The temperature-dependent α attempt is unfinished. It is out of scope for Phase 1.

## 2. Governing equations

Notation: r̄ = r/r_o, r* = r_i/r_o, D_h = 2(r_o − r_i), Pe = Re·Pr, x̄ = z / (D_h·Pe).

- Lamb velocity: ū(r̄) = (2/M)[1 − r̄² + B ln r̄], with B = (r*² − 1)/ln r* and M = 1 + r*² − B.
- Lundberg weight: w(r̄) = N (r̄ − r̄³ + B r̄ ln r̄), with N = 1/(2M(1 − r*)²). This equals r̄·ū / (4(1 − r*)²).
- Parabolic (Lundberg) equation: `w(r̄) ∂θ/∂x̄ = ∂/∂r̄(r̄ ∂θ/∂r̄)`.
- With axial conduction: add `+ (r̄ / (4(1 − r*)² Pe²)) ∂²θ/∂x̄²` on the right-hand side.
  - The axial coefficient is `1/(4(1 − r*)² Pe²)`, not `1/Pe²`. My earlier chat message had this wrong. The `4(1 − r*)²` comes from (r_o/D_h)².
  - The coefficient will be checked symbolically against the dimensional form in the legacy notebook before use.
- Eigenproblem (Lundberg eq. 21): `(r̄ R′)′ + λ² w R = 0` on [r*, 1].
  - θ = θ_fd + Σ cₙ Rₙ exp(−λₙ² x̄).
  - cₙ = ∫ w Rₙ θ₀ dr̄ / ∫ w Rₙ² dr̄, where θ₀ is the reduced initial profile from eqs. (4)-(11).
- Boundary conditions follow Lundberg eqs. (4)-(11) for the four kinds.
  - The first kind is a temperature step at one wall.
  - The fourth kind is a flux step at one wall, with the other wall held at the entrance temperature.

## Step A: Reference data transcription

Goal: a trusted, machine-readable copy of the published values.

1. Render the needed Lundberg pages to PNG, using `qlmanage` or `sips`, and view them. The OCR text is not reliable for digits.
2. Transcribe into `data/lundberg_tables.py`, with source table and row noted per value:
   - Eigenvalue tables: Table 2 (first kind) and Tables 3 and 4 (second, third and fourth kinds), for r* = 0.1, 0.25 and 0.5. These give λₙ² and the series constants.
   - Table 11 (first kind, inner wall step): θmi, Nu_ii and Nu_oi, for r* = 0.25 at minimum.
   - Table 18 (fourth kind, outer wall heated), r* = 0.1, 0.25 and 0.5: θoo⁽⁴⁾, θmo⁽⁴⁾, Nu_oo⁽⁴⁾ and Nu_io⁽⁴⁾.
3. Cross-check each transcribed block against the paper's own consistency conditions:
   - Terminal values: θm,fd = 0.3312 at r* = 0.25, first kind.
   - Tabulated λ₀² must match the λ₀ values listed.
   - The notebook's r* = 0.25 θm list must match Table 11.
4. Confirm the mapping of table to case. The prompt's labels "first kind, inner wall heated, I(Tw, Te)" and "fourth kind, outer wall heated, O(qw, Te)" must match Tables 11 and 18 on the page images.
5. Mark any value that remains illegible as `None`. Tests skip those entries and do not guess.

Deliverable: `data/lundberg_tables.py` and a short `data/README.md` giving provenance.

## Step B: `LundbergAnalytical` (SciPy)

Files: `parameters.py` (shared), `lundberg_analytical.py`.

1. `AnnulusParameters` dataclass:
   - Fields: `r_inner`, `r_outer`, `r_star`, `D_h`, `Re`, `Pr`, `Pe` and `include_axial_diffusion`.
   - Mesh grading parameters.
   - Helpers for the Lamb profile ū(r̄) and the weight w(r̄).
2. Eigenproblem solver:
   - Chebyshev collocation on [r*, 1], or a high-order finite-difference scheme.
   - Generalized problem `A R = λ² W R` with the BCs of each kind.
   - Solve with `scipy.linalg.eigh`, or `eig` if collocation breaks symmetry.
   - Normalise so that ∫ w R² dr̄ = 1.
   - Sort the eigenvalues and fix the eigenfunction signs.
3. Quantities, for each of the four kinds, as functions of x̄:
   - The series coefficients cₙ.
   - Bulk temperature θm(x̄).
   - Wall temperatures.
   - Wall heat flux.
   - Local Nu_ii, Nu_oo and the other cross terms.
4. Optional Lévêque small-x̄ asymptote (∝ x̄^(−1/3)), using the Table 1 constants. Use it only when x̄ is below the point where the series with N modes is converged.
5. Convergence control: the number of modes and the collocation points are parameters. The class reports whether the series has converged at a given x̄.

Acceptance:

- λ₀², λ₁², λ₂² match the published Table 2 entries to ≤ 0.1% at r* = 0.1, 0.25 and 0.5, for the first kind.
- The same holds for the fourth kind.

## Step C: `AnnulusMeshBuilder` (Gmsh, in-memory)

File: `mesh_builder.py`.

1. Domain: (r̄, x̄) ∈ [r*, 1] × [0, x̄_max].
   - Use dimensionless coordinates in the solver so the same mesh serves any Pe.
   - Dimensional mapping is available through `AnnulusParameters`.
2. Transfinite structured quads or triangles:
   - Geometric grading toward x̄ = 0, since the thermal layer is thin near the step.
   - Bump or Progression grading toward r̄ = r* and r̄ = 1.
3. Physical tags: `Inlet`, `Outlet`, `InnerWall`, `OuterWall`, plus a 2-D domain tag.
4. Follow the guardrails:
   - `import dolfinx.io.gmsh`.
   - Call `gmsh.model.geo.synchronize()` before `addPhysicalGroup`.
   - Unpack `model_to_mesh` defensively into `mesh`, `cell_tags` and `facet_tags`.
   - No `.geo` or `.msh` files are written. Gmsh is initialised and finalised inside the builder.
5. Self-check: after building, assert that every boundary facet carries one of the four tags.

## Step D: `LundbergSolver` (DOLFINx 0.11)

File: `solvers/lundberg.py`.

1. Function space: Lagrange P1 or P2 on the mesh. P2 is the default, as in the legacy script.
2. Coefficients as UFL expressions of `r = x[0]`:
   - Lamb profile, `w(r̄)` or `ū(r̄)`, written directly in UFL.
   - Avoid the legacy `log1p` workaround. r̄ ≥ r* > 0, so `ufl.ln` is safe.
3. Weak form, with every `dx` multiplied by `r`:
   - Parabolic: `w θ_x v dx + θ_r v_r r dx` (radial diffusion only, so `T.dx(0) * v.dx(0) * r`).
   - Elliptic (`include_axial_diffusion=True`): add the axial term with coefficient `1 / (4(1 − r*)² Pe²)`.
   - For the elliptic form the full gradient inner product can be used with the matching weighting. This is verified against the parabolic form as Pe grows.
4. Boundary conditions by kind:
   - Dirichlet on `Inlet`, `InnerWall` and `OuterWall` for the first kind.
   - Neumann flux terms on `ds(InnerWall)` or `ds(OuterWall)` for the fourth kind.
   - The outlet is natural (zero flux).
5. Solver:
   - `import dolfinx.fem.petsc`.
   - `LinearProblem` with raw UFL forms and `petsc_options_prefix="lundberg_"`.
   - Direct LU solver.
6. Post-processing methods:
   - Bulk temperature θm(x̄) by weighted integrals over x̄ = const slices. Use interpolation onto lines, or `assemble_scalar` with a narrow-slab indicator if slices are not available. Do not use a point-sampled Riemann sum.
   - Wall temperatures and wall fluxes, giving local Nu.
   - DOF-to-coordinate mapping via `V.tabulate_dof_coordinates()` for any tripcolor or tricontourf plot.
7. Known risk: pure Galerkin is not well behaved for the parabolic limit with no x̄-diffusion. Order of mitigation:
   - Try Galerkin as-is and inspect for oscillations.
   - If oscillatory, use a very large Pe (for example 1e4) as the "parabolic" case.
   - If still oscillatory, add SUPG-style stabilisation along x̄.
   - Any stabilisation is documented and switchable, and is reported in the verification table.
8. Corner singularity at (r*, 0), where the wall value jumps from 0 to 1, is handled through grading. Quantities of interest are bulk and wall values away from x̄ < 1e-4.

## Step E: Tests, verification table and plots

Files: `tests/test_phase1_*.py`, `examples/phase1_verification.py`.

**Automated tests (`pytest`, run with the `fenicsx-011` interpreter):**

1. Analytical module:
   - Eigenvalues vs Tables 2-5.
   - θm and Nu vs Table 11 (first kind, r* = 0.25) at x̄ ≥ 0.001.
   - Table 18 (fourth kind, outer wall heated) for r* = 0.1, 0.25 and 0.5.
   - Terminal values (θm,fd = 0.3312 at r* = 0.25).
   - Sanity checks: series sums to θ₀ at x̄ → 0 within the truncation tolerance, and monotone behaviour.
2. FEniCSx parabolic vs analytical:
   - Compare θm at mid-range x̄ with a mesh-refinement study, and report the observed convergence order.
3. FEniCSx with axial diffusion:
   - Pe = 1, 10, 100 and 1000.
   - The difference from the parabolic result must fall as Pe grows.
   - It must be visible (not negligible) at Pe ≲ 10.
4. Tolerances are set after the data is transcribed. Starting targets are ≤ 1% for x̄ ≥ 0.01 and 2-5% for smaller x̄, where Lundberg quotes 1-5% uncertainty in the tabulated values. They are agreed with you before being locked in.

**Verification table and plots (`examples/phase1_verification.py`):**

1. A table with these columns for each case and x̄:
   - (a) published Lundberg value;
   - (b) `LundbergAnalytical`;
   - (c) `LundbergSolver`, parabolic;
   - (d) `LundbergSolver`, with axial diffusion at low and high Pe.
2. Plots:
   - θm vs x̄ (log axis) at r* = 0.25, first kind, inner wall step, matching LBNL Fig. A2.
   - Fourth-kind outer-wall quantities for r* = 0.1, 0.25 and 0.5.
   - A temperature field contour using `tricontourf` and `tabulate_dof_coordinates`.
   - A mesh-convergence plot.
3. Output goes to `examples/output/` as PNG, plus a printed table.

## Order of work and gates

1. A, then B. Gate: eigenvalues and Table 11 values reproduced.
2. C and D, using B as the oracle. Gate: parabolic FEM matches analytical within tolerance.
3. E, then a Phase 1 sign-off from you. Phase 2 does not start before that.

## Open items to confirm with you

- The agreed numeric tolerances in Step E.
- Whether SUPG or large-Pe stabilisation is acceptable if plain Galerkin oscillates in the parabolic limit.
- Whether the two unread notebooks hold code or data you want reused, for example the method-of-lines solver, before I treat the legacy notebook as the only source.
