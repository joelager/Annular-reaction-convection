# Annular reaction-convection (silane CVD reactor) with FEniCSx

Laminar flow, heat transfer and silicon CVD in a concentric annular reactor (LBNL-56760 baseline reactor, Ager et al.
2004), built up in verified phases. The full phase plan is in [`docs/project_prompt.md`](docs/project_prompt.md);
current progress and how to resume are in [`STATUS.md`](STATUS.md); machine and interpreter notes are in
[`ENVIRONMENT.md`](ENVIRONMENT.md).

| Phase | Physics | Verified against | State |
|---|---|---|---|
| 1 | Thermal entry, constant properties, Lamb flow (+ optional axial conduction) | Lundberg, McCuen & Reynolds 1963 (4 fundamental solutions) | **done** |
| 2 | Developing flow (Navier-Stokes, flat inlet) and simultaneously developing temperature | Heaton et al. 1964, Shah & Farnia 1974, Nouar et al. 1995 (full-NS) | **done and signed off** |
| 3 | Variable-property low-Mach gas | Shumway & McEligot 1971 | **in progress** (solver, properties, TABLE I transcription done; cp-run validation vs TABLE I PASSES — Nu_i within ~4% at 7/8 stations; variable-property FE run vs digitised data qualitative, see `docs/phase3_plan.md` and STATUS.md) |
| 4 | LBNL baseline reactor: H2 + SiH4, isothermal rod | LBNL-56760 | not started |
| 5 | Buoyancy, unheated entry / upstream preheating, resistively heated rod + radiation | (beyond 2004 model) | not started |

## Layout

```
annular_cvd/                 the package (import annular_cvd ...; used straight from the source tree)
  parameters.py              AnnulusParameters: geometry, Pe/Re/Pr, physics toggles, mesh controls, Lamb profile
  mesh_builder.py            AnnulusMeshBuilder: in-memory Gmsh structured mesh with facet tags
  dolfinx_compat.py          the ONLY place for dolfinx calls that differ between versions (0.11 / 0.12 ...)
  analytical/lundberg.py     LundbergAnalytical: Sturm-Liouville eigenfunction series (SciPy), 4 kinds
  solvers/lundberg.py        LundbergSolver: DOLFINx FEM, 1st and 4th kind, optional axial conduction
  solvers/lundberg_mol.py    MOLSolver: finite-volume method of lines (SciPy), no dolfinx needed
  solvers/developing_flow.py DevelopingFlowSolver: axisymmetric NS (P2-P1 SNES) + thermal entry, 2nd-kind flux
  solvers/variable_property.py VariablePropertySolver: low-Mach NS + energy, variable rho/mu/k/cp (SNES, T_wall continuation, Lamb inlet option)
  properties.py              air power laws, legacy VBA H2/SiH4 correlations, ConstantProperties (frozen) — UFL-ready
  reference/                 published reference values + their provenance (lundberg_tables.py, heaton_tables.py, shumway_data.py)
tests/phase1/  tests/phase2/  tests/phase3/    pytest suite per phase
examples/phase1/  examples/phase2/  examples/phase3/   runnable scripts; output to examples/output/phaseN/ (git-ignored)
docs/                        project prompt (phase plan), phase plans and results notes
tools/                       helper scripts (PDF page rendering used to transcribe the tables)
Literature/  Sources/        papers and the legacy notebooks (read-only inputs)
```

## Running

Use the conda env described in [`ENVIRONMENT.md`](ENVIRONMENT.md) (no venv). From the project root:

```bash
PY=/path/to/miniforge3/envs/<env>/bin/python        # see ENVIRONMENT.md for each machine
$PY -m pytest tests -q                              # whole suite (about 1 minute)
$PY -m pytest tests/phase1 -q                       # one phase
$PY examples/phase1/phase1_verification.py          # table + figures, all four kinds (about 2 minutes; --quick is faster)
$PY examples/phase1/axial_diffusion_study.py        # effect of axial conduction for the notebook reactor
$PY examples/phase1/compare_solvers.py              # table vs analytical vs MOL vs FEniCSx, r* = 0.25
$PY examples/phase2/phase2_verification.py          # Phase 2: Nu_ii vs Heaton + u_max development (a few minutes)
$PY examples/phase3/phase3_verification.py          # Phase 3: TABLE I cp validation + heated run (10-20 min)
$PY tools/shumway_fe_full.py                        # Phase 3: variable-property FE vs digitised Shumway curves (10-20 min)
$PY tools/replicate_fig_a4.py                       # legacy VBA parabolic solver: LBNL report Fig. A4 replica
$PY tools/compare_fd_fe_fig_a4.py                   # FD vs FE bulk temperature for the same gas/flow case
```

`pyproject.toml` puts the project root on the Python path for pytest, so no installation step is needed. Scripts in
`examples/` add the root to `sys.path` themselves.

## Conventions for adding a phase

1. New physics goes in a new module under `annular_cvd/solvers/`, composing `AnnulusParameters` (add fields, do not
   fork it) and `AnnulusMeshBuilder` (extend it, e.g. an unheated entry section is already supported via `x_min < 0`).
2. Every solver exposes `evaluate(x)` returning a dict with the same keys as `LundbergAnalytical.evaluate`
   (`theta_m`, `Phi_i`, `Phi_o`, `Nu_i`, `Nu_o`, ...) where that makes sense, so the comparison scripts can be reused.
3. Published reference values go in `annular_cvd/reference/` with provenance, a record of paper misprints and a
   self-consistency test, as done for Lundberg. Transcribe from page images, not from OCR text.
4. dolfinx API calls that changed between releases go through `annular_cvd/dolfinx_compat.py`.
5. Tests in `tests/phaseN/`; scripts in `examples/phaseN/`; results in `examples/output/phaseN/` (git-ignored).
6. A phase is signed off only when its verification script and tests pass and the numbers are agreed with the user.
