# Phase 2 Plan: Developing Flow — Heaton, Reynolds & Kays (1964), Shah & Farnia (1974)

> **Status: complete.** Phase 1 signed off (342 tests). Phase 2 implemented and validated: 357 tests pass,
> Heaton Table 2 reproduced within the stated tolerances (see `STATUS.md`).

## Scope

Steady, axisymmetric, constant-property Navier–Stokes + energy in the annulus with a **uniform (flat)
inlet velocity profile** and simultaneously developing temperature. Constant properties; no buoyancy,
no variable properties, no axial conduction of heat (Pr enters only through the energy equation).

- Geometry / dimensionless groups as in Phase 1: r̄ = r/r_o, r* = r_i/r_o, D_h = 2(r_o − r_i).
- Hydrodynamic development length variable: Z = (z/D_h)/Re.
- Thermal development variable: x̄ = (z/D_h)/(Re·Pr).

## New code

| Item | File |
|---|---|
| Reference transcription of Heaton Table 2 + Table 3 | `annular_cvd/reference/heaton_tables.py` |
| `DevelopingFlowSolver` (P2–P1 Taylor–Hood, PETSc SNES, monolithic NS) | `annular_cvd/solvers/developing_flow.py` |
| Simultaneously developing temperature (fundamental solution 2nd kind, constant wall flux) | same solver, energy stage |
| Tests | `tests/phase2/` |
| Verification scripts + figures | `examples/phase2/`, output in `examples/output/phase2/` |

## Reference data (transcribe from page images, not OCR)

All from `Literature/Heaton 1964.pdf` (rendered to `output_pages/heaton_pNN.png`, 200 dpi).

- **Table 2** (fundamental solution of the 2nd kind, developing velocity + temperature, constant heat
  flux at one wall, other wall insulated), pages 12–15:
  - p12: r* = 0.02, 0.05; p13: r* = 0.10, 0.25 (landscape); p14: r* = 0.50; p15: Table 3
    (parallel plates r* = 1.0, circular tube r* = 0).
  - Blocks: inner wall heated (`Nu_ii`, `θ_ii−θ_mi`, `θ_oi−θ_mi`, `θ_mi`) and outer wall heated
    (`Nu_oo`, `θ_oo−θ_mo`, `θ_io−θ_mo`, `θ_mo`), each at Pr = 10.00, 0.70, 0.01.
  - Rows: x̄ = 0.00010, 0.0010, 0.0025, 0.0050, 0.010, 0.025, 0.050, 0.10, 0.25, ∞.
  - Subscript notation `0.0_3 133` → 1.33e-4, as in the Lundberg transcription.
- **Table 3** (r* = 0 and 1 limits), page 15.
- **Shah & Farnia (1974):** no numeric tables; f_x·Re and f_app·Re are given only as figures.
  Validation against this paper is limited to (a) the exact fully developed relations, eqs. (4)–(10),
  and (b) qualitative comparison of entrance-region f_app·Re curves (Fig. 7) if computed.

## Built-in consistency conditions for the transcription (tests)

1. Nusselt definition (Heaton eq. 40): `Nu_ii = 1/(θ_ii − θ_mi)` (same for the oo block) — digit-level check.
2. Bulk temperature (eq. 39): `θ_m = 4 r* x̄ / (1 + r*)` at every row (and → ∞ behaviour consistent).
3. Heat balance / asymptotes: fully developed terminal values constant across the last rows;
   for the 2nd kind the fully developed `Nu` values must match the standard constant-flux annulus values
   (Lundberg Tables for large x̄; also cross-check r* = 0 and 1 blocks against the classical tube /
   parallel-plate constant-flux Nu: 4.364 tube, 6.0 parallel plates at Pr → large... as printed).
4. Monotonicity of Nu(x̄) decreasing and θ_m(x̄) increasing.
5. Misprints and unresolvable entries recorded in `PAPER_MISPRINTS` / `KNOWN_INCONSISTENCIES` with the
   reason, exactly as in `lundberg_tables.py`.

## Solver design

`DevelopingFlowSolver` (extends Phase 1 conventions):

- Mixed P2–P1 Taylor–Hood; axisymmetric weak form with `r dx` weighting and hoop term `2 μ u_r/r · v_r/r`
  (per `docs/project_prompt.md` guardrails); all dolfinx-version-specific calls in `dolfinx_compat.py`.
- Nonlinear solve: PETSc SNES via `dolfinx.fem.petsc.NonlinearProblem`, `snes_linesearch_type: bt`,
  direct LU (MUMPS if available, else superlu_dist).
- BCs: flat inlet u_z = U_m (or plug profile), u_r = 0 at z = 0; no-slip at both walls;
  natural zero-traction outflow.
- Energy stage solved after flow with the computed velocity field (constant properties):
  constant-flux BC at the heated wall (2nd kind), insulated other wall, inlet θ = 0, natural outlet.
- Post-processing matching Phase 1 conventions: `evaluate(x)` dict with `theta_m`, `Nu_i`/`Nu_oo`
  keys compatible with the comparison scripts.

## Validation targets and tolerances

| Target | Source | Tolerance (proposed) |
|---|---|---|
| `Nu_ii(x̄)`, r* = 0.5, Pr = 0.01, 0.7, 10 | Heaton Table 2, p14 | ≤ 5 % for x̄ ≥ 1e-3 (Heaton's integral method itself is approximate); ≤ 10 % below |
| `Nu_ii`, r* = 0.1, 0.25, 10.0 block | Heaton Table 2, p13 | ≤ 5 % at x̄ ≥ 1e-3 |
| Fully developed Nu (all r*) | Table 2 ∞ rows + Shah & Farnia eq. (5) consistency | ≤ 2 % |
| f_x·Re fully developed = 16(1−r*)/m | Shah & Farnia eq. (5) | ≤ 1 % |
| u_max/U_m development vs Z (r* = 0.1) | Heaton hydrodynamic part / Shah-Farnia Fig. 7 (qualitative) | graphical |

Rationale for looser thermal tolerances than Phase 1: Heaton's results come from an **integral method**,
not an exact series, so the published numbers themselves carry a few per cent of method error.
This will be confirmed in the first comparison run before the tolerances are frozen.

## Fig. A3 replica (session 6, follow-up) — OPEN ITEM: FD-line provenance
> **Status: figure produced, but the FD line plotted from `v_Del_data_calc.txt` does not yet
> match the FD line printed in Fig. A3 of LBNL-56760. To be revisited.** The literature points
> and the FE curves are settled; only the "calc" line provenance is open (possible candidates:
> different Z normalisation in the old export, a different r*, or the export belonging to a
> different figure/run).

Fig. A3 of LBNL-56760 (development of u_max/U_m in Z at r* = 0.1, flat inlet) is
reproduced by `tools/replicate_fig_a3.py` -> `examples/output/phase2/fig_a3_replica.png`.

- **Reference data source:** the plotted points and FD line are NOT hand-digitised; they come from
  the VBA-era exports `Sources/old calculations/v_Del_data_lit.txt` (cols 1-2 = Heaton et al. 1964,
  cols 3-4 = Shah & Farnia 1971) and `Sources/old calculations/v_Del_data_calc.txt` (the report's
  own v_r = 0 finite-difference line, plateau 1.575).
- **FE model at three Re** (100, 400, 1000; 80x600 graded mesh, full elliptic Navier-Stokes).
- **Findings:**
  1. For Z between ~1e-2 and 1e-1 the FE curves, the report's FD line and the literature points all
     converge to the Lamb fully developed value 1.5673 — good agreement.
  2. At small Z (≲ 1e-2) the FE curves lag the FD line and the literature points, worst at low Re.
     Cause: Heaton (integral method) and Shah & Farnia (Patankar-Spalding marching) both use the
     **boundary-layer approximation** (axial momentum diffusion neglected); the FE solves the full
     elliptic NS where axial viscous diffusion smears the inlet vorticity and delays boundary-layer
     growth. The effect shrinks with increasing Re (the curves move toward the FD line as Re grows),
     confirming it is the Re -> infinity boundary-layer limit. The FE curve is mesh-converged
     (< 1 % between 48x300 and 80x600), so the offset is physical, not numerical.
  3. The FE curve is Re-universal for Z >~ 2e-3 (curves collapse when plotted in Z), as required.

## Deliverables / sign-off

1. `annular_cvd/reference/heaton_tables.py` + updated `annular_cvd/reference/README.md` (provenance, misprints).
2. `tests/phase2/` — reference-data QC + solver verification (all pass in the `fenicsx-011` env on WSL).
3. `examples/phase2/phase2_verification.py` — table + figures (Nu vs x̄ per Pr; u_max development; f·Re).
4. Updated `STATUS.md`, `README.md` phase table, `ENVIRONMENT.md` (WSL/fenicsx-011 machine notes).
5. Numbers reviewed with the user before sign-off.
