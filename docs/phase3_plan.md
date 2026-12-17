# Phase 3 Plan: variable-property low-Mach gas flow — Shumway & McEligot (1971)

> Status: steps A-F implemented (session 4-5). Read together with
> [`docs/legacy_vba_and_data_notes.md`](docs/legacy_vba_and_data_notes.md). Current results and the
> remaining work are in [`STATUS.md`](STATUS.md) ("Phase 3" section); the short version:
> TABLE I transcribed and self-consistent, solver + properties done, 17 tests pass. The
> constant-property run must freeze the air properties at 300 K with the wall HEATED
> (`properties.ConstantProperties`, T_w/T_e = 1.5). Session 7 fixed a MAJOR solver bug (missing
> r_o factor in the advection terms — mesh is in nondimensional coordinates but the weak forms
> used dimensional velocity; see STATUS.md); after the fix the cp validation vs TABLE I PASSES
> (Nu_i within ~4% at 7/8 stations, mesh-converged) and the full variable-property FE run
> (`tools/shumway_fe_full.py`) is done qualitatively vs the digitised curves. Session 7 also added
> the **Fig. A4 FD first pass**:
> a scipy port of the legacy VBA parabolic solver
> (`annular_cvd/solvers/parabolic_vr0_coupled.py` + `tools/replicate_fig_a4.py`) reproduces the
> LBNL report's Fig. A4 (simultaneous T+v development, theta_m / p+ / reduced wall fluxes) — the
> theta_m panel matches the report's shape and range; reduced-flux normalisation is still
> reconstructed. The full 3-field FEniCSx solve remains the accurate target. The historical
> notes below are kept for provenance.

## What Phase 3 adds

Temperature-dependent gas properties and the low-Mach (thermally expandable) flow model, on top of the Phase 2
developing-flow capability:

- Density from the ideal gas law at fixed pressure: `rho(T) = P0 M / (R T)` — the gas expands as it heats.
- `mu(T)`, `k(T)`, `Cp(T)` as UFL expressions evaluated at `T(x, r)`.
- Mass-conservative continuity `div(rho u) = 0` instead of `div u = 0`.
- The full convective terms that the constant-property phases could hide: `rho u . grad(u)` with variable rho,
  and variable-coefficient diffusion (`div(mu grad u)`, `div(k grad T)` — note the VBA code dropped `dk/dr dT/dr`).

## Solver strategy

Extend `DevelopingFlowSolver` into `VariablePropertyFlowSolver` (`annular_cvd/solvers/variable_property.py`):

- Monolithic 3-field `(u, p, T)` P2-P1-P2 Taylor-Hood, PETSc SNES, as in the project prompt. The Phase 2
  sequential flow-then-energy split is no longer valid because rho(T) couples them in both directions.
- Property correlations as UFL `Expression`s, kept in one module (`annular_cvd/properties.py`) so Phase 4
  (H2/SiH4 mixture) reuses them: power laws for air first (Shumway's case), the H2 correlations from
  `H2.bas` in the same file, ready for Phase 4.
- Decide early: solve **dimensional** equations (SI, as in Phases 1-2 code) and non-dimensionalise only in
  post-processing to compare with Shumway's x+ / Nu+ variables.
- Reuse `AnnulusMeshBuilder`, `dolfinx_compat.py`, and the Phase 2 BC/BC-tag conventions unchanged.
- Newton convergence is the main new numerical risk (strong T-rho coupling, large property ratios across the
  gap: rho(1123 K)/rho(300 K) ~ 0.27). Start from the constant-property Phase 2 solution as the initial guess
  and ramp the wall temperature in a few continuation steps if needed.

## Validation strategy: reproduce Shumway & McEligot via your VBA comparison (your report Fig. A4)

The precedent from Phase 2 applies: the VBA result is a **baseline**, not a target. The targets are the
digitised literature data; the VBA curve shows where the old approximations (frozen properties lagged one x
step, `dk/dr dT/dr` and `dmu/dr` dropped, v_r = 0) deviate.

- `Sources/old calculations/Shumway_lit.txt` (10 rows, digitised from Shumway's curves) is the primary target:
  columns x+ and three dependent quantities, Nu falling 41.4 -> 9.7. Column meanings **to be confirmed with
  you** before they are transcribed into `annular_cvd/reference/shumway_data.py` (they look like x+,
  theta_m or wall/bulk temperature rise, a second temperature-like column, and Nu; the last column flips from
  1e-6 to 1e-4, meaning to be confirmed — possibly a tolerance flag or a second series).
- `Sources/old calculations/Shumway_calc.txt` (301 rows) is the VBA baseline to overlay in the same figure, so
  the new solver can be shown to land on the literature curve where the VBA one does not — the Phase 3
  analogue of your Figure A4.
- Case(s): air, r* = 0.25, the fundamental solutions Shumway tabulates (e.g. 4th kind `Q_i+ = 20, T_o+ = 1`
  and/or 2nd kind `Q_i+ = 20, Q_o+ = 0`); exact case parameters (wall flux, inlet T, pressure) to be read off
  from `Literature/Shumway 1971 ...pdf` pages when the transcription step happens.
- Targets reported as `Nu_i(x+)/Nu_i,cp` (normalised by the constant-property result, which Phase 1/2 already
  compute) and `f Re` — this isolates the variable-property effect, which is the paper's point.
- Where Shumway gives only figures, digitise with the same care as Heaton Table 2 (render pages with
  `tools/render_pdf_pages.py`, record provenance and misprints in `PAPER_MISPRINTS` /
  `KNOWN_INCONSISTENCIES` as in `lundberg_tables.py`).

## Steps

**A. Confirm data**: agree the meaning of the `Shumway_lit.txt` columns and the exact Shumway case(s) to run;
render and read the relevant paper pages.

**B. Reference module**: `annular_cvd/reference/shumway_data.py` with the digitised values, provenance, and a
self-consistency test (monotonicity, fully developed limits, cross-check against the constant-property limit
as `Q+ -> 0`).

**C. Properties module**: `annular_cvd/properties.py` — air power laws (Shumway) + H2 correlations from
`H2.bas`, unit-tested against tabulated values at fixed temperatures.

**D. Solver**: `annular_cvd/solvers/variable_property.py`, monolithic 3-field SNES solve, continuation in wall
temperature, built directly on the Phase 2 solver's structure.

**E. Verification ladder** (each rung must pass before the next):
1. Constant-property limit: set all properties constant, recover Phase 2 results to machine-tolerance level
   (this catches coupling bugs before variable properties enter).
2. Mild heating: small property ratio, compare against a perturbation estimate.
3. Full Shumway case: `Nu_i/Nu_i,cp` and `f Re` vs x+ against `Shumway_lit.txt`, with the VBA
   `Shumway_calc.txt` overlaid (the new Fig. A4). First step done (session 7): the VBA-style FD
   code itself has been ported to scipy (`annular_cvd/solvers/parabolic_vr0_coupled.py`) and the
   LBNL Fig. A4 case reproduced — see `tools/replicate_fig_a4.py` and
   `examples/output/phase3/fig_a4_fd_replica.png`.

**F. Tests and outputs**: `tests/phase3/`, `examples/phase3/phase3_verification.py`, figures and table in
`examples/output/phase3/`.

## Gates

1. Data columns and case parameters confirmed with you.
2. Reference transcription self-consistency test passes.
3. Constant-property limit of the new solver reproduces Phase 2.
4. Shumway Nu ratio and f Re within agreed tolerances (proposed: <= 5 % on `Nu_i/Nu_i,cp` away from x+ < 1e-3,
   <= 5 % on fully developed f Re; tightened after the transcription is done).
5. Phase 3 signed off by you before Phase 4 (LBNL reactor) starts.

## Resolving the unknowns (you ran the VBA case ~25 years ago; answers are inferred from the files)

Since the case parameters are not remembered, they are reconstructed from the artefacts themselves, as
follows. This inference work is **step A** of the plan and happens before any solver code.

1. **Column meanings of `Shumway_lit.txt` / `Shumway_calc.txt`.** Both files have 5 columns and the two files
   agree closely on columns 2-4 (e.g. row x+ = 1e-3: lit `0.022 0.184 16.48` vs calc `0.0249 0.180 16.14`), so
   `Shumway_calc.txt` was produced to mimic the same quantities as the digitised table. Column 1 = x+
   (axial), and columns 2-4 rise/track together then Nu (col 4) falls 41.4 -> 4.6 — consistent with
   (bulk-temperature rise, wall-to-bulk temperature difference or similar, Nu). The plan: render the Shumway
   1971 pages (`tools/render_pdf_pages.py`), find the figure/table whose curve starts at ~41 and falls to ~4.6
   over x+ = 1e-4..0.1, and identify the columns by numerical matching, not memory. Column 5 (1e-6 -> 1e-4 ->
   8.8e-3 -> 0.974) grows smoothly and looks like a second dependent variable (possibly dp/dz-related or a
   dimensionless wall flux) — resolved the same way from the paper.
2. **Which case.** The VBA code as saved is configured for the *Hashimoto/LBNL geometry* (r_i = 1.5 mm,
   r_o = 12.5 mm, L = 0.15 m, T_rod = 1023 K, T_outer = 293 K) with H2 properties and a prescribed dp/dz ramp
   (`v_equation.bas`: -0.15 Pa/m at inlet, doubled over the tube length), NOT obviously for Shumway's air
   annulus. So the `Shumway_calc.txt` run was probably the solver exercised on a Shumway-like heated-annulus
   case with whichever globals were set that day. The reconstruction procedure: re-run the *physics* (not the
   old code) through the new Phase 3 solver for the Shumway case identified in (1), and use
   `Shumway_calc.txt` purely as a qualitative overlay of where the old approximations landed.
3. **Overlay in the final figure:** yes by default — the new Fig. A4 analogue shows literature data (symbols),
   new solver (line), VBA baseline (dashed), since that comparison is the historical record and costs nothing.
   Drop it from the published verification table; only the literature data is a pass/fail target.
