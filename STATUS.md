# Project Status / Handoff

Last updated at the end of Phase 1 (session 2). Read this first when resuming; project layout and conventions are in
[`README.md`](README.md), machine/interpreter notes in [`ENVIRONMENT.md`](ENVIRONMENT.md).

## TL;DR

- **Phase 1 is complete and SIGNED OFF by you** (end of session 2). 342 tests pass (about 45 s).
- All four of Lundberg's fundamental solutions (1st kind inner/outer temperature step, 4th kind inner/outer flux) are
  implemented three independent ways (analytical eigenfunction series, method of lines, FEniCSx) and the analytical
  solution is checked against every printed value of Tables 11, 12, 17 and 18 for r* = 0.1, 0.25, 0.5.
- Axial conduction is implemented in the FEM solver and studied for your reactor (Pe = 13.66), see below.
- **Phase 2 has not been started.** It is unblocked now that Phase 1 is signed off; see "Open items" for what to decide first.
- You are making the git commit of Phase 1 yourself (see "Suggested commit").

## How to run things

```bash
PY=/path/to/miniforge3/envs/<env>/bin/python     # Intel Mac: /Users/jwager/miniforge3/envs/fenicsx-011/bin/python
cd <project root>
$PY -m pytest tests -q                           # expect: 342 passed
$PY examples/phase1/phase1_verification.py       # all four kinds: table, 5 figures, summary (--quick for a fast run)
$PY examples/phase1/axial_diffusion_study.py     # axial conduction, reactor case + Pe sweep
$PY examples/phase1/compare_solvers.py           # r* = 0.25 inner step: table vs analytical vs MOL vs FEniCSx
$PY examples/phase1/two_wall_fixed_temperature.py
```

Outputs go to `examples/output/phase1/` (git-ignored; regenerate with the commands above).

## Results

### Analytical solution vs the printed tables (all four kinds)

`examples/output/phase1/verification_summary.txt`, 498 printed values, worst relative deviation per table and r*:

| Table / kind | driven-wall and bulk quantities, x >= 1e-3 | induced-wall quantities, x >= 1e-3 | x < 1e-3 |
|---|---|---|---|
| T11 `1i` (1st kind, inner step) | <= 0.3 % | <= 3.0 % | <= 0.9 % |
| T12 `1o` (1st kind, outer step) | <= 0.11 % | <= 4.0 % | <= 0.4 % |
| T17 `4i` (4th kind, inner heated) | <= 1.0 % | <= 1.7 % | <= 8.7 % |
| T18 `4o` (4th kind, outer heated) | <= 0.5 % | <= 0.9 % | <= 3.2 % |

(Eigenvalues, Tables 2, 4, 5: within 0.15 %.) The larger numbers are all in the regimes where Lundberg himself says his
values are weaker: exponentially small induced fluxes, and x_bar <= 1e-3 where the high-mode constants were extrapolated.
The tolerances used by the tests (`tests/phase1/test_analytical_all_kinds.py`) are 1.5 % driven, 6 % induced at
x <= 0.01, 10 % for x < 1e-3. The analytical solution also satisfies the exact heat balance
`d(theta_m)/dx = 4 (r* Phi_i + Phi_o)/(1 + r*)` for all four kinds, independent of the tables.

### FEniCSx solver vs analytical (parabolic limit, P2, first axial cell 2e-5)

| Mesh (n_r x n_x) | theta_m error (x >= 1e-2) | driven-wall Nu error |
|---|---|---|
| 20 x 75 | ~2e-3 | ~3e-4 |
| 40 x 150 | ~1e-4 | ~9e-5 |
| 80 x 300 | ~1e-5 | ~2e-5 |

Observed convergence order about 2 (`fig_mesh_convergence.png`). All four kinds reproduce the analytical solution; the
imposed unit flux of the fourth-kind cases is recovered by the computed wall gradient to 3e-3 (40 x 150), and the
integrated heat balance closes to 3e-3. Plain Galerkin needed no stabilisation: a small undershoot (-5e-5 on 40 x 150,
where the exact theta is ~1e-7) sits ahead of the thermal front and shrinks with refinement; the nodal maximum can
exceed 1 by a few percent only at the corner (r*, 0) on fine meshes (single node, does not affect theta_m or Nu).
**The first axial cell must stay small** (<= 1e-4): with 5e-4 or more the wall flux is badly wrong at small x_bar.

### MOL solver (your notebook method, dimensionless, finite volume, Radau)

Agrees with the analytical theta_m to ~1e-4 (cosine grid, N = 200) and ~1e-2 at x = 1e-4 for the uniform N = 100 grid
of the notebook. Only the two first-kind cases are provided (`"1i"`, `"1o"` via wall temperatures).

### Axial conduction (r* = 0.25, inner wall hot, outer wall at T_e)

Reactor case from the notebook: r_i = 2 mm, r_o = 8 mm, D_h = 12 mm, H2 at 2 L/min with 300 K properties
(alpha = 1.554e-4 m2/s), so Pe = 13.66 and the axial coefficient is c = 2.4e-3. The coefficient
`1/(4 (1-r*)^2 Pe^2)` was verified against the dimensional equation (`tests/phase1/test_axial_coefficient.py`).
Results are mesh-converged to ~1e-4. Two inlet treatments give different answers:

- **D (notebook set-up):** inlet at T_e exactly at the start of the hot wall.
- **U:** gas enters far upstream and the walls upstream of the step are adiabatic, so axial conduction can pre-heat the
  gas ahead of the hot section (physically relevant when the heated zone is preceded by gas-filled tube).

| Pe | theta_m at z* = 0.01: parabolic / D / U | z*(theta_m = 0.9 fd): parabolic / D / U | theta_m just upstream of step, fraction of fd | upstream preheat length (1 %), D_h |
|---|---|---|---|---|
| 1 | 0.092 / 0.018 / 0.272 | 0.080 / 0.42 / 0.12 | 0.81 | 4.3 |
| 3 | 0.092 / 0.043 / 0.217 | 0.080 / 0.17 / 0.10 | 0.61 | 1.3 |
| **13.66** | **0.092 / 0.080 / 0.122** | **0.080 / 0.089 / 0.082** | **0.18** | **0.24** |
| 30 | 0.092 / 0.087 / 0.102 | 0.080 / 0.083 / 0.080 | 0.074 | 0.10 |
| 100 | 0.092 / 0.091 / 0.094 | 0.080 / 0.0805 / 0.0801 | 0.020 | 0.02 |
| 1000 | 0.092 / 0.092 / 0.092 | 0.080 / 0.080 / 0.080 | 0.0007 | 0 |

At Pe = 13.66 the fully developed value is unchanged and only the approach to it differs: with the inlet at the step,
theta_m(0.01) is 14 % lower than parabolic and the 90 % point moves from z* = 0.080 to 0.089 (+11 %); with a far-upstream
inlet the gas is at 18 % of its final bulk value at the step (pre-heated over about 0.24 D_h, about 3 mm), theta_m(0.01) is
33 % higher, and the 90 % point is 2 % later. The deviation decays roughly as 1/Pe (about 1 % at Pe = 100).

Caveats: (1) Pe uses 300 K properties; at CVD temperatures alpha grows faster than the gas speed, so the local Pe in the
hot zone is lower (rough guess: factor 2-3, not computed) and axial conduction matters more: Phase 3 should quantify
it. (2) Only conduction of heat; axial diffusion of silane has its own Pe_mass = U D_h / D_SiH4 (not computed).
(3) Natural (zero-gradient) outlet, domain at least 4 D_h long.

## Findings you should know about

1. **The OCR text layer of `Lundberg 1963.pdf` is unreliable for digits.** All numbers were read from page images
   (`tools/render_pdf_pages.py`); the transcription is checked against the paper's own relations by
   `tests/phase1/test_reference_data.py`.
2. **The paper contains misprints**, recorded in `annular_cvd/reference/lundberg_tables.py`:
   - `PAPER_MISPRINTS` (corrected value stored): Table 11 r* = 0.5 `Phi_oi` (3 decimal-point slips); Table 18 r* = 0.02
     x = 0.05; **new in session 2:** Table 12 r* = 0.02 `Phi_oo` (3 decimal-point slips), r* = 0.25 x = 0.0025 `Nu_oo`
     (1.300 -> 8.300), r* = 0.1 x = 0.05 `theta_mo` (0.5148 -> 0.575), r* = 0.5 x printed 0.01 -> 0.1; Table 17 r* = 0.05 x
     printed 0.25 -> 0.025, r* = 0.25 x = 0.1 `theta_mi` (0.05780 -> 0.05575).
   - `KNOWN_INCONSISTENCIES` (kept as printed, with the SciPy verdict): Tables 2, 4 (eigenvalue rows), Table 11 r* = 0.1
     x = 0.01 `Phi_oi`, several Table 18 r* = 0.02 / 0.05 entries, and **new:** Table 12 r* = 0.25 x = 0.005 `theta_mo` (printed 0.144,
     exact 0.1466), r* = 0.25 x = 0.01 `Phi_io` (printed -0.9292, exact -0.0296), r* = 0.5 x = 0.025 `Nu_io`, r* = 0.02 x = 0.01 `Nu_io`.
   - Some minus signs in Tables 12 and 17 were not legible in the scan; the sign was taken from the physics.
   - A test makes sure no entry on the list actually agrees, and that every entry on a Phase 1 target carries a verdict.
3. **Table 18 / 17 at small r* (0.02, 0.05) differs from SciPy by up to ~23 %** at small x_bar (Lundberg says the high-mode
   constants were only extrapolated for small r*). These rows are not validation targets (r* = 0.1, 0.25, 0.5 are).
4. **Table mapping**: 1i = Table 11, 1o = Table 12, 4i = Table 17, 4o = Table 18 (`KIND_TO_TABLE`). Your notebook's
   "first kind with a temperature step at the inner wall" is Table 11.
5. Table 17 at x_bar = 1e-4 and r* = 0.1, 0.25: the printed `theta_ii`, `Nu_ii` differ from the exact series by 6-9 %
   (table accuracy at the smallest x_bar); they agree to 1 % from x_bar = 1e-3.

## Decisions made

- Dimensionless variables: rbar in [r*, 1], xbar = (z/D_h)/(Re Pr); Pe enters only through the axial coefficient.
- Weight function `w(rbar) = N rbar (1 - rbar^2 + B ln rbar)`, `N = 1/(2 M (1 - r*)^2)`, `int w = (1 + r*)/(8 (1 - r*))`.
- Reduced wall fluxes `Phi_i = -2 (1-r*) theta_r(r*)`, `Phi_o = +2 (1-r*) theta_r(1)` (positive = heat into the gas);
  Nusselt number `Nu_w = Phi_w / (theta_w - theta_m)`.
- Solver kinds: `"1i"`, `"1o"`, `"4i"`, `"4o"` in `LundbergAnalytical` and `LundbergSolver.for_kind`.
- All dolfinx version-specific calls live in `annular_cvd/dolfinx_compat.py`; developed on dolfinx 0.11 only.
- Package layout and phase conventions: see `README.md`.

## Open items / questions for you

- Phase 2 (Heaton, Reynolds & Kays 1964; Shah & Farnia 1974): choose the validation targets from those papers. Plan
  and tolerances to be agreed before coding, as in Phase 1.
- The two notebooks `Temperature evolution with FD velocity.ipynb` and `Velocity and temperature evolution in annulus.ipynb`
  (the second is the developing-flow one, relevant to Phase 2) were only skimmed. Reuse anything?
- Test on dolfinx 0.12 / WSL when you get there; add machines to `ENVIRONMENT.md` and record version differences there.
- Phase 2 preparation, not started: the Heaton and Shah & Farnia tables will need the same transcription-from-images
  treatment as Lundberg (Literature PDFs are present). Decide which figures/tables are the targets.

## Suggested commit

```bash
cd <project root>
git add -A .gitignore README.md STATUS.md ENVIRONMENT.md pyproject.toml annular_cvd docs tests examples tools
git commit -m "Phase 1: Lundberg thermal entry, 4 fundamental solutions, analytical + MOL + FEniCSx, axial conduction study"
```

`Literature/` PDFs and `Sources/` notebooks were already present and are not touched. The first commit also records
the move from the flat layout to the `annular_cvd/` package (git detects the renames).
