# Project Status / Handoff

Last updated at the end of Phase 1 (session 2). Read this first when resuming; project layout and conventions are in
[`README.md`](README.md), machine/interpreter notes in [`ENVIRONMENT.md`](ENVIRONMENT.md).

## TL;DR

- **Fig. A3 of LBNL-56760: PARTIALLY replicated (session 6, OPEN).** `tools/replicate_fig_a3.py`
  computes u_max/U_m vs Z (r* = 0.1, flat inlet, full elliptic NS at Re = 100/400/1000) and
  overlays Heaton (1964), Shah & Farnia (1971) and the report's v_r = 0 FD line, read from the
  VBA-era exports `Sources/old calculations/v_Del_data_{lit,calc}.txt`;
  `examples/output/phase2/fig_a3_replica.png`. Settled: literature points plot correctly and for
  Z in 1e-2..1e-1 the FE converges to the Lamb value 1.5673 (good agreement); the FE lag at small
  Z is the boundary-layer approximation of the references vs full NS (gap shrinks with Re).
  **OPEN: the FD line from `v_Del_data_calc.txt` does not match the FD line printed in Fig. A3
  (provenance/normalisation to be checked); revisit next session.** Details in
  `docs/phase2_plan.md`.
- **Phase 2 is SIGNED OFF by you.** 357 tests pass (about 30 s). Developing flow
  (axisymmetric Navier-Stokes) + simultaneously developing temperature validated against Heaton, Reynolds & Kays (1964)
  Table 2 (Nu_ii, r* = 0.5, Pr = 0.01/0.7/10) and Shah & Farnia (1974) fully developed friction; see "Phase 2" below.
  Heaton Figs. 2 and 4 also reproduced with FEniCSx overlays; see "Figures produced (Phase 2)".
- **Phase 1 is complete and SIGNED OFF by you** (end of session 2).
- All four of Lundberg's fundamental solutions (1st kind inner/outer temperature step, 4th kind inner/outer flux) are
  implemented three independent ways (analytical eigenfunction series, method of lines, FEniCSx) and the analytical
  solution is checked against every printed value of Tables 11, 12, 17 and 18 for r* = 0.1, 0.25, 0.5.
- Axial conduction is implemented in the FEM solver and studied for your reactor (Pe = 13.66), see below.
- **Phase 3 is in progress** (session 5). Done: Shumway & McEligot TABLE I transcribed and its internal
  normalisation cracked (Nu_i = Phi_i/(1 - theta_m), theta = (T - Te)/(Twi - Te), see
  `annular_cvd/reference/shumway_data.py`); property correlations module `annular_cvd/properties.py`
  (air power laws + legacy VBA H2/SiH4 + frozen `ConstantProperties`, unit-tested); monolithic 3-field
  (u, p, T) P2-P1-P2 SNES solver `annular_cvd/solvers/variable_property.py` with continuation in T_wall
  and a Lamb-inlet option; verification ladder in `tests/phase3/` (17 tests pass).
- Phase 3 finding so far: TABLE I is a CONSTANT-PROPERTY solution — the cp run must freeze the air
  properties at 300 K while the wall is HEATED (T_w/T_e = 1.5). Setting T_wall = T_e (the first attempt)
  gives no driving temperature difference, so Nu is a 0/0 ratio and garbage. TABLE I's heat-transfer
  blocks also require the Lamb (fully developed) inlet profile, not uniform. Remaining: rerun
  `examples/phase3/phase3_verification.py` with the corrected cp recipe (edited, outputs stale), fine-mesh
  check at 60x300 (80x400 was SIGKILLed for memory), then agree cp-vs-TABLE-I tolerances.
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
$PY examples/phase2/phase2_verification.py       # Phase 2: Nu_ii vs Heaton + u_max development (a few minutes)
$PY examples/phase3/phase3_verification.py       # Phase 3: TABLE I cp validation + heated run (10-20 min)
```

Outputs go to `examples/output/phase1/` and `examples/phase2/output/phase2/` (git-ignored; regenerate with the
commands above).

## Results

### Phase 3 (variable properties, Shumway & McEligot 1971) — in progress

- TABLE I, Solution 1,I transcribed from the page image (`output_pages/shumway/p07.png`) into
  `annular_cvd/reference/shumway_data.py` with self-consistency tests. Printed columns for the 1,I block:
  x+, Phi_i, -Phi_o, theta_m, Nu_i, Nu_o, with the identity **Nu_i = Phi_i/(1 - theta_m)** verified to
  < 0.5 % on every row (this is what fixed the column mapping). Known misprints: x+ rows 0.0025/0.005 in
  the 1,I block should read 0.00025/0.0005 (otherwise Nu is non-monotone).
- TABLE I's heat-transfer blocks assume a **hydrodynamically fully developed (Lamb) inlet profile** —
  with a uniform inlet the entrance Nu_i came out ~4x too high. The solver takes `inlet_profile="lamb"`.
- **Constant-property recipe (session 5):** a constant-property solution is independent of the wall
  excess, so the cp run freezes air properties at 300 K (`properties.ConstantProperties`) with
  T_w/T_e = 1.5. The first attempt used T_wall = T_e: no driving difference, Nu was a 0/0 ratio and the
  "errors" vs TABLE I (up to 600 %, non-monotone, mesh-noisy) were meaningless. The corrected comparison
  had not been rerun at the end of the session — the example is edited but its outputs are stale.
- Solver: monolithic 3-field (u, p, T) P2-P1-P2, SNES + continuation in T_wall (4 steps), first axial
  cell 1e-4 (nondimensional), graded radial mesh. Wall flux by one-sided difference inside the first
  radial cell; Nu_i = q"_i D_h/(k(T_m)(T_wi - T_m)) — same post-processing for both runs so run-to-run
  comparisons are normalisation-free.
- Tests: `tests/phase3/` — 17 (reference data 6, properties 6, solver verification ladder 5). Known
  open item: the H2 alpha test allows rel 0.15 because the VBA hard-wires alpha = 1.554e-4 while its own
  correlations give 1.706e-4.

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

## Phase 2 (developing flow + simultaneously developing temperature)

New module [`annular_cvd/solvers/developing_flow.py`](annular_cvd/solvers/developing_flow.py):
`DevelopingFlowSolver(r_star, Re, Pr, ...)`. Two stages on the same structured Gmsh annulus mesh:

1. **Flow:** steady axisymmetric incompressible Navier-Stokes, P2-P1 Taylor-Hood, SNES Newton (bt line search, LU),
   plug-flow inlet, no-slip both walls, p = 0 gauge on the outlet. Variables u/U_m, p mu U_m/r_o in (rbar, zbar =
   2(1-r*) Re Z).
2. **Thermal:** Lundberg energy equation on the computed velocity (axial weight r u_z RePr/(2(1-r*))),
   second-kind flux Phi = 1 at the heated wall (`kind="2i"`/`"2o"`), theta = k(T - T_in)/(q D_h), linear LU solve.

`evaluate(xbar)` returns theta_m, theta_w, Phi, Nu; `evaluate_flow(Z)` returns u_max, wall shear and
fRe = 4(1-r*)(|du_o| + r* du_i)/(1+r*) from the momentum balance.

### Validation vs Heaton, Reynolds & Kays Table 2 (Nu_ii, r* = 0.5, Re = 100)

Final results with the FULL energy equation (radial convection term RePr r u_r dtheta/dr included — essential; the
first implementation omitted it and ran up to 20 % high at small xbar):

| Pr | rel err at xbar = 0.0025 | 0.005 | 0.01 | 0.025 | 0.05 | 0.1 |
|---|---|---|---|---|---|---|
| 10 | -2.0 % | -1.5 % | -0.7 % | -0.5 % | -0.2 % | +0.3 % |
| 0.7 | +10.3 % | +4.9 % | +2.1 % | -1.2 % | -0.6 % | +1.1 % |
| 0.01 | (no Heaton row) | — | +15.8 % | +12.8 % | +5.0 % | +0.2 % |

- Resolution checks: 2.5x axial refinement (n_x 320 -> 800, first cell 1e-5) changes nothing at Pr = 0.01 and
  < 0.7 % at Pr = 0.7 down to xbar = 1e-3; radial refinement n_r 64 -> 128 changes Nu < 0.1 % — the small-xbar
  deviations are Heaton's integral-method error (their own text: the approximate profile "only partially satisfies
  the boundary conditions"), not our discretisation. The FE value is correctly bracketed at small xbar:
  thermal-entry (Lundberg 4i) 16.4 < Heaton 19.2 < FE 23.2 at xbar = 1e-3, Pr = 0.7.
- Global energy balance as a convergence diagnostic (`tools/check_theta_m_conv.py`, `tools/check_flux_balance.py`):
  the exact integral balance theta_m = 4 r* Phi xbar/(1+r*) (eq. 39, Phi = 1) holds to 1 % on a very fine axial mesh
  (n_x = 3200, first cell 5e-6) at ALL xbar down to 1e-3, while Nu stays at 23.3 (+21 % vs Heaton 19.22). The
  64x320 validation mesh shows transient balance errors at xbar <= 0.005 (theta_m/exact up to 1.15) which shrink
  with n_x but leave Nu nearly unchanged — Nu is dominated by theta_w, not the small theta_m residual.
- Heaton's own slope index betrays their small-xbar rows (`tools/check_asymptotics.py`): for uniform flux
  Nu ~ xbar^(-1/2) as xbar -> 0 (wall excess ~ sqrt(xbar) dominates bulk excess ~ xbar). Heaton's Pr = 0.7 row only
  reaches p = -0.445 at xbar = 1e-4 and -0.39 at 1e-3, i.e. their table falls below the required asymptote —
  consistent with the integral method under-predicting Nu at small xbar. (FE slope check vs Heaton, Pr 0.7/10 on
  64x3200: `tools/check_slopes.py`, run in background; to be confirmed.)
- Heaton Fig. 8 (p. 779) experimental air data (r* = 0.500 squares) hugs their analysis line from xbar ~ 5e-4 up,
  and the experiments carry +/-6-9 % experimental uncertainty (Re 1000-5500) — the experiments do not resolve the
  small-xbar discrepancy either way.
- Working tolerance: **<= 2 % for xbar >= 0.005 at Pr = 10**, **xbar >= 0.01 at Pr = 0.7**, and xbar >= 0.1 at
  Pr = 0.01; <= 5 % extends to xbar = 0.005 (Pr 0.7) and 0.05 (Pr 0.01).
- Transcription re-verified against the page image (p. 776, `output_pages/heaton_p14.png`): all Pr = 0.7 values
  match, and Nu = 1/(theta_ii - theta_mi) holds row by row.
- Fully developed limits reproduced: Nu_ii = 6.19 vs 6.18, u_max -> 1.50 (Lamb, r* = 0.5), fRe = 23.81 via the shear
  momentum balance. Wall shears are NOT individually equal; only the combination matches fRe.
- theta_m matches the exact balance theta_m = 4 r* xbar/(1+r*) (eq. 39) to 3e-3.
- Do not evaluate Nu within ~the last 20 % of the domain (outlet pollution): xbar_max = 1.5x the largest xbar needed.

### Figures produced (Phase 2)

- `examples/output/phase2/heaton_fig2_right.png` ([`tools/heaton_fig2_right.py`](tools/heaton_fig2_right.py)):
  Heaton Fig. 2 RH panel (r* = 0.25 velocity development, eq. (8)/(10) analytic lines) with a FEniCSx NS-solve
  overlay at Re = 1000 (48x300 graded quads, ~27 s solve). FE circles are placed per curve by an L2 best fit
  over log-spaced zbar (each colour = one gamma_o); at Re = 1000 axial diffusion is O(1/Re) so FE shapes track
  the boundary-layer solution closely. The "dip" seen in an early version was NOT physical — FE profiles are
  strictly monotone past the peak (max increase <= 1e-4 over 101 radial points, 5 stations); it was a
  station-mapping artefact. The residual shape difference (FE slightly fuller in the core) is the
  elliptic-vs-parabolized (full NS vs Heaton's boundary-layer eq. 8) physics difference, not mesh error.
- `examples/output/phase2/heaton_fig4.png` ([`tools/heaton_fig4.py`](tools/heaton_fig4.py)): two-panel
  reproduction of Heaton Fig. 4 (r* = 0.5 and 0.02, developing temperature profiles, phi axes inverted per the
  original). Key derivations: phi = 2(1-r*)(theta - theta_w) (from Heaton eq. 27, verified against the
  developed limits phi_out = -0.204 / -0.065 and Nu = 6.19); curves are labelled by eta_0, and since Heaton's
  xbar(eta_0) is only in his unavailable reference [9], each curve's station is placed by matching the
  outer-wall plateau phi read off the published figure (bisection on xbar). Details box per panel:
  "FE solve: 48x240 cells, Re = 100, Pr = 0.7".
- `examples/output/phase2/typical_mesh.png` ([`tools/plot_mesh.py`](tools/plot_mesh.py)): wireframe of a
  typical graded 24x60 annulus quad mesh (r* = 0.25) with wall/inlet annotations.
- Phase 1 A2 figure (`examples/phase1/output/phase1/fig_A2.png`, [`examples/phase1/phase1_verification.py`](examples/phase1/phase1_verification.py)
  `fig_A2()`): now carries a solver-details box with real timings (upper left): MOL N = 300 cosine grid 0.25 s,
  FEniCSx 24x96 P2 quad 0.11 s; legend moved to lower right.
- Diagnostic retained: [`tools/diag_fig4.py`](tools/diag_fig4.py) (r* = 0.5 solver sanity checks used while
  building Fig. 4).

### Tests (15 new, all pass; suite total 357)

`tests/phase2/test_heaton_reference_data.py` (9): transcription self-consistency of Heaton Table 2.
`tests/phase2/test_developing_flow.py` (6): fd u_max vs Lamb, fd friction, fd Nu_ii = 6.18, theta_m eq. 39,
fd Nu_oo = 5.04, heat balance.

### dolfinx 0.11 gotchas recorded during implementation

- `ufl.VectorElement` is gone: use `basix.ufl.element(..., shape=(2,))` + `basix.ufl.mixed_element`.
- Pressure gauge on a subspace: `fem.locate_dofs_topological((Vp, Vp_c), fdim, facets)` with the collapsed space and
  fdim; `locate_dofs_geometrical` raises on subspaces.
- SNES via `fem.petsc.NonlinearProblem(F, w, bcs=bcs, petsc_options={...})`; `snes_type newtonls`,
  `snes_linesearch_type bt`, `ksp_type preonly`, `pc_type lu`.
- `progression_ratio` in `mesh_builder.py` had an overflow for large cell counts; rewritten in log space (brentq);
  geometric sums now verified exact.
- MUMPS `-mat_mumps_icntl_14` warning with `pc_type lu` is harmless.

## Decisions made

- Dimensionless variables: rbar in [r*, 1], xbar = (z/D_h)/(Re Pr); Pe enters only through the axial coefficient.
- Weight function `w(rbar) = N rbar (1 - rbar^2 + B ln rbar)`, `N = 1/(2 M (1 - r*)^2)`, `int w = (1 + r*)/(8 (1 - r*))`.
- Reduced wall fluxes `Phi_i = -2 (1-r*) theta_r(r*)`, `Phi_o = +2 (1-r*) theta_r(1)` (positive = heat into the gas);
  Nusselt number `Nu_w = Phi_w / (theta_w - theta_m)`.
- Solver kinds: `"1i"`, `"1o"`, `"4i"`, `"4o"` in `LundbergAnalytical` and `LundbergSolver.for_kind`.
- All dolfinx version-specific calls live in `annular_cvd/dolfinx_compat.py`; developed on dolfinx 0.11 only.
- Package layout and phase conventions: see `README.md`.

## Open items / questions for you

- Phase 2 sign-off: check the corrected Nu_ii table above (the radial-convection bug is fixed) and
  `examples/phase2/output/phase2/nu_ii_r05.png`; confirm the tolerances (<= 2 % for xbar >= 0.01 at Pr 0.7 and
  xbar >= 0.005 at Pr 10; <= 5 % for xbar >= 0.05 at Pr 0.01; the Pr 0.01 small-xbar rows deviate because of
  Heaton's integral method, verified mesh-converged).
- Shah & Farnia: only the fully developed friction check is done; their developing fRe(x) table/figure is not yet a
  target (add if wanted).
- Phase 3 (in progress): rerun `examples/phase3/phase3_verification.py` with the corrected constant-property
  recipe (frozen air properties + heated wall); fine mesh 60x300 (80x400 was killed for memory). If the cp curve
  misses TABLE I beyond ~5-10 % in the entrance, check the wall-gradient probe (one-sided difference; consider a
  DG0 gradient projection) and the k-temperature in the Nu normalisation. Then agree tolerances and sign off.
- The two notebooks `Temperature evolution with FD velocity.ipynb` and `Velocity and temperature evolution in annulus.ipynb`
  (the second is the developing-flow one, relevant to Phase 2) were only skimmed. Reuse anything?
- Test on dolfinx 0.12 / WSL when you get there; add machines to `ENVIRONMENT.md` and record version differences there.
- Phase 2 preparation, not started: the Heaton and Shah & Farnia tables will need the same transcription-from-images
  treatment as Lundberg (Literature PDFs are present). Decide which figures/tables are the targets.

## Suggested commit

```bash
cd <project root>
git add -A .gitignore README.md STATUS.md ENVIRONMENT.md pyproject.toml annular_cvd docs tests examples tools
git commit -m "Phase 2: developing flow + thermal entry, Heaton Table 2 validation"
```

Phase 3 work so far (uncommitted at session end):

```bash
git add annular_cvd/reference/shumway_data.py annular_cvd/properties.py \
        annular_cvd/solvers/variable_property.py tests/phase3 examples/phase3 \
        docs/phase3_plan.md README.md STATUS.md
git commit -m "Phase 3 (in progress): Shumway TABLE I data, properties, variable-property solver; cp-recipe fix"
```

`Literature/` PDFs and `Sources/` notebooks were already present and are not touched. The first commit also records
the move from the flat layout to the `annular_cvd/` package (git detects the renames).
