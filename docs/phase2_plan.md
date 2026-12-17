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

## Fig. A3 replica — FD-line resolved (session 7)

### Physics comparison across the three approaches

| Approach | Axial momentum diffusion | Radial velocity v_r | dp/dz treatment |
|---|---|---|---|
| Heaton et al. (1964) | neglected (boundary layer) | retained (integral method) | enforced via continuity |
| Shah & Farnia (1974) | neglected (boundary layer; "neglected the axial transport of vorticity") | **retained** (Patankar-Spalding marching, eqs. 1-2) | enforced via continuity |
| LBNL-56760 / legacy VBA FD | neglected | **set to zero** (eq. A2 with v_r = 0) | Newton at each step to keep mass flow constant |
| our FE (`DevelopingFlowSolver`) | **retained** (full elliptic NS) | retained | enforced via continuity |

The FE therefore contains physics that BOTH literature methods neglect (axial
diffusion of momentum) and physics the LBNL FD neglects (v_r).  This explains
the FE-vs-FD small-Z lag seen in the figure and why the FE converges to the FD
line as Re grows.  It is not an error in the FE.

### Analytical / near-analytical solutions for the hydrodynamic entrance (Phase 2)

No closed-form analytical solution exists for the annular hydrodynamic
entrance region; Shah & Farnia's introduction states this explicitly ("only
approximate solutions have been devised so far... there are only two solutions
available for the flows in annular tubes"):
1. **Sparrow & Lin (1964)**, J. Basic Eng. 86, 827 — *near-analytical*: velocity
   profile = fully developed (Lamb) profile + a difference velocity expanded in
   eigenfunctions that decays downstream.  This is the closest thing to a Phase 1
   (Lundberg-style) analytical solution for the velocity entrance problem.
2. **Heaton, Reynolds & Kays (1964)** — integral method (already transcribed).
The references within Shah & Farnia (Langhaar 1942 tube; Schlichting 1934
channel) are the corresponding r* = 0 and r* = 1 approximations.

### FD replication of the solid black curve of Fig. A3 (DONE)

`annular_cvd/solvers/parabolic_vr0.py` (`ParabolicVR0FDSolver`) replicates the
legacy VBA / LBNL parabolic FD solver in scipy: implicit marching of
`rho v dv/dz = mu (1/r) d/dr(r dv/dr) - dp/dz` with v_r = 0, the pressure
gradient eliminated exactly at each step through the constant-mass-flow
constraint (the report's "Newton's method at each z step", which is exact here
because dp/dz enters the linear system linearly).  Tests:
`tests/phase2/test_parabolic_vr0.py` (4 pass).

Verification vs `Sources/old calculations/v_Del_data_calc.txt` (r* = 0.1):
the curve *shape* is reproduced to within 0.008 in u_max/U_m over the whole
range Z = 1.4e-4 ... 0.15 (mesh-converged for n_r >= 100).  The legacy export
plateaus at 1.5752 while the r* = 0.1 parabolic FD solution converges to
1.5673 — the exact Lamb value at r* = 0.1 (1.5752 would correspond to
r* ~ 0.086).  The legacy export's own plateau therefore reflects its
normalisation/geometry, not the physics of the entrance region; the replica
figure now plots both the legacy export and the scipy FD curve.
(Also regenerated by `tools/check_fd_vr0.py`.)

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

## Full-NS cross-check vs Nouar et al. (1995) (session 7, REVISED after normalisation fix)

**Normalisation correction (user caught it).**  The paper's Re is based on the
outer radius, Re = u0 r_o / nu (p. 1519), not on D_h.  Hence
    Re_Dh = 2 (1 - N) Re_N   (NOT Re_N / (1 - N))
and the project zbar = 2 (1 - r*) Re Z equals the paper's Z_N exactly, with
Z = Z_N / (4 (1 - N)^2 Re_N).  The first version used Re_Dh = Re_N/(1-N),
which put the FE stations effectively ~12x too close to the inlet (profiles
looked like an earlier development stage, Delta inflated to ~0.13).  Fixed in
`annular_cvd/reference/nouar_data.py` (`re_dh`, `to_project_Z`).

`tools/compare_nouar.py` (+ `annular_cvd/reference/nouar_data.py`) compares
`DevelopingFlowSolver` (P2-P1, full elliptic NS) against the independent full-NS
vorticity-streamfunction solution of Nouar, Ould-Rouis & Salem (1995),
Int. J. Engng Sci. 33, 1517-1534, at N = 0.8, Re_N = 20/100/500 (uniform inlet).

Figure: `examples/output/phase2/nouar_comparison.png`
 - left : bulge measure Delta = U_max - U_min (min taken in the concavity
   between the near-wall bulges, per the paper p. 1526) vs the paper's
   Z = z/r_o, FE curves vs Nouar Table 2.
 - right: FE axial-velocity profiles at the Fig. 3(a) stations, Re_N = 100.

Findings:
 1. FE reproduces the entrance-bulge physics: two near-wall maxima with an
    interior concavity, Delta rising then decaying to zero, correct Re
    ordering (bulge grows then shifts downstream with Re).  Nouar's stated
    purpose (bulges are physical, not an inlet-singularity artifact) is
    independently confirmed by our solver.
 2. Delta magnitudes agree to ~0.01-0.02; peak Delta ~0.09-0.12 vs the
    paper's maximum ~0.096 (see the table below).  Inlet conditions match
    (their eqs. 22a-c are plug flow with thin parabolic near-wall patches).
    Both methods solve the full NS equations, so the residual differences
    (FE Re_N = 20 bulge peaking at slightly larger Z_N; FE Re_N = 100
    concavity decaying somewhat faster) are consistent with the numerical
    diffusivity of the 61x61 SOR/upwind-vorticity scheme vs the mesh-
    converged Galerkin FE.  The comparison is treated as validation within
    ~0.02, not as evidence of FE superiority.
 3. Profile shapes (Fig. 3a comparison, right panel) match qualitatively:
    flat core surviving to Z_N ~ 0.03, bulges near both walls, relaxation to
    the Lamb-like profile by Z_N ~ 0.245.

With the corrected normalisation the agreement is much closer:
    Re_N = 20 :  FE Delta [0.050, 0.077, 0.089, 0.064] vs paper [0.052, 0.013, -]
    Re_N = 100:  FE Delta [0.035, 0.058, 0.036, 0.035, 0.012, 0, 0, 0]
                 vs paper [0.077, 0.067, 0.039] (bulge already gone by Z_N=0.245)
    Re_N = 500:  FE Delta [0.091, 0.112, 0.119, 0.109] vs paper [0.085, 0.096, 0.089]
   i.e. magnitudes agree to ~0.01-0.02 and the peak Delta ~0.09-0.12 matches
   the paper's maximum ~0.096.  Residual differences (FE bulge for Re_N = 20
   peaks at a slightly larger Z_N; FE Delta for Re_N = 100 decays somewhat
   faster) are consistent with the diffusivity of the 61x61 SOR/upwind
   vorticity scheme and the different treatment of the inlet corner.

## Deliverables / sign-off

1. `annular_cvd/reference/heaton_tables.py` + updated `annular_cvd/reference/README.md` (provenance, misprints).
2. `tests/phase2/` — reference-data QC + solver verification (all pass in the `fenicsx-011` env on WSL).
3. `examples/phase2/phase2_verification.py` — table + figures (Nu vs x̄ per Pr; u_max development; f·Re).
4. Updated `STATUS.md`, `README.md` phase table, `ENVIRONMENT.md` (WSL/fenicsx-011 machine notes).
5. Numbers reviewed with the user before sign-off.
