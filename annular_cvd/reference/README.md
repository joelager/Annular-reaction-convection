# annular_cvd/reference/

Published reference values used to verify the solvers. One module per source paper; each module records its
provenance, the misprints found in the paper, and a self-consistency test lives in `tests/phaseN/`.

## `lundberg_tables.py`

Reference values from

> R. E. Lundberg, P. A. McCuen, W. C. Reynolds, "Heat transfer in annular passages. Hydrodynamically developed
> laminar flow with arbitrarily prescribed wall temperatures or heat fluxes",
> Int. J. Heat Mass Transfer 6, 495-529 (1963).  (`Literature/Lundberg 1963.pdf`)

| Table | Content | Fundamental solution | Analytical-solver key | r* transcribed |
|---|---|---|---|---|
| 2 | eigenvalues, first kind | | `"1i"`, `"1o"` | 0.02 ... 1.0 |
| 4 | eigenvalues, Dirichlet inner / Neumann outer | | `"4o"` | 0.02 ... 1.0 |
| 5 | eigenvalues, Neumann inner / Dirichlet outer | | `"4i"` | 0 ... 1.0 |
| 11 | `Phi_ii, Phi_oi, theta_mi, Nu_ii, Nu_oi` | 1st kind, temperature step at the **inner** wall | `"1i"` | 0.02 ... 1.0 |
| 12 | `Phi_oo, Phi_io, theta_mo, Nu_oo, Nu_io` | 1st kind, temperature step at the **outer** wall | `"1o"` | 0.02 ... 0.5 |
| 17 | `theta_ii, Phi_oi, theta_mi, Nu_ii, Nu_oi` | 4th kind, **inner** wall heated | `"4i"` | 0.02 ... 0.5 |
| 18 | `theta_oo, Phi_io, theta_mo, Nu_oo, Nu_io` | 4th kind, **outer** wall heated | `"4o"` | 0.02 ... 0.5 |

`KIND_TO_TABLE` and `RESULT_KEYS` map a kind to its table and a table column to the key of `evaluate()`;
`table_rows("T12", 0.25)` returns the rows as dicts. Not transcribed: Tables 1, 3, 6-10, 13-16, the r* = 1.0
blocks of Tables 12 and 17, and the eigen-constant columns of Tables 2-5.

### Provenance

- Transcribed by eye from page images (150-300 dpi renders made with `tools/render_pdf_pages.py`).
  The PDF text layer was not used for numbers: it is badly garbled.
- Printed dashes are stored as `None`. Printed "x_bar = infinity" rows use `float("inf")`.
  Paper notation "0.0_3 3921" (subscript 3) is stored as `3.921e-4`.
- In Tables 12 and 17 a few minus signs are not legible in the scan; the sign was taken from the physics
  (heat flows into the gas at the heated wall, out of the gas at the other wall).

### Quality control

1. `tests/phase1/test_reference_data.py` checks lambda vs lambda^2, the Nusselt definition (Lundberg eq. 47),
   the small-x heat balance (eq. 46), monotonicity and terminal values directly on the transcribed numbers, for
   all four tables.
2. `tests/phase1/test_analytical_all_kinds.py` compares the independent SciPy solution (`LundbergAnalytical`) with
   every printed column of Tables 11, 12, 17, 18 for r* = 0.1, 0.25, 0.5, and checks the exact heat balance of
   each kind.
3. Rows that contradict the paper's own relations are listed in `KNOWN_INCONSISTENCIES` (kept as printed, with the
   verdict of the SciPy solution in the note). Decisive typographical fixes are listed in `PAPER_MISPRINTS`
   (corrected value stored). A test makes sure a listed entry really disagrees and that every Phase 1 target entry
   carries a verdict.

## `nouar_data.py`

Reference data from

> C. Nouar, M. Ould-Rouis, A. Salem, "Laminar axial developing flow in annuli",
> Int. J. Engng Sci. 33, 1517-1534 (1995).  (`Literature/Nouar 1995 Hydrodynamic entrance length.pdf`)

| Item | Content |
|---|---|
| `TABLE2_DELTA` | bulge measure Delta x 100 at Z_N = 0.016/0.032/0.048, Re_N = 20/100/500 (dash -> nan) |
| `TABLE3_R` | radial position R of the U_max bulge, same stations |
| `FIG3A_Z`, `FIG3A_RE_N` | stations of the full-NS profiles in Fig. 3(a), Re_N = 100 |

Normalisation (paper p. 1519): R = r/r_o, Z_N = z/r_o, U = u/u0, Re_N = u0 r_o / nu.
Conversion to project conventions (D_h = 2 r_o (1-N), N = r_i/r_o = r*):
`Re_Dh = 2 (1 - N) Re_N` and the project zbar = 2 (1 - r*) Re Z equals the
paper's Z_N exactly.  Helpers: `re_dh(Re_N)`, `to_project_Z(Z_N, Re_N)`,
`to_paper_Z(Z, Re_Dh)`.  Used by `tools/compare_nouar.py` (Phase 2 full-NS
cross-check, see `docs/phase2_plan.md`).
