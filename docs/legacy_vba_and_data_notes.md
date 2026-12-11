# Legacy VBA solver and old-calculation data: notes for Phases 2-5

Written in session 3 after reading `Sources/Visual Basic sources/*.bas` and heading every file in
`Sources/old calculations/`. Items marked **(to confirm)** are inferred from the files and need your answer.

## 1. What the VBA solver is

A **marching (parabolic) finite-difference solver**, one radial grid of `n` points, stepped in x (the code calls x "time").
At each x step it solves three **decoupled** tridiagonal systems (Thomas algorithm, `Solver.bas`), in this order of
equations: T, v (axial velocity), w (SiH4 mass fraction). Matrices are built in `Construct.bas` (`T_matrix`, `v_matrix`,
`w_matrix`), with coefficients from `Equation.bas` (`T_Equation`), `v_equation.bas`, `w_equation.bas`.
Each equation has the generic form `f * dphi/dx = a * phi_rr + b * phi_r + c * phi + d`, with properties frozen at the
previous x step (lagged).

| Equation | f | a | b | Notes |
|---|---|---|---|---|
| T | rho(T,w) Cp(T) v / k(T) | 1 | 1/r | k is **outside** the radial derivative: `dk/dr * dT/dr` is dropped. |
| v | rho v | mu(T) | mu(T)/r | `dmu/dr` term dropped. Source `d = -dp/dz(x)`. **No `rho v_r dv/dr` term** (v_r = 0). |
| w (SiH4) | rho v | rho D(T) | rho D(T)/r | `d(rho D)/dr` dropped. Robin BC at the inner wall: `g_01 = k_s(T)/D(T)`. |

Observations that matter for the FEniCSx port:

1. **v_r = 0 and a prescribed pressure gradient.** `dp_dz(x) = initial + initial * x / 0.15` with `initial = -0.15`
   (a hand-tuned linear ramp, `amplitude` unused). There is no continuity or mass-flow constraint in the files I read, so the
   flow rate is whatever the chosen dp/dz gives. This is the "lag" the project prompt mentions for Phase 2, and it is why the
   `Hashimoto_fixed_del_p_*` and `LBNL_dpdz_14` files exist. **(to confirm)**
2. **Hoop and radial-velocity physics are absent**, so the VBA developing-flow result lags the true developing flow.
   Phase 2 with v_r != 0 should reproduce Heaton / Shah & Farnia and not the VBA curve; `v_Del_data_calc.txt` vs
   `v_Del_data_lit.txt` is the record of that mismatch.
3. **Wall BCs for T and v are Dirichlet and hard-wired** (`A(0,0) = -1`, `B(0) = -T_prev(0)`). Only the w equation and the
   `test_matrix` path use the Robin/flux form.
4. Truncated constants: `pi_value = 3.14159`, `alpha = 1.554e-4` (the 300 K H2 value, used only in the Lundberg-era
   notebook), flow = 3.3333e-5 m3/s (2 slpm) in `Equation.bas`.
5. `Global_declarations.bas` has the LBNL geometry: r_i = 1.5 mm, r_o = 12.5 mm, L = 0.15 m, T_inner = 273 + 750 = 1023 K,
   T_outer = 293 K. The project prompt says 730 C (1003.15 K) for the rod. The Hashimoto data files use 1123 K (850 C).
   **Decide which rod temperature is the Phase 4 baseline.**
6. `v_FD` (Lamb profile, `Equation.bas`) uses `r_mean^2 = (ro^2 - ri^2) / (2 ln(ro/ri))`; it is identical to the Phase 1 Lamb
   profile written dimensionally.

## 2. Property correlations (carry over to Phase 3 / 4 as UFL expressions)

| Quantity | Correlation (T in K, SI) | Source file |
|---|---|---|
| rho_H2 | 0.0813 (273 / T) kg/m3 | `H2.bas` |
| Cp_H2 | 1.4498e4 - 0.5894 T + 1.0771e-3 T^2 J/(kg K) (about 14.4 kJ/kg K at 300 K) | `H2.bas` |
| k_H2 | 0.182 (T/300)^0.76 W/(m K) | `H2.bas` |
| mu_H2 | 8.963e-6 (T/300)^0.67 Pa s | `H2.bas` |
| rho_SiH4 | 1.434 (273 / T) kg/m3 | `silane.bas` |
| D_SiH4-H2 | 2e-5 (T/300)^1.5 m2/s | `silane.bas` |
| k_s (surface rate) | 3.88e6 exp(-1.948e4 / T) m/s **(to confirm units)** | `silane.bas` |
| rho_mix | w rho_SiH4 + (1 - w) rho_H2 (mass-fraction mix of the *densities*, not the ideal-gas mixture) | `total.bas` |

`Diffusion_coeff.bas` is a duplicate of `H2.bas` (same `Attribute VB_Name = "H2"`), so it is not a separate D(T) file.
Note: the `rho_mix` formula is not the ideal-gas mixture density; for dilute SiH4 the difference is small. Decide in
Phase 4 whether to keep the VBA form (to reproduce the 2004 numbers) or use the ideal-gas form.

## 3. Data files in `Sources/old calculations/` and which phase can use them

Only the first lines were read. Column meanings are inferred. **All of these need your confirmation before they become
validation targets.**

| File | Content (inferred) | Likely use |
|---|---|---|
| `v_Del_data_lit.txt` (16 rows, 4 columns = two series of x-vs-value pairs, values rise from 1.047 to about 1.5) | literature curve of u_max/U_m (or similar) vs dimensionless axial distance | **Phase 2 target** (Heaton / Shah & Farnia) |
| `v_Del_data_calc.txt` (300 rows, x vs value) | the VBA result for the same quantity | Phase 2 baseline: the old v_r = 0 solver to beat |
| `Shumway_lit.txt` (10 rows, 5 columns, e.g. `1e-4 6.15e-3 0.057 41.4 1e-6`) | digitised Shumway & McEligot curves: x+ then three or four dependent quantities (Nu falls 41.4 -> 9.7) | **Phase 3 target** |
| `Shumway_calc.txt` (301 rows, 5 columns) | the VBA result for the same case | Phase 3 baseline |
| `Hashimoto_fixed_del_p_110999.txt` (3003 lines) | 3 header rows (r, v, T at x = 0: v = 0.203 m/s, wall 1123 K, bulk 293 K), then (v, T) row pairs for 1000 axial steps, first column = x | Phase 2/3/4 comparison for Hashimoto's reactor **(to confirm)** |
| `LBNL_dpdz_14.txt` (1804 lines) | same layout plus an extra fourth header row (`-14.4, 0.1386, ...`), 900 axial steps, r from 2 mm | LBNL-case VBA field data **(to confirm the extra row)** |
| `5/15/25slpm_dep_rate.txt` (401 rows, 2 columns: z in mm?, rate about 3 um/min?) | VBA deposition rate vs z | **Phase 4 target** (LBNL Fig. A9) |
| `5/15/25slpm_conc_profiles.txt` (200 rows, 5 columns: r in mm, then profile values) | VBA SiH4 concentration profiles at four z positions | Phase 4 comparison |
| `P_T_v_data_1104.txt` (2000 rows, 4 columns) | P, T, v vs something (x?) | **(unknown, please say)** |
| `diameter_data.txt` (20 rows, z in mm vs 0.12 ... 0.5, back to 0.14) | measured deposited-rod diameter or thickness profile | Phase 4/5 experimental comparison **(units to confirm)** |

## 4. Mapping to the roadmap

- **Phase 2:** `v_Del_data_lit.txt` is a ready-made digitised target; you still need the Heaton and Shah & Farnia
  tables/figures transcribed from images (as done for Lundberg). The VBA solver's v_r = 0 lag is the known defect.
- **Phase 3:** `Shumway_lit.txt` gives the digitised targets and `Shumway_calc.txt` the old result. Property correlations in section 2.
- **Phase 4:** geometry, rod/outer-wall temperatures, k_s, D(T) and the deposition/concentration/diameter data are all here.
- **Phase 5:** nothing in the VBA code (no buoyancy, no axial conduction, constant-T rod).

## 5. Decisions (from you, end of session 3) and what is still open

Decided:

1. **Units: all SI**, everywhere in code, data files and plots (the VBA code already is SI; the deposition rate and diameter
   data may be quoted in um/min or mm in the old files, so convert on load and record the conversion).
2. **H2 properties: use the VBA correlations in section 2 or better ones.** Plan: implement a `FluidProperties` class with the
   VBA correlations as the default, check them against a better reference (NIST/CoolProp-type values or Chapman-Enskog
   style fits for mu, k and the SiH4-H2 binary diffusivity) over 293-1123 K, and switch to the better fit wherever the
   difference matters. The mixture density should use the **ideal-gas mixture**, not the VBA density-weighted formula
   (this is my reading of "better ones"; say so if you want the VBA form to reproduce old numbers).
3. **Rod temperature history:** the Hashimoto replication was done first at **850 C (1123 K)**, then your own conditions at
   **730-750 C** (1003-1023 K). So:
   - Phase 4 baseline: **Hashimoto 850 C** for replication/validation, then your own case, with the rod temperature a
     parameter in the 730-750 C range (default 740 C or run both ends; to be agreed).
   - The LBNL report case (the prompt's 730 C, outer wall 20 C) is the same family as your own conditions.

Still open (you do not know the answers, so I will work them out from the files when needed and flag them):

- Column meanings of `P_T_v_data_1104.txt`, `diameter_data.txt`, `Shumway_lit.txt` columns 2-5, and the 4th header row of
  `LBNL_dpdz_14.txt`. Plan: infer from the data (e.g. check ranges against known physics) and ask only if a file becomes a
  validation target.
- Units of `k_s` (assumed m/s, so `k_s/D` in 1/m; this is consistent with the Robin condition in `w_equation.bas`).
- If the image that was too big was a figure from Heaton or Shah & Farnia, send one cropped figure per image.
