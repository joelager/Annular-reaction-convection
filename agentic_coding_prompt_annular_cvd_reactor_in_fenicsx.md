# Project Prompt: Axisymmetric Annular Flow & Silane CVD Reactor Modeling in FEniCSx

## 1. Project Overview & Goal
Build a modular, object-oriented **FEniCSx (DOLFINx v0.10+)** simulation suite to model laminar heat transfer, fluid dynamics, and silicon chemical vapor deposition (CVD) in a concentric annular reactor (based on **LBNL Report 56760**, Ager et al., 2004).

Rather than jumping straight to the full reactor, follow a strict **phased verification & validation (V&V) roadmap** mirroring Appendix 6 of LBNL Report 56760:
1. **Phase 1:** Translate the user's legacy FEniCS Lundberg script to FEniCSx, implement the exact Sturm-Liouville analytical solution in SciPy, and validate against **Lundberg, McCuen & Reynolds (1963)**.
2. **Phase 2:** Add axisymmetric Navier-Stokes for developing flow and validate against **Heaton, Reynolds & Hays (1964)** and **Shah & Farnia (1974)**.
3. **Phase 3:** Add low-Mach-number, temperature-dependent gas properties ($\rho, \mu, k, C_p$) and validate against **Shumway & McEligot (1971)**.
4. **Phase 4:** Model the **LBNL Report 56760 baseline reactor** ($H_2$ + $\text{SiH}_4$ surface deposition, isothermal rod, no buoyancy).
5. **Phase 5:** Extend beyond the 2004 model to include **buoyancy (mixed convection)**, **axial conduction / upstream preheating**, and **non-isothermal resistive rod heating + thermal radiation**.

> **Workspace Context:** Before writing new code, inspect the workspace for the user's existing legacy FEniCS Lundberg script and object-oriented Python class examples, and match their style and conventions.

---

## 2. Software Architecture & Design Requirements

### Object-Oriented Structure
Design the codebase around clean, composable Python classes so the user can easily run parameter sweeps (e.g., varying $r^*$, $Pe$, $Pr$, flow rate, $T_i$, or toggling physics flags):
- **Parameter Classes** (e.g., `AnnulusParameters`, `FluidProperties`, `ReactorParameters`): Store geometry ($r_i, r_o, L, r^* = r_i/r_o, D_h = 2(r_o - r_i)$), dimensionless groups ($Re, Pr, Pe$), boundary conditions, mesh grading parameters, and physics toggles (`include_axial_diffusion`, `variable_properties`, `include_buoyancy`, `include_radiation`).
- **Mesh Builder** (e.g., `AnnulusMeshBuilder`): Uses the **Gmsh Python API** in-memory (no stray `.geo`/`.msh` files unless requested) to generate a transfinite graded 2D $(r, z)$ mesh refined near the entrance ($z = 0$) and inner rod ($r = r_i$), with clean physical facet tags (`Inlet`, `Outlet`, `InnerWall`, `OuterWall`).
- **Solver Classes** (inheriting from or composing the parameter class, e.g., `LundbergSolver`, `DevelopingFlowSolver`, `VariablePropertyAnnulusSolver`, `CVDReactorSolver`): Encapsulate function spaces, UFL weak forms, PETSc solvers, continuation loops, and post-processing methods (bulk temperature $T_b(z)$, local $Nu(z)$, wall heat flux, friction factor $f \cdot Re$, $>400^\circ\text{C}$ volume fraction, and Si deposition rate).

### FEniCSx (DOLFINx v0.10+) Technical Guardrails
Follow these modern API rules strictly to avoid deprecation errors:
1. **Gmsh Import:** Use `import dolfinx.io.gmsh` (NOT `dolfinx.io.gmshio`). Always call `gmsh.model.geo.synchronize()` *before* `gmsh.model.addPhysicalGroup(...)`. Unpack `model_to_mesh` defensively (`mesh_data.mesh`, `mesh_data.cell_tags`, `mesh_data.facet_tags`).
2. **PETSc Solvers:** Explicitly `import dolfinx.fem.petsc`. Pass `petsc_options_prefix="..."` to every `LinearProblem` and `NonlinearProblem`. Pass raw UFL forms (not compiled `fem.form` objects) to `LinearProblem`.
3. **Mixed Elements:** Use `basix.ufl.element(...)` and `basix.ufl.mixed_element([...])` (NOT deprecated `ufl.FiniteElement` / `ufl.VectorElement`). When applying Dirichlet BCs to mixed subspaces, collapse the subspace (`V_sub, _ = W.sub(i).collapse()`) and pass `(W.sub(i), V_sub)` to `fem.locate_dofs_topological`.
4. **Axisymmetric Cylindrical Weak Forms:**
   - Coordinates: `x = ufl.SpatialCoordinate(domain)`, with `r = x[0]` and `z = x[1]`.
   - Because $r \in [r_i, r_o]$ with $r_i > 0$, there is **no $r = 0$ singularity**.
   - Multiply every volume integral (`ufl.dx`) and boundary integral (`ds`) by `r`.
   - Axisymmetric divergence: $\nabla \cdot \mathbf{u} = \frac{\partial u_r}{\partial r} + \frac{u_r}{r} + \frac{\partial u_z}{\partial z}$.
   - Include the circumferential (hoop) viscous stress term $2\mu \frac{u_r}{r} \frac{v_r}{r}$ in the momentum weak form.
5. **Post-Processing & Plotting:** Use `V.tabulate_dof_coordinates()` when mapping DOF arrays to Matplotlib `tripcolor`/`tricontourf` to guarantee DOF-to-coordinate alignment.

---

## 3. Phased Implementation & Validation Roadmap

### Phase 1: Lundberg, McCuen & Reynolds (1963) — Thermal Entry Length
**Physics:** Constant-property, hydrodynamically fully developed laminar flow (Lamb's annular velocity profile) with thermal development in an annulus.

1. **Translate Legacy FEniCS Code to FEniCSx:**
   - Port the user's existing legacy Lundberg script into `LundbergSolver`.
   - Implement Lamb's exact fully developed annular velocity profile:
     $$u(\bar{r}) = \frac{2 U_m}{M} \left[ 1 - \bar{r}^2 + B \ln(\bar{r}) \right], \quad B = \frac{r^{*2} - 1}{\ln(r^*)}, \quad M = 1 + r^{*2} - B$$
     where $\bar{r} = r / r_o$ and $r^* = r_i / r_o$.
   - Add a boolean toggle `include_axial_diffusion`:
     - When `False` (parabolic limit, matching Lundberg): use only radial diffusion `T.dx(0) * v.dx(0) * r * ufl.dx`.
     - When `True` (full 2D elliptic): use `ufl.inner(ufl.grad(T), ufl.grad(v)) * r * ufl.dx`, allowing the user to quantify axial conduction effects at low $Pe$.
2. **Implement the Analytical / Semi-Analytical Lundberg Solution (SciPy):**
   - Lundberg et al. (1963) subtract the fully developed temperature profile $\theta_{fd}(\bar{r})$ so the boundary conditions become homogeneous, then separate variables:
     $$\bar{\theta}(\bar{r}, \bar{x}) = \sum_{n=1}^{\infty} C_n R_n(\bar{r}) \exp\!\left(-\lambda_n^2 \bar{x}\right)$$
     where $\bar{x} = \frac{z / D_h}{Re \cdot Pr}$.
   - This yields a **Sturm-Liouville eigenvalue problem** on $\bar{r} \in [r^*, 1]$:
     $$\frac{d}{d\bar{r}}\left(\bar{r} \frac{d R_n}{d\bar{r}}\right) + \lambda_n^2 \, w(\bar{r}) R_n(\bar{r}) = 0$$
     with weight function $w(\bar{r}) \propto \bar{r} \, \bar{u}(\bar{r})$ and homogeneous Dirichlet/Neumann BCs corresponding to the 4 fundamental kinds.
   - Implement a `LundbergAnalytical` class using `scipy.linalg.eigh` (discretized via Chebyshev collocation or high-order finite differences in $\bar{r}$) to compute the eigenvalues $\lambda_n$, eigenfunctions $R_n(\bar{r})$, expansion coefficients $C_n$ (by $w$-weighted orthogonality), bulk temperature $\theta_m(\bar{x})$, and local Nusselt numbers $Nu(\bar{x})$.
   - For very small $\bar{x}$, optionally include Lundberg's Lévêque-type similarity asymptote ($\propto \bar{x}^{-1/3}$).
3. **Validation Targets:**
   - Reproduce **Fundamental Solution 1st kind, inner wall heated $I(T_w, T_e)$** at $r^* = 0.25$ (bulk temperature $\theta_m$ vs. $\bar{x}$, matching LBNL 56760 Fig. A2).
   - Reproduce **Fundamental Solution 4th kind, outer wall heated $O(q_w, T_e)$** (Table 18 of Lundberg et al., 1963, e.g., $r^* = 0.1, 0.25, 0.5$ for $\theta_{oo}^{(4)}, \theta_{mo}^{(4)}, Nu_{oo}^{(4)}, Nu_{io}^{(4)}$).
   - Produce a verification table and plot comparing: (a) Published Lundberg table values, (b) `LundbergAnalytical` (SciPy), (c) `LundbergSolver` (FEniCSx, parabolic), and (d) `LundbergSolver` (FEniCSx, with axial diffusion at low vs. high $Pe$).

---

### Phase 2: Heaton, Reynolds & Hays (1964) & Shah & Farnia (1974) — Developing Flow
**Physics:** Steady, axisymmetric, constant-property Navier-Stokes + Energy with a uniform (flat) inlet velocity profile.

1. **Hydrodynamic Solver (`DevelopingFlowSolver`):**
   - Solve steady axisymmetric Navier-Stokes monolithically using Taylor-Hood ($\mathbb{P}_2$-$\mathbb{P}_1$) elements and PETSc SNES (`snes_linesearch_type: bt`, direct LU/MUMPS).
   - BCs: Flat inlet $u_z = U_m, u_r = 0$ at $z = 0$; no-slip $\mathbf{u} = \mathbf{0}$ at $r = r_i, r_o$; natural zero-traction outflow at $z = L$.
   - **Validation Target:** Reproduce centerline/maximum velocity development ($u_{\max}/U_m$ vs. dimensionless axial distance $Z = z / (D_h Re)$) at $r^* = 0.1$ against **Heaton et al. (1964)** and **Shah & Farnia (1974)** (matching LBNL 56760 Fig. A3, and noting how keeping $v_r \neq 0$ fixes the lag seen in the 2004 $v_r = 0$ solver).
2. **Simultaneously Developing Thermal Field:**
   - Couple the energy equation (solved sequentially after $(\mathbf{u}, p)$ since properties are constant) for **Fundamental Solution 2nd kind $I(q_w, \text{ins})$**.
   - **Validation Target:** Reproduce $Nu_{ii}(\bar{x})$ for $r^* = 0.5$ at $Pr = 0.01, 0.7, 10.0$ against **Heaton et al. (1964)** Fig. 6.

---

### Phase 3: Shumway & McEligot (1971) — Variable-Property Heated Laminar Gas Flow
**Physics:** Steady, axisymmetric, low-Mach-number variable-density Navier-Stokes + Energy.

1. **Formulation (`VariablePropertyAnnulusSolver`):**
   - Monolithic 3-field mixed space $(\mathbf{u}, p, T)$ using $\mathbb{P}_2$-$\mathbb{P}_1$-$\mathbb{P}_2$ (or $\mathbb{P}_2$-$\mathbb{P}_1$-$\mathbb{P}_1$).
   - Express $\rho(T) = \frac{P_0 M}{R T}$, $\mu(T)$, $k(T)$, and $C_p(T)$ directly as UFL expressions (power-law for air as in Shumway & McEligot, or polynomial fits for $H_2$).
   - Use mass-conservative continuity: $\nabla \cdot (\rho(T) \mathbf{u}) = 0$.
   - **Continuation Strategy:** Wrap PETSc SNES in a continuation loop that ramps the heating parameter ($T_w/T_e$ or $Q^+$) from the isothermal state to the target heating rate in 4–6 steps so Newton stays inside its basin of attraction.
2. **Validation Targets:**
   - Reproduce **Shumway & McEligot (1971)** for air at $r^* = 0.25$ (e.g., Fundamental Solution 4, $Q_i^+ = 20, T_o^+ = 1$ and Fundamental Solution 2, $Q_i^+ = 20, Q_o^+ = 0$), comparing $Nu_i(x^+)/Nu_{i,cp}$ and $f \cdot Re$ against their published curves.

---

### Phase 4: LBNL Report 56760 Baseline Reactor (Isothermal Rod, No Buoyancy)
**Physics:** $H_2$ carrier gas + dilute $\text{SiH}_4$ pyrolysis in the LBNL annular reactor.

1. **Reactor Setup (`CVDReactorSolver`):**
   - Geometry: $r_i = 1.5\text{ mm}$, $r_o = 12.5\text{ mm}$ ($D_h = 22\text{ mm}$), heated length $L = 150\text{ mm}$ (configurable).
   - Operating conditions: $T_i = 730^\circ\text{C}$ ($1003.15\text{ K}$), $T_o = 20^\circ\text{C}$ ($293.15\text{ K}$), $P_0 \approx 1\text{ atm}$, $H_2$ flow rates of **5, 15, and 25 slpm**.
   - Temperature-dependent $H_2$ transport properties ($\rho, \mu, k, C_p$) and binary diffusion coefficient $D_A(T)$ for $\text{SiH}_4$ in $H_2$.
2. **Silane Transport & Surface Deposition:**
   - Because carrier gas properties are independent of $w_A$, solve the linear advection-diffusion equation for silane mass fraction $w_A$ *after* $(\mathbf{u}, p, T)$ converges:
     $$\nabla \cdot (\rho \mathbf{u} w_A) - \nabla \cdot (\rho D_A(T) \nabla w_A) = 0$$
   - BCs: $w_A = w_{A0}$ at inlet; Robin surface reaction BC $\rho D_A \frac{\partial w_A}{\partial r} = \rho k_s(T_i) w_A$ at $r = r_i$ (integrated via `ds(InnerWall)`); zero flux at $r = r_o$ and outlet.
3. **Post-Processing & Comparison to LBNL 56760:**
   - 2D temperature contours at 5, 15, and 25 slpm (compare to Fig. A5).
   - Fraction of reactor volume with $T > 400^\circ\text{C}$ (homogeneous nucleation / "snow" threshold, compare to Fig. A6).
   - Axial silicon deposition rate ($\mu\text{m/min}$) along the rod (compare to Fig. A9) and total pressure drop.

---

### Phase 5: Beyond the 2004 Model — Real Reactor Physics
Add modular toggles to `CVDReactorSolver` to capture the experimental phenomena observed in the LBNL reactor:

1. **5a. Buoyancy / Mixed Convection (`include_buoyancy=True`):**
   - Add the exact variable-density body force $-\rho(T) g \hat{\mathbf{z}}$ to the axial momentum equation (no Boussinesq approximation).
   - Ramp gravity $0 \to g$ in a continuation step *after* the temperature ramp converges.
   - **Outlet Backflow Protection:** At 5 slpm ($Ri \approx 4.5$), buoyancy can cause downward recirculation near the cold outer wall. Support adding a short adiabatic exit section above $z = L$ and/or a directional backflow-damping boundary term on `ds(Outlet)` so the solver remains stable.
   - Quantify how buoyancy skews velocity toward the hot rod and alters the $>400^\circ\text{C}$ volume and deposition profile.
2. **5b. Unheated Entry Section (`L_entry > 0`):**
   - Optionally prepend an unheated annular inlet section ($z \in [-L_{\text{entry}}, 0]$) to capture upstream axial heat conduction into the cold $H_2$ feed at low $Pe$.
3. **5c. Non-Isothermal Resistively Heated Rod (`rod_bc="conjugate"` or `"flux_radiation"`):**
   - Replace the fixed $T_i = 730^\circ\text{C}$ BC with a specified Joule heating power per unit length + surface-to-surface thermal radiation $\epsilon \sigma (T_i^4 - T_o^4)$ to the cold outer wall (and optionally a coupled 1D/2D axial rod conduction model with water-cooled ends).
   - Observe the resulting axial rod temperature rise toward the top of the reactor and evaluate how it compensates for downstream silane depletion to flatten the Si deposition profile.

---

## 4. Workflow & Deliverable Expectations
- **Work one phase at a time.** Do not start Phase $N+1$ until Phase $N$ passes automated numerical verification tests (e.g., `pytest` checks against published table values within agreed tolerances) and generates clear Matplotlib comparison plots.
- Keep each phase in a clean, well-documented Python module (e.g., `parameters.py`, `mesh_builder.py`, `lundberg_analytical.py`, `solvers/lundberg.py`, `solvers/developing_flow.py`, `solvers/variable_property.py`, `solvers/cvd_reactor.py`) with runnable example scripts in `examples/`.