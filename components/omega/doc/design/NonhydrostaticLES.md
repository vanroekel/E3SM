(omega-design-nonhydrostatic-les)=
# Nonhydrostatic Large-Eddy Simulation

**Table of Contents**
1. [Overview](#1-overview)
2. [Requirements](#2-requirements)
3. [Algorithmic Formulation](#3-algorithmic-formulation)
4. [Design](#4-design)
5. [Verification and Testing](#5-verification-and-testing)
6. [Open Questions](#6-open-questions)
7. [References](#7-references)

## 1 Overview

This document plans the minimum set of changes needed to run Omega as an
ocean large-eddy simulation (LES) model: grid spacing of roughly 0.5 to 5 m,
nearly isotropic cells, planar doubly periodic domains, and resolved
boundary-layer turbulence driven by surface stress and buoyancy fluxes. It is a
plan, not an implementation.

Three capabilities are missing:

1. a prognostic vertical velocity $w$ with its own momentum equation;
2. a nonhydrostatic pressure $p_{nh}$ from a 3D elliptic solve that keeps the
   velocity consistent with continuity;
3. a flow-dependent 3D subgrid-scale (SGS) closure, here Smagorinsky–Lilly.

A new time stepper ties these together, and the elliptic solve needs a linear
solver, which Omega does not have.

Decisions taken in this plan:

- **Keep the non-Boussinesq pseudo-height formulation.** There is no Boussinesq
  code path. The nonhydrostatic constraint is posed on Omega's own mass
  equation (Section 3.2), which yields the same symmetric Poisson operator as a
  Boussinesq model.
- **Pressure correction follows Armfield & Street (1999)**: an incremental
  pressure-correction projection, second order in time, one elliptic solve per
  step, as in the nonhydrostatic MPAS-Ocean of Calandrini et al. (2025).
- **Phase 1 uses a rigid lid with fixed layer masses**, a linear equation of
  state and a flat bottom. Thermal expansion of the flow, the free surface and
  topography come later (Section 4.3).
- **The elliptic solve goes behind an Omega interface.** The first backend is
  an in-house matrix-free conjugate-gradient solver with no new dependency.
  Algebraic multigrid comes from hypre, built from a git submodule by Omega's
  own CMake, once problem sizes need it (Section 3.6). Nonhydrostatic runs need
  not be bit-for-bit across MPI layouts.
- **Momentum advection stays centered and tracers move to WENO5** (Section
  3.8). Explicit-SGS LES needs non-dissipative momentum advection, and
  flux-corrected transport does not suit the AB2 stepper.

The governing equations are those of the
{ref}`Omega V1 governing equations <omega-design-governing-eqns-omega1>`, with
the hydrostatic approximation removed as described below. Hydrostatic Omega is
unchanged when the new capability is off.

## 2 Requirements

### 2.1 Requirement: Prognostic vertical velocity

Omega shall carry the vertical velocity $w$ at layer interfaces as a prognostic
variable with a vertical momentum equation containing advection, the vertical
nonhydrostatic pressure gradient and SGS stress. It shall be part of the state,
halo exchanges, output and restart.

Nonhydrostatic dynamics, convective plumes and the vertical component of
turbulence cannot be represented with a diagnosed $w$.

### 2.2 Requirement: Discrete continuity holds every step

After each step the velocity shall satisfy the discrete mass equation in every
cell to solver tolerance, and the vertical transport used for tracers shall
satisfy it to round-off.

This is what makes the pressure nonhydrostatic, and it keeps a uniform tracer
uniform and tracer content conserved.

### 2.3 Requirement: Second-order time accuracy

Velocity and nonhydrostatic pressure shall converge at second order in the
time step.

First-order projection errors in pressure are a known failure of simple
fractional-step methods (Armfield & Street 1999).

### 2.4 Requirement: Flow-dependent 3D SGS closure

Omega shall provide a Smagorinsky–Lilly closure with a stratification
correction, applied to horizontal momentum, vertical velocity and tracers in
all three directions. In LES configurations it replaces KPP, Richardson-number
mixing, convective adjustment and constant-coefficient horizontal viscosity.

Hydrostatic-model parameterizations assume unresolved turbulence and would
double count resolved motions.

### 2.5 Requirement: No change to hydrostatic Omega

With the nonhydrostatic option off, existing configurations shall be
bit-for-bit unchanged, and no part of the hydrostatic code shall gain a
Boussinesq alternative.

### 2.6 Requirement: Performance-portable elliptic solve without installed libraries

The elliptic solve shall run on CPUs and GPUs (CUDA, HIP and SYCL machines)
behind an interface that allows the backend to change without touching the
time stepper. It shall not depend on solver libraries installed on the
machine. Results need not be bit-for-bit across MPI layouts.

Getting an installed PETSc to propagate through the build was a serious
obstacle in the MPAS-Ocean nonhydrostatic work.

### 2.7 Requirement: Idealized LES configurations

Phase 1 shall support planar doubly periodic meshes, a flat bottom, an f-plane,
the linear equation of state, surface momentum and heat and salt fluxes, and
zero surface mass flux.

These are the standard ocean LES configurations used for verification.

### 2.8 Requirement: Advection suited to LES

Momentum advection shall be non-dissipative, so that the SGS closure controls
the dissipation of resolved kinetic energy. Tracer advection shall be high
order and free of significant over- and undershoots without flux-corrected
transport.

### 2.9 Desired: Later extensions

The design should not preclude:

- a free surface and surface mass fluxes;
- thermal expansion of the flow (the source term of Section 3.5) and TEOS-10;
- topography and sloping layers;
- the non-traditional Coriolis terms;
- Stokes drift forcing for Langmuir turbulence;
- an anisotropic minimum-dissipation (AMD) closure;
- WENO momentum advection for an implicit-LES mode;
- a depth-dependent sponge layer.

## 3 Algorithmic Formulation

### 3.1 Pressure split and vertical momentum

Total pressure is split into Omega's hydrostatic pressure and a nonhydrostatic
part,

$$
p = p_h + p_{nh}, \qquad p_h = p^{surf} + g \rho_0 \sum \tilde{h},
$$ (nh-pressure-split)

where $p_h$ is computed exactly as now in `VertCoord`. Pseudo-height surfaces
remain surfaces of constant hydrostatic pressure, so $\tilde{h}$ is a mass
coordinate in the sense of Laprise (1992).

Because $\alpha\, \partial p_h / \partial z = -g$ by construction, gravity and
the hydrostatic pressure cancel exactly in the vertical momentum equation, and
buoyancy acts only through the existing horizontal pressure gradient and the
constraint. Using $\partial/\partial z = (\rho/\rho_0)\,\partial/\partial
\tilde{z}$,

$$
\frac{D w}{D t} = -\alpha \frac{\partial p_{nh}}{\partial z} + F_w
               = -\frac{1}{\rho_0} \frac{\partial p_{nh}}{\partial \tilde{z}} + F_w ,
$$ (nh-w-momentum)

where $F_w$ is the SGS stress divergence. The vertical nonhydrostatic pressure
gradient is therefore exact on Omega's pseudo-height grid.

The horizontal momentum equation gains $-\alpha \nabla_z p_{nh}$. In Phase 1
layers are flat to within steric variations of the interface heights (slopes
of order $10^{-4}$), so this is taken along layers and the metric term
$\alpha\, \partial_z p_{nh}\, \nabla z$ is neglected.

### 3.2 Continuity constraint

The constraint is Omega's layer mass equation with each layer's mass held
fixed,

$$
\frac{1}{A_i} \sum_{e \in EC(i)} n_{e,i}\, l_e\, [\tilde{h}_{i,k}]_e\, u_{e,k}
+ \tilde{w}_{i,k} - \tilde{w}_{i,k+1} = 0 ,
\qquad \tilde{w} = \frac{\rho}{\rho_0} w ,
$$ (nh-constraint)

with $\tilde{w} = 0$ at the lid and the bottom. The first term is the existing
pseudo-thickness flux divergence, and $\tilde{w}$ is the pseudo-velocity that
`VertAdv` already diagnoses.

Physically this is a lid that holds column mass fixed, and the constraint is
continuity in hydrostatic-pressure coordinates with $\omega \approx -\rho g w$.
Compared with exact mass conservation it neglects thermal expansion of the flow
(Section 3.5) and horizontal advection of hydrostatic pressure in $\omega$.
Both are of order $10^{-5}$ or less of the resolved divergence in LES regimes.
Interface heights are still diagnosed from $z = \sum \rho_0 \alpha \tilde{h}$,
so heating still raises the diagnosed surface. The prognostic $w$ simply does
not see that motion until the source of Section 3.5 is added.

Because layer masses are fixed, $\tilde{h}$ is constant in time in Phase 1.
With horizontally uniform layer masses, as in Phase 1 configurations, the
hydrostatic pressure is uniform on each layer and there is no barotropic
gravity wave to subcycle. The depth-independent part of $p_{nh}$ plays the
role of the lid pressure.

### 3.3 Incremental pressure correction (Armfield & Street)

Each step has a predictor, an elliptic solve and a correction. Let $F$ be all
explicit tendencies except the nonhydrostatic pressure: advection, Coriolis,
the hydrostatic pressure gradient, SGS terms and forcing. Explicit terms use
second-order Adams–Bashforth (AB2), as in Armfield & Street.

Predictor, using the old nonhydrostatic pressure:

$$
u^*_e &= u^n_e + \Delta t \left[ \tfrac{3}{2} F_u^n - \tfrac{1}{2} F_u^{n-1}
       - \frac{1}{\rho_0} \nabla_e p_{nh}^n \right] \\
w^*   &= w^n + \Delta t \left[ \tfrac{3}{2} F_w^n - \tfrac{1}{2} F_w^{n-1}
       - \frac{1}{\rho_0} \partial_{\tilde{z}} p_{nh}^n \right]
$$ (nh-predictor)

Any implicit vertical viscosity is applied to $u^*$ and $w^*$ here, before the
solve. The current end-of-step `applyImplicitVerticalMixing` cannot be used
because it would undo the projection.

Pressure increment, with $D$ the left side of [](#nh-constraint) and $G$ the
matching gradient:

$$
D\big(G\, \delta p\big) = \frac{\rho_0}{\Delta t} D(u^*, \tilde{w}^*) .
$$ (nh-poisson)

Correction:

$$
u^{n+1}_e = u^*_e - \frac{\Delta t}{\rho_0} \nabla_e \delta p, \qquad
\tilde{w}^{n+1} = \tilde{w}^* - \frac{\Delta t}{\rho_0} \partial_{\tilde{z}} \delta p, \qquad
p_{nh}^{n+1} = p_{nh}^n + \delta p .
$$ (nh-correction)

After the correction, $\tilde{w}^{n+1}$ is recomputed from $u^{n+1}$ by the
existing bottom-up scan in `VertAdv`, so tracer transport satisfies
[](#nh-constraint) to round-off rather than to solver tolerance. MPAS-Ocean
nonhydrostatic and SUNTANS (Fringer et al. 2006) do the same. The residual
$\tilde{w}$ at the lid measures the solver error and is reported. The physical
velocity is $w = \rho_0 \tilde{w} / \rho$ at interfaces.

Tracers are advanced with AB2 using tendencies computed from velocities that
satisfy the constraint.

### 3.4 Discrete Poisson operator

$D \circ G$ is the existing TRiSK divergence of a thickness-weighted edge
gradient plus a vertical second difference. For cell $i$ and layer $k$:

- each edge contributes $l_e [\tilde{h}]_e / d_e$ to the neighbor and minus
  that to the diagonal;
- each interior interface contributes $A_i / \Delta\tilde{z}_{k \pm 1/2}$ to the
  layer above or below and minus that to the diagonal;
- lid and bottom are homogeneous Neumann; lateral boundaries are periodic or
  homogeneous Neumann; inactive layers become identity rows.

The operator is symmetric. Its stencil has (edges on cell + 3) points, nine on
a hexagonal mesh, which is the same operator as in Calandrini et al. (2025),
with pseudo-thickness in place of thickness. With a rigid lid and flat bottom
it is singular with a constant null space, so the right-hand side has its mean
removed and the solver projects out the null space.

In Phase 1 the nonhydrostatic terms take $\rho \approx \rho_0$: $1/\rho_0$
replaces $\alpha$ in the horizontal gradient, and $\tilde{w} \approx w$ in the
correction. This is an $O(\Delta\rho/\rho_0) \approx 10^{-3}$ approximation
confined to the nonhydrostatic acceleration. The constraint itself is still
satisfied exactly. It also makes the operator depend only on the mesh and the
fixed pseudo-thickness, so the matrix and preconditioner are built once per
run. Restoring $\alpha$ later changes matrix values by about $10^{-3}$ per
step, so the preconditioner can be kept and only the values updated.

### 3.5 Thermal-expansion source (Phase 3)

Exact mass conservation gives

$$
\nabla \cdot \mathbf{v} = \frac{1}{\alpha} \frac{D \alpha}{D t}
\approx \alpha_T \frac{D\Theta}{Dt} - \beta \frac{D S}{Dt} + \frac{g}{c^2} w .
$$ (nh-expansion-source)

The first two terms are non-advective tracer changes: surface fluxes, shortwave
absorption and mixing (including cabbeling with TEOS-10). The last term
vanishes with the linear equation of state. For a 500 W m$^{-2}$ heat flux
absorbed in a 1 m layer the source is about $2\times10^{-8}$ s$^{-1}$, roughly
$10^{-6}$ of resolved divergences. Integrated over the column it is the steric
rise of the surface.

Including it adds a right-hand-side term to [](#nh-poisson) and leaves the
operator and solver unchanged. It needs a free surface, because a lid that
fixes column mass cannot absorb the volume change. It is deferred to Phase 3.

### 3.6 Elliptic solver

Target problems have $10^6$ to $10^8$ unknowns, from a 128 × 128 hexagonal
mesh with 128 layers up to 512 × 512 with 256 layers. LES cells are nearly
isotropic, so the vertical-line preconditioners that work well for thin
hydrostatic-scale layers lose most of their advantage, and iteration counts
with Jacobi-type preconditioners grow roughly linearly with the number of grid
points per direction. Calandrini et al. (2025) needed 120 to 575 CG iterations
per step at modest resolution. Algebraic multigrid (AMG) is the scalable
choice for large problems.

| Option | Build | GPU | Notes |
|---|---|---|---|
| In-house matrix-free PCG | None | Through Kokkos | Uses Omega's operators, halo exchange and plain Kokkos and MPI reductions; no reproducible sums needed. Jacobi, column-tridiagonal or Chebyshev preconditioning only. |
| hypre (PCG with BoomerAMG), vendored | Git submodule built by Omega's CMake, like yaml-cpp | CUDA, HIP, SYCL | Small C library with no Kokkos dependency; takes device pointers through its IJ interface. SYCL interoperability with Kokkos to be confirmed on Aurora. |
| Trilinos (Belos, MueLu, Tpetra) | E3SM's `USE_TRILINOS` path takes Kokkos from the Trilinos install | Through Kokkos | Kokkos-native and zero-copy. Installs exist only on CPU machines (pm-cpu, chrysalis, muller-cpu, alvarez-cpu), for MALI. GPU use needs new builds whose Kokkos matches what EKAT and EAMxx expect. Too heavy to build in-tree. |
| PETSc | External install linked through pkg-config | CUDA, HIP | Most flexible at run time, but propagating it through the build was a serious problem in the MPAS-Ocean work. Not recommended. |
| FFT horizontally, tridiagonal vertically | Needs a distributed FFT | Yes | Exact for regular periodic meshes with flat bottoms, as in rectangular-grid LES codes. A later option. |

Recommendation:

1. **In-house PCG first.** It needs no dependency, exercises the whole
   nonhydrostatic path, and serves as the reference for CTests. With the
   incremental method the previous increment is a good initial guess, and an
   absolute tolerance on the divergence keeps iteration counts manageable at
   Phase 1 problem sizes.
2. **hypre BoomerAMG second**, as a git submodule under `external/`, built with
   the GPU backend that matches `OMEGA_ARCH`. Because Omega builds it, it
   reaches standalone and CIME builds the same way the existing submodules do,
   with no machine installs. Rows are ordered by owned cells on each rank (a
   prefix sum of owned counts gives global row numbers), so each rank sets only
   its own rows. This avoids the off-rank assembly that ordering by global cell
   ID causes in the MPAS implementation. In Phase 1 the matrix and AMG
   hierarchy are built once per run.
3. **Trilinos stays an option** if the team prefers a Kokkos-native stack and
   will maintain GPU installs. The solver interface allows adding it later.

### 3.7 SGS closure

Smagorinsky–Lilly eddy viscosity and diffusivity at cell centers and layer
midpoints:

$$
\nu = (C_s \Delta)^2 |S| \sqrt{\max\left(0,\ 1 - \frac{N^2}{Pr_t |S|^2}\right)}
      + \nu_0, \qquad
\kappa = \frac{\nu - \nu_0}{Pr_t} + \kappa_0, \qquad
\Delta = \left(\bar{d}_i^{\,2}\, \Delta z_k\right)^{1/3},
$$ (nh-smagorinsky)

with $|S| = (2 S_{ij} S_{ij})^{1/2}$ from the full 3D strain-rate tensor,
configurable $C_s$ and $Pr_t$, and molecular or background values $\nu_0$ and
$\kappa_0$. The square root is the stratification correction of Lilly (1962).

The filter width uses $\bar{d}_i$, the mean of `DcEdge` over the edges of cell
$i$, and the geometric layer thickness $\Delta z_k$. On a regular hexagonal
mesh $\bar{d}_i$ is about 7% larger than $\sqrt{A_i}$, which only rescales
$C_s$. The cube root is the 3D geometric mean of Deardorff (1970), with the
horizontal length counted once per horizontal direction. The alternative
$\Delta = (\bar{d}_i\, \Delta z_k)^{1/2}$ agrees on isotropic cells but weights
$\Delta z$ more heavily, giving about 40% less eddy viscosity where
$\Delta z = \bar{d}/4$. The choice is settled when $C_s$ is calibrated in test
5.6. If near-surface refinement makes cells strongly flattened, the anisotropy
correction of Scotti et al. (1993) can be added.

Discretization:

- **Strain rate.** Horizontal velocity gradients at cell centers come from the
  reconstructed cell velocity, and vertical gradients from layer differences.
  `VectorReconOnCell` aborts on planar meshes, so planar reconstruction weights
  must be added.
- **Horizontal momentum.** $\nabla(\nu D) - \mathbf{k} \times \nabla(\nu \zeta)$,
  with $\nu$ at cells for the divergence $D$ and at vertices for the vorticity
  $\zeta$. This is the existing del2 form with $\nu$ moved inside the
  derivatives. It equals the stress divergence for constant $\nu$ and
  dissipates kinetic energy discretely for variable $\nu$. The off-diagonal
  stress terms involving $\nabla \nu$ and $\partial w / \partial x$ are left out
  in Phase 2.
- **Vertical velocity and tracers.** $\nabla_h \cdot (\nu \nabla_h w) +
  \partial_z(\nu\, \partial_z w)$ and the same form with $\kappa$ for tracers,
  using the existing symmetric TRiSK Laplacian with variable coefficients.
- **Vertical terms** are explicit by default. With near-isotropic cells the
  diffusive limit is typically well above the advective step. A vertically
  implicit option reuses the batched tridiagonal solvers inside the predictor.

AMD (Rozema et al. 2015; Vreugdenhil & Taylor 2018) uses the same velocity
gradient tensor and is the natural second closure.

### 3.8 Advection

Momentum and tracers are treated differently, as is common in explicit-SGS LES.

**Momentum.** Keep Omega's TRiSK vector-invariant horizontal advection (the
energy-conserving potential-vorticity flux and kinetic-energy gradient) and
centered vertical advection. Advect $w$ with a centered flux form built from the
same interface-averaged mass fluxes. Centered schemes add no numerical
dissipation, so the Smagorinsky closure sets the dissipation of resolved
kinetic energy rather than the numerics. WENO reconstruction of the vorticity
flux (Silvestri et al. 2024) would allow an implicit-LES mode without an
explicit closure, but on TRiSK that is a research item and is deferred.

**Tracers.** Omega's flux-corrected transport (FCT) bounds a forward-Euler
update against a low-order solution at the same time level. An AB2 update does
not have that form, so the FCT bounds no longer hold, and FCT is uncommon in
LES. LES codes mostly use fifth-order upwind-biased or WENO5 schemes for
scalars (Jiang & Shu 1996). The plan:

- **Phase 1** uses Omega's existing third-order upwind-biased fluxes
  (`Coef3rdOrder: 1`) with the limiters off. This needs no new code.
- **Phase 2** adds WENO5 tracer fluxes:
  - Vertical: standard one-dimensional WENO5 along each column, with weights
    for non-uniform layer thickness.
  - Horizontal: on a regular hexagonal mesh, the cell centers on either side of
    an edge continue in a straight line of cells (each step goes to the
    neighbor opposite the previous cell across the hexagon). WENO5 is applied
    along that line, as in dimension-by-dimension WENO on structured grids. The
    stencil reaches two cells beyond the edge's own cells, within Omega's
    default halo width of 3. Irregular Voronoi meshes keep the third-order
    scheme; unstructured WENO is deferred.

WENO5 is usually paired with SSP Runge–Kutta stepping, though it is also run
with Adams–Bashforth stepping in some ocean models. AB2 is kept and checked in
test 5.9; SSP-RK3 with a projection at each stage is the fallback (Section 6).

### 3.9 Alternatives considered

- **Boussinesq mode.** It would fork pressure, geometry, the pressure gradient
  and the barotropic solver for a physics difference of about $10^{-3}$.
  Rejected.
- **Compressible with acoustic substepping** (Laprise 1992; Auclair et al.
  2018). This needs no global solve and is fully non-Boussinesq, but needs an
  artificially reduced sound speed and divergence damping. It is the fallback
  if the elliptic solve proves too costly on GPUs.
- **Projection at every stage of a Runge–Kutta stepper.** It reuses more of the
  current steppers and pairs naturally with WENO, but needs two (RK2) or three
  (SSP-RK3) solves per step. It is the fallback if AB2 proves unsuitable.
- **PETSc or Trilinos as the first solver.** See Section 3.6.
- **Free surface in Phase 1.** It needs either an implicit free surface (a
  second, 2D elliptic solve, or a combined top boundary condition) or coupling
  to the split-explicit barotropic mode. Calandrini et al. (2025) found the
  latter needed extra vertical viscosity and left the barotropic velocity
  unsynchronized. Explicit free-surface stepping limits the step to about
  $\Delta x / \sqrt{gH}$, one to two orders of magnitude below the advective
  limit at LES resolution. Deferred to Phase 3.

## 4 Design

### 4.1 Changes by component

| Component | Change | Effort |
|---|---|---|
| `OceanState` | Add `VertVelocity` at (cells, interfaces) with time levels, halo, I/O and restart. Add nonhydrostatic pressure to restart, since the incremental method needs it. | Low |
| New `Nonhydrostatic` class | Holds $p_{nh}$ and $\delta p$; computes the nonhydrostatic pressure-gradient tendencies, the right-hand side, the correction and the pressure update. | Moderate |
| `Tendencies` | New vertical-velocity tendency group: centered flux-form horizontal advection using interface-averaged edge fluxes, centered vertical advection, vertical nonhydrostatic pressure gradient and SGS. | Moderate |
| `VertAdv` | Reuse the existing scan to rediagnose $\tilde{w}$; report the lid residual. Add WENO5 vertical tracer fluxes (Phase 2). | Low to moderate |
| `TendencyTerms` | Add a WENO5 horizontal tracer flux along hexagonal-lattice lines (Phase 2). | Moderate |
| New elliptic-solver interface | Abstract setup and solve; in-house matrix-free PCG backend; halo exchange of the solution. | Moderate |
| hypre backend | Git submodule under `external/`, built by Omega's CMake with the matching GPU backend; matrix assembled once from owned rows; PCG with BoomerAMG (Phase 2). | Moderate |
| New `NonhydrostaticAB2` stepper | AB2 predictor, solve, correction and tracer update; stores previous tendencies; first step by forward Euler. | Moderate |
| `HorzOperators` | Planar cell vector reconstruction for the strain rate. | Low to moderate |
| New `SgsClosure` class | Strain rate, $\nu$ and $\kappa$ with interpolation to edges, vertices and interfaces; variable-coefficient diffusion functors for $u$, $w$ and tracers. | Moderate |
| `VertMix`, `KPPMix` | Bypassed in LES configurations. | Low |

The parts that are structurally hard, non-Boussinesq pressure and split-explicit
coupling, are avoided in Phase 1 by the fixed-mass lid. The staggering already
suits a C-grid projection: $u$ on edges at layer midpoints, $w$ on cells at
interfaces, and $p_{nh}$ with the tracers.

### 4.2 Configuration

```yaml
Omega:
  TimeIntegration:
    TimeStepperType: NonhydrostaticAB2
  Advection:
    HorzTracerFluxOrder: 3
    VerticalTracerFluxOrder: 3
    Coef3rdOrder: 1.0
    HorzTracerFluxLimiterEnable: false
    VerticalTracerFluxLimiterEnable: false
    # Phase 2: WENO5 replaces the third-order fluxes
    TracerFluxType: Upwind3   # Upwind3 | WENO5
  Nonhydrostatic:
    Enable: true
    SolverBackend: CG         # CG | Hypre
    Preconditioner: ColumnTridiag   # Jacobi | ColumnTridiag | BoomerAMG
    SolverAbsTol: 1.0e-12
    SolverMaxIter: 1000
  SgsClosure:
    Type: Smagorinsky
    SmagorinskyCoeff: 0.17
    TurbPrandtl: 1.0
    StratificationCorrection: true
    BackgroundViscosity: 1.0e-6
    BackgroundDiffusivity: 1.4e-7
```

Option names are placeholders. `Nonhydrostatic.Enable: true` requires the
nonhydrostatic stepper, the linear equation of state, zero surface mass flux,
a flat bottom and tracer limiters off in Phase 1, and the model aborts at
initialization otherwise.

### 4.3 Phases

**Phase 1: Nonhydrostatic core.** Prognostic $w$, the constraint and operator
of Sections 3.2 to 3.4, the in-house CG backend and the AB2 stepper, with
constant-coefficient viscosity and diffusivity and third-order tracer
advection without limiters. Rigid lid, linear equation of state, flat bottom,
periodic planar mesh. Tests 5.1 to 5.5 and 5.8.

**Phase 2: LES.** The Smagorinsky–Lilly closure, WENO5 tracer advection, the
hypre AMG backend, and an LES configuration that turns off hydrostatic
parameterizations. Tests 5.6, 5.7 and 5.9. After Phase 2 Omega is a usable LES
for surface boundary-layer problems.

**Phase 3: Free surface and expansion source.** An implicit free surface, the
source of Section 3.5, surface mass fluxes, $\alpha$-weighted nonhydrostatic
terms, and TEOS-10. Tests: stratified seiche (Vitousek & Fringer 2014),
solitary wave, and steric rise under heating.

**Phase 4: Extensions (desired).** Topography and metric terms,
non-traditional Coriolis, Stokes drift, AMD, WENO momentum, a sponge layer, an
FFT preconditioner and GPU tuning.

## 5 Verification and Testing

### 5.1 Test: Poisson operator and solver (CTest)

Solve a manufactured problem on the planar periodic test mesh with layers.
Pass if the operator is symmetric to round-off, the solution converges at
second order with mesh refinement, the solver reaches its tolerance, the
singular case returns a zero-mean solution, and the CG and hypre backends agree
to solver tolerance.
  - tests requirements 2.2 and 2.6

### 5.2 Test: Projection (CTest)

Project a random $(u^*, w^*)$. Pass if [](#nh-constraint) holds to solver
tolerance, the rediagnosed $\tilde{w}$ satisfies it to round-off with a lid
residual at solver tolerance, a uniform tracer stays uniform, and a second
projection leaves the velocity unchanged.
  - tests requirement 2.2

### 5.3 Test: Time convergence (CTest)

Use a manufactured or exact linear nonhydrostatic internal-wave solution in a
periodic vertical-plane domain, following the existing `TimeStepperTest`. Pass
if $u$, $w$ and $p_{nh}$ converge at second order in $\Delta t$.
  - tests requirements 2.1 and 2.3

### 5.4 Test: Nonhydrostatic internal-wave dispersion (Polaris)

Use a standing internal-wave mode with horizontal wavenumber comparable to the
vertical one. Pass if the frequency matches $\omega^2 = N^2 k^2 / (k^2 + m^2)$
within 1% at the finest resolution. The hydrostatic run is the control and
should give $\omega = N k / m$.
  - tests requirements 2.1 and 2.2

### 5.5 Test: Lock exchange (Polaris)

Pass if the front Froude numbers match Calandrini et al. (2025) and the
literature values they cite, about 0.45 to 0.47, and the Kelvin–Helmholtz
billows resemble the MPAS-Ocean nonhydrostatic results.
  - tests requirements 2.1 to 2.3

### 5.6 Test: Free convection (Polaris, Phase 2)

Cool the surface of a linearly stratified layer in a doubly periodic domain.
Pass if the mixed-layer depth follows $h \propto (B_0 t)^{1/2} / N$ with an
entrainment ratio near 0.2, profiles of $\overline{w'^2}$ in Deardorff scaling
agree with published ocean LES, and mean profiles converge with resolution.
  - tests requirements 2.4, 2.7 and 2.8

### 5.7 Test: Shear-driven entrainment (Polaris, Phase 2)

Impose surface stress on a stratified layer (Kato–Phillips). Pass if the
mixed-layer depth follows $h \approx 1.05\, u_* t^{1/2} N^{-1/2}$ (Price 1979)
within about 15%, and the SGS share of the flux is small away from the surface.
  - tests requirements 2.4, 2.7 and 2.8

### 5.8 Test: Hydrostatic Omega unchanged

Existing CTests and the Polaris omega_pr suite are bit-for-bit with the
nonhydrostatic option off.
  - tests requirement 2.5

### 5.9 Test: WENO5 tracer advection (CTest and Polaris, Phase 2)

CTest: reconstruct edge values from a smooth field on a sequence of regular
periodic hexagonal meshes. Pass if the error converges at fifth order along
lattice directions and at fifth order in the vertical. Polaris: advect a step
profile in a nonhydrostatic flow with the AB2 stepper. Pass if no new extrema
exceed $10^{-3}$ of the jump and a uniform tracer stays uniform.
  - tests requirements 2.2 and 2.8

## 6 Open Questions

Resolved: a rigid lid is acceptable for Phase 1, nonhydrostatic runs need not
be bit-for-bit across MPI layouts, and hypre is vendored as a git submodule.

1. **hypre on Aurora.** Confirm that hypre's SYCL backend interoperates with
   Kokkos (shared device and queue) on Aurora.
2. **AB2 with WENO5.** To be checked with test 5.9. If AB2 gives overshoots or
   instability with WENO5 tracers, move to SSP-RK3 with a projection at each
   stage (three solves per step), or project only at the last stage.
3. **Momentum advection.** Is centered momentum advection with Smagorinsky
   enough, or will an implicit-LES mode with WENO momentum be needed?
4. **Smagorinsky calibration.** Choose $C_s$ and between the cube-root and
   square-root filter widths of Section 3.7 in test 5.6.

## 7 References

- Armfield, S., and R. Street, 1999: The fractional-step method for the
  Navier–Stokes equations on staggered grids: the accuracy of three
  variations. *J. Comput. Phys.*, 153, 660–665.
- Auclair, F., L. Bordois, et al., 2018: A non-hydrostatic non-Boussinesq
  algorithm for free-surface ocean modelling. *Ocean Modelling*, 132, 12–29.
- Calandrini, S., D. Engwirda, and L. Van Roekel, 2025: A nonhydrostatic
  formulation for MPAS-Ocean. *Ocean Modelling*,
  doi:10.1016/j.ocemod.2025.102527.
- Deardorff, J. W., 1970: A numerical study of three-dimensional turbulent
  channel flow at large Reynolds numbers. *J. Fluid Mech.*, 41, 453–480.
- Dewar, W. K., J. Schoonover, T. J. McDougall, and W. R. Young, 2015:
  Semicompressible ocean dynamics. *J. Phys. Oceanogr.*, 45, 149–156.
- Falgout, R. D., and U. M. Yang, 2002: hypre: A library of high performance
  preconditioners. *Computational Science — ICCS 2002*, Lecture Notes in
  Computer Science, 2331, 632–641.
- Fringer, O. B., M. Gerritsen, and R. L. Street, 2006: An unstructured-grid,
  finite-volume, nonhydrostatic, parallel coastal ocean simulator. *Ocean
  Modelling*, 14, 139–173.
- Jiang, G.-S., and C.-W. Shu, 1996: Efficient implementation of weighted ENO
  schemes. *J. Comput. Phys.*, 126, 202–228.
- Laprise, R., 1992: The Euler equations of motion with hydrostatic pressure
  as an independent variable. *Mon. Wea. Rev.*, 120, 197–207.
- Lilly, D. K., 1962: On the numerical simulation of buoyant convection.
  *Tellus*, 14, 148–172.
- Marshall, J., C. Hill, L. Perelman, and A. Adcroft, 1997: Hydrostatic,
  quasi-hydrostatic, and nonhydrostatic ocean modeling. *J. Geophys. Res.*,
  102, 5733–5752.
- Price, J. F., 1979: On the scaling of stress-driven entrainment experiments.
  *J. Fluid Mech.*, 90, 509–529.
- Rozema, W., H. J. Bae, P. Moin, and R. Verstappen, 2015: Minimum-dissipation
  models for large-eddy simulation. *Phys. Fluids*, 27, 085107.
- Scotti, A., C. Meneveau, and D. K. Lilly, 1993: Generalized Smagorinsky
  model for anisotropic grids. *Phys. Fluids A*, 5, 2306–2308.
- Silvestri, S., and co-authors, 2024: A new WENO-based momentum advection
  scheme for simulations of ocean mesoscale turbulence. *J. Adv. Model. Earth
  Syst.*, 16.
- Smagorinsky, J., 1963: General circulation experiments with the primitive
  equations. *Mon. Wea. Rev.*, 91, 99–164.
- Vitousek, S., and O. B. Fringer, 2014: A nonhydrostatic, isopycnal-coordinate
  ocean model for internal waves. *Ocean Modelling*, 83, 118–144.
- Vreugdenhil, C. A., and J. R. Taylor, 2018: Large-eddy simulations of
  stratified plane Couette flow using the anisotropic minimum-dissipation
  model. *Phys. Fluids*, 30, 085104.
