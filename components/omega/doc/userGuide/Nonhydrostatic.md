(omega-user-nonhydrostatic)=

# Nonhydrostatic time stepping

Omega's nonhydrostatic option advances vertical interface velocity
prognostically and enforces the fixed-layer-mass continuity constraint with a
pressure projection. Enable it by selecting `NonhydrostaticAB2` in
`TimeIntegration` and setting `Nonhydrostatic.Enable: true`.

Phase 1 is intended for idealized planar, doubly periodic, flat-bottom
configurations with an f-plane and the linear equation of state. It uses
third-order tracer advection without flux limiters. Disable both tracer flux
limiters, surface thickness forcing, and the convective, shear, and KPP mixing
options. The existing background vertical viscosity and diffusivity are the
constant coefficients used by the implicit vertical mixing step.

The model checks the stepper selection, equation of state, tracer limiters,
surface mass forcing, and supported mixing options at initialization. See the
[nonhydrostatic LES design](#omega-design-nonhydrostatic-les) for the
formulation, current scope, and planned extensions.
