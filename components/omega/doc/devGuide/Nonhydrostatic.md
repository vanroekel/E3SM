(omega-dev-nonhydrostatic)=

# Nonhydrostatic time stepping

`NonhydrostaticAB2Stepper` predicts horizontal and interface velocity, advances
tracers, applies configured implicit vertical mixing, and projects the mixed
velocity onto the fixed-thickness continuity constraint. Both normal and
interface velocity mixing must occur before the pressure solve; mixing after
the projection would break continuity. The Poisson operator and solver live in
`Nonhydrostatic`, separate from the stepper.

Phase 1 supports constant background vertical mixing only. Convective, shear,
and KPP mixing are rejected by `Nonhydrostatic::validateConfig`. The
interface-velocity diffusion uses the existing batched tridiagonal solver
with zero velocity at the lid and bottom. Tracer tendencies are computed from
the current, already projected velocity before the next tracer state is
implicitly mixed.

The focused vertical-mixing test compares the interface-velocity solve with
an independent host tridiagonal solve. The Poisson CTest covers operator
symmetry, nullspace, solver convergence, and projection residual. Broader
temporal-convergence and physical LES validation remain part of later phases;
see the [design document](#omega-design-nonhydrostatic-les).
