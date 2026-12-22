#ifndef OMEGA_NONHYDROSTATIC_H
#define OMEGA_NONHYDROSTATIC_H
//===-- ocn/Nonhydrostatic.h - nonhydrostatic projection -----*- C++ -*---===//
//
/// \file
/// \brief Contains the Nonhydrostatic class for the nonhydrostatic
/// pressure projection
///
/// This class implements the nonhydrostatic pressure correction described
/// in components/omega/doc/design/NonhydrostaticLES.md. Phase 1 supports
/// the linearized operator on a rigid-lid, flat-bottom configuration with a
/// linear equation of state and requires the NonhydrostaticAB2 time stepper.
//
//===----------------------------------------------------------------------===//

#include <string>

#include "DataTypes.h"

namespace OMEGA {

class Nonhydrostatic {
 public:
   /// Validate the configuration of the nonhydrostatic capability.
   ///
   /// No-op when Nonhydrostatic.Enable is false. When enabled, aborts with a
   /// descriptive message unless every Phase-1 restriction holds:
   ///   - TimeIntegration selects the NonhydrostaticAB2 stepper
   ///   - the linear equation of state is selected (Eos.EosType Linear)
   ///   - horizontal and vertical tracer flux limiters are disabled
   ///     (Advection.HorzTracerFluxLimiterEnable and
   ///     Advection.VerticalTracerFluxLimiterEnable must be false)
   ///   - surface thickness forcing is disabled
   ///     (Tendencies.SfcThicknessForcingTendencyEnable must be false)
   ///   - the bottom is flat (BottomGeomDepth agrees to 1e-6 m over all
   ///     active columns)
   ///   - the requested solver backend and preconditioner are implemented
   static void validateConfig();

   /// Initialize the matrix-free Poisson operator and preconditioner.
   static void initPoisson(const Array2DReal &PseudoThickness,
                           Real ReferenceDensity);

   /// Release Poisson scratch and cached matrix/preconditioner arrays.
   static void clearPoisson();

   /// Apply the positive-definite 3-D Poisson operator
   /// \(A = -D G\) to a cell-based pressure field.
   static void applyPoissonOperator(Array2DReal &Pressure,
                                    Array2DReal &OperatorPressure);

   /// Solve the matrix-free Poisson problem using conjugate gradients.
   /// Returns the final absolute residual norm.
   static Real solvePoisson(Array2DReal &Pressure,
                            const Array2DReal &RightHandSide,
                            Real AbsoluteTolerance, I4 MaximumIterations);

   /// Add the old nonhydrostatic pressure gradient to a velocity predictor.
   static void addPressureGradient(Array2DReal &Pressure,
                                   Array2DReal &NormalVelocity,
                                   Array2DReal &VertVelocity, Real Dt);

   /// Project a velocity predictor onto the discrete rigid-lid continuity
   /// constraint, update pressure, and rediagnose interface velocity.
   static Real project(Array2DReal &NormalVelocity, Array2DReal &VertVelocity,
                       Array2DReal &Pressure, Real Dt, Real AbsoluteTolerance,
                       I4 MaximumIterations);
};

} // end namespace OMEGA
#endif // OMEGA_NONHYDROSTATIC_H
