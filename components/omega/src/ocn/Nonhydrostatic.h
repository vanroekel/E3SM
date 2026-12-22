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
};

} // end namespace OMEGA
#endif // OMEGA_NONHYDROSTATIC_H
