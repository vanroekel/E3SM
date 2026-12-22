#ifndef OMEGA_NONHYDROSTATICAB2_H
#define OMEGA_NONHYDROSTATICAB2_H
//===-- NonhydrostaticAB2Stepper.h - nonhydrostatic AB2 stepper - C++ ------===//
//
/// \file
/// \brief Contains the class for the Adams-Bashforth two-step
/// nonhydrostatic time stepper
//
//===----------------------------------------------------------------------===//

#include "TimeStepper.h"

namespace OMEGA {

class NonhydrostaticAB2Stepper : public TimeStepper {
 public:
   /// Constructor creates an instance of the nonhydrostatic AB2 stepper and
   /// fills with some time information. Data pointers are added later.
   NonhydrostaticAB2Stepper(
       const std::string &InName,              ///< [in] name of time stepper
       const TimeInterval &InTimeStep,         ///< [in] time step
       const TimeStepperStartType InStartType, ///< [in] option for starting
       const TimeInstant &InStartTime,         ///< [in] start time for full sim
       const TimeStepperStopType InStopType,   ///< [in] option for stopping
       std::optional<TimeInstant> InStopTime,  ///< [in] stop time if opt AtTime
       std::optional<TimeInterval> InDuration  ///< [in] duration if AfterDur
   );

   /// Advance the state by one step of the AB2 nonhydrostatic scheme
   void doStep(OceanState *State,   ///< [inout] model state
               TimeInstant &SimTime ///< [inout] current simulation time
   ) const override;
};

} // namespace OMEGA
#endif
