//===-- NonhydrostaticAB2Stepper.cpp - implementation  --------- C++ --------===//
//
// The Adams-Bashforth two-step nonhydrostatic time stepper advances the
// hydrostatic explicit terms AB2 in time and then corrects the vertical
// velocity with a pressure solve so that the discrete continuity equation is
// satisfied. See
//   components/omega/doc/design/NonhydrostaticLES.md
// for the full algorithm.
//
//===----------------------------------------------------------------------===//

#include "NonhydrostaticAB2Stepper.h"

#include "Error.h"

namespace OMEGA {

NonhydrostaticAB2Stepper::NonhydrostaticAB2Stepper(
    const std::string &InName, const TimeInterval &InTimeStep,
    const TimeStepperStartType InStartType, const TimeInstant &InStartTime,
    const TimeStepperStopType InStopType,
    std::optional<TimeInstant> InStopTime,
    std::optional<TimeInterval> InDuration)
    : TimeStepper(InName, TimeStepperType::NonhydrostaticAB2,
                  /*NTimeLevels*/ 2, InTimeStep, InStartType, InStartTime,
                  InStopType, InStopTime, InDuration) {}

void NonhydrostaticAB2Stepper::doStep(OceanState *State,
                                      TimeInstant &SimTime) const {
   // The projection and AB2 machinery lands with the Nonhydrostatic module.
   ABORT_ERROR("NonhydrostaticAB2Stepper::doStep is not implemented yet");
}

} // end of namespace OMEGA
