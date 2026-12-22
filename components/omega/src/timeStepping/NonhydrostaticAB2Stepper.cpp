//===-- NonhydrostaticAB2Stepper.cpp - implementation  --------- C++
//--------===//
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

#include "Config.h"
#include "Eos.h"
#include "Error.h"
#include "HorzMesh.h"
#include "Nonhydrostatic.h"
#include "Tracers.h"
#include "VertCoord.h"
#include "VertMix.h"

namespace OMEGA {

namespace {

void computeVertVelocityTendency(Array2DReal &Tendency,
                                 const Array2DReal &NormalVelocity,
                                 const Array2DReal &VertVelocity,
                                 const Array2DReal &PseudoThickness,
                                 const HorzMesh *Mesh,
                                 const VertCoord *VCoord) {
   const I4 NCellsOwned = Mesh->NCellsOwned;
   const I4 NVertLayers = VCoord->NVertLayers;
   deepCopy(Tendency, 0);

   OMEGA_SCOPE(LocTendency, Tendency);
   OMEGA_SCOPE(LocNormalVelocity, NormalVelocity);
   OMEGA_SCOPE(LocVertVelocity, VertVelocity);
   OMEGA_SCOPE(LocPseudoThickness, PseudoThickness);
   OMEGA_SCOPE(LocMinLayerCell, VCoord->MinLayerCell);
   OMEGA_SCOPE(LocMaxLayerCell, VCoord->MaxLayerCell);
   OMEGA_SCOPE(LocMinLayerEdge, VCoord->MinLayerEdgeBot);
   OMEGA_SCOPE(LocMaxLayerEdge, VCoord->MaxLayerEdgeTop);
   OMEGA_SCOPE(LocNEdgesOnCell, Mesh->NEdgesOnCell);
   OMEGA_SCOPE(LocEdgesOnCell, Mesh->EdgesOnCell);
   OMEGA_SCOPE(LocEdgeSignOnCell, Mesh->EdgeSignOnCell);
   OMEGA_SCOPE(LocCellsOnEdge, Mesh->CellsOnEdge);
   OMEGA_SCOPE(LocDvEdge, Mesh->DvEdge);
   OMEGA_SCOPE(LocAreaCell, Mesh->AreaCell);

   parallelFor(
       {NCellsOwned, NVertLayers + 1}, KOKKOS_LAMBDA(int ICell, int K) {
          const int KMin = LocMinLayerCell(ICell);
          const int KMax = LocMaxLayerCell(ICell);
          if (K <= KMin || K > KMax)
             return;

          Real DivergenceU  = 0;
          Real DivergenceUW = 0;
          for (int J = 0; J < LocNEdgesOnCell(ICell); ++J) {
             const int JEdge = LocEdgesOnCell(ICell, J);
             if (K - 1 < LocMinLayerEdge(JEdge) || K > LocMaxLayerEdge(JEdge))
                continue;

             const int Cell0     = LocCellsOnEdge(JEdge, 0);
             const int Cell1     = LocCellsOnEdge(JEdge, 1);
             const int OtherCell = Cell0 == ICell ? Cell1 : Cell0;
             if (K < LocMinLayerCell(OtherCell) ||
                 K > LocMaxLayerCell(OtherCell) + 1)
                continue;

             const Real UEdge = Real(0.5) * (LocNormalVelocity(JEdge, K - 1) +
                                             LocNormalVelocity(JEdge, K));
             const Real SignedLength =
                 LocDvEdge(JEdge) * LocEdgeSignOnCell(ICell, J);
             DivergenceU -= SignedLength * UEdge / LocAreaCell(ICell);
             const Real WEdge = Real(0.5) * (LocVertVelocity(ICell, K) +
                                             LocVertVelocity(OtherCell, K));
             DivergenceUW -= SignedLength * UEdge * WEdge / LocAreaCell(ICell);
          }

          const Real HorizontalAdvection =
              DivergenceUW - LocVertVelocity(ICell, K) * DivergenceU;
          const Real DZ =
              LocPseudoThickness(ICell, K - 1) + LocPseudoThickness(ICell, K);
          Real VerticalAdvection = 0;
          if (DZ != 0) {
             const Real VerticalGradient = (LocVertVelocity(ICell, K - 1) -
                                            LocVertVelocity(ICell, K + 1)) /
                                           DZ;
             VerticalAdvection = LocVertVelocity(ICell, K) * VerticalGradient;
          }
          LocTendency(ICell, K) = -HorizontalAdvection - VerticalAdvection;
       });
}

void combineAB2(Array2DReal &Tendency, const Array2DReal &PreviousTendency,
                const VertCoord *VCoord, const HorzMesh *Mesh) {
   OMEGA_SCOPE(LocTendency, Tendency);
   OMEGA_SCOPE(LocPreviousTendency, PreviousTendency);
   OMEGA_SCOPE(LocMinLayerEdge, VCoord->MinLayerEdgeBot);
   OMEGA_SCOPE(LocMaxLayerEdge, VCoord->MaxLayerEdgeTop);
   parallelFor(
       {Mesh->NEdgesAll, VCoord->NVertLayers}, KOKKOS_LAMBDA(int IEdge, int K) {
          if (K >= LocMinLayerEdge(IEdge) && K <= LocMaxLayerEdge(IEdge))
             LocTendency(IEdge, K) = Real(1.5) * LocTendency(IEdge, K) -
                                     Real(0.5) * LocPreviousTendency(IEdge, K);
       });
}

void combineAB2(Array2DReal &Tendency, const Array2DReal &PreviousTendency,
                const VertCoord *VCoord, const HorzMesh *Mesh,
                const bool IsInterfaceField) {
   OMEGA_SCOPE(LocTendency, Tendency);
   OMEGA_SCOPE(LocPreviousTendency, PreviousTendency);
   OMEGA_SCOPE(LocMinLayerCell, VCoord->MinLayerCell);
   OMEGA_SCOPE(LocMaxLayerCell, VCoord->MaxLayerCell);
   const I4 NVert =
       IsInterfaceField ? VCoord->NVertLayers + 1 : VCoord->NVertLayers;
   parallelFor(
       {Mesh->NCellsOwned, NVert}, KOKKOS_LAMBDA(int ICell, int K) {
          const int KMin = LocMinLayerCell(ICell);
          const int KMax = LocMaxLayerCell(ICell) + (IsInterfaceField ? 1 : 0);
          if (K >= KMin && K <= KMax &&
              (!IsInterfaceField || (K > KMin && K <= KMax)))
             LocTendency(ICell, K) = Real(1.5) * LocTendency(ICell, K) -
                                     Real(0.5) * LocPreviousTendency(ICell, K);
       });
}

} // namespace

NonhydrostaticAB2Stepper::NonhydrostaticAB2Stepper(
    const std::string &InName, const TimeInterval &InTimeStep,
    const TimeStepperStartType InStartType, const TimeInstant &InStartTime,
    const TimeStepperStopType InStopType, std::optional<TimeInstant> InStopTime,
    std::optional<TimeInterval> InDuration)
    : TimeStepper(InName, TimeStepperType::NonhydrostaticAB2,
                  /*NTimeLevels*/ 2, InTimeStep, InStartType, InStartTime,
                  InStopType, InStopTime, InDuration) {
   FirstProjFactor = 1.0_Real;
}

void NonhydrostaticAB2Stepper::finalizeInit() {
   OMEGA_REQUIRE(Tend, "NonhydrostaticAB2Stepper: tendencies not initialized");
   OMEGA_REQUIRE(Mesh, "NonhydrostaticAB2Stepper: mesh is not initialized");
   OMEGA_REQUIRE(VCoord, "NonhydrostaticAB2Stepper: vertical coordinate is not "
                         "initialized");

   PreviousNormalVelocityTend =
       Array2DReal("NonhydrostaticPreviousNormalVelocityTend",
                   Tend->NormalVelocityTend.extent_int(0),
                   Tend->NormalVelocityTend.extent_int(1));
   CurrentNormalVelocityTend =
       Array2DReal("NonhydrostaticCurrentNormalVelocityTend",
                   Tend->NormalVelocityTend.extent_int(0),
                   Tend->NormalVelocityTend.extent_int(1));
   PreviousVertVelocityTend =
       Array2DReal("NonhydrostaticPreviousVertVelocityTend", Mesh->NCellsSize,
                   VCoord->NVertLayers + 1);
   CurrentVertVelocityTend =
       Array2DReal("NonhydrostaticCurrentVertVelocityTend", Mesh->NCellsSize,
                   VCoord->NVertLayers + 1);
   AB2VertVelocityTend = Array2DReal("NonhydrostaticAB2VertVelocityTend",
                                     Mesh->NCellsSize, VCoord->NVertLayers + 1);
   PreviousTracerTend  = Array3DReal(
       "NonhydrostaticPreviousTracerTend", Tend->TracerTend.extent_int(0),
       Tend->TracerTend.extent_int(1), Tend->TracerTend.extent_int(2));
   CurrentTracerTend = Array3DReal(
       "NonhydrostaticCurrentTracerTend", Tend->TracerTend.extent_int(0),
       Tend->TracerTend.extent_int(1), Tend->TracerTend.extent_int(2));
   deepCopy(PreviousNormalVelocityTend, 0);
   deepCopy(CurrentNormalVelocityTend, 0);
   deepCopy(PreviousVertVelocityTend, 0);
   deepCopy(CurrentVertVelocityTend, 0);
   deepCopy(AB2VertVelocityTend, 0);
   deepCopy(PreviousTracerTend, 0);
   deepCopy(CurrentTracerTend, 0);
}

void NonhydrostaticAB2Stepper::prepareFirstStep(
    OceanState *State, const Array3DReal &CurTracerArray, bool ReadRestart) {
   TimeStepper::prepareFirstStep(State, CurTracerArray, ReadRestart);
   OMEGA_REQUIRE(State && State->isNonhydrostatic(),
                 "NonhydrostaticAB2Stepper requires a nonhydrostatic ocean "
                 "state");
   Eos *EquationOfState = Eos::getInstance();
   OMEGA_REQUIRE(EquationOfState &&
                     EquationOfState->EosChoice == EosType::LinearEos,
                 "NonhydrostaticAB2Stepper requires the linear equation of "
                 "state");
   Nonhydrostatic::initPoisson(State->getPseudoThickness(0),
                               EquationOfState->getLinearRhoT0S0());
   HasPreviousTendencies = false;
}

void NonhydrostaticAB2Stepper::doStep(OceanState *State,
                                      TimeInstant &SimTime) const {

   OMEGA_REQUIRE(PrepareFirstStepCalled,
                 "prepareFirstStep was not called before doStep");
   OMEGA_REQUIRE(State && State->isNonhydrostatic(),
                 "NonhydrostaticAB2Stepper requires a nonhydrostatic ocean "
                 "state");

   constexpr I4 CurLevel                = 0;
   constexpr I4 NextLevel               = 1;
   const Array3DReal CurTracerArray     = Tracers::getAll(CurLevel);
   Array3DReal NextTracerArray          = Tracers::getAll(NextLevel);
   const Array2DReal CurPseudoThickness = State->getPseudoThickness(CurLevel);
   Array2DReal NextPseudoThickness      = State->getPseudoThickness(NextLevel);
   const Array2DReal CurNormalVelocity  = State->getNormalVelocity(CurLevel);
   Array2DReal NextNormalVelocity       = State->getNormalVelocity(NextLevel);
   const Array2DReal CurVertVelocity    = State->getVertVelocity(CurLevel);
   Array2DReal NextVertVelocity         = State->getVertVelocity(NextLevel);
   Array2DReal CurPressure              = State->getNonhydroPressure(CurLevel);
   Array2DReal NextPressure             = State->getNonhydroPressure(NextLevel);

   R8 DtSecondsR8 = 0;
   TimeStep.get(DtSecondsR8, TimeUnits::Seconds);
   const Real DtSeconds = DtSecondsR8;
   resetFrazilFluxes();

   Tend->computeVelocityTendenciesOnly(State, AuxState, CurTracerArray,
                                       CurLevel, CurLevel, CurLevel, SimTime);
   computeVertVelocityTendency(CurrentVertVelocityTend, CurNormalVelocity,
                               CurVertVelocity, CurPseudoThickness, Mesh,
                               VCoord);
   deepCopy(AB2VertVelocityTend, CurrentVertVelocityTend);

   deepCopy(CurrentNormalVelocityTend, Tend->NormalVelocityTend);
   if (HasPreviousTendencies) {
      combineAB2(Tend->NormalVelocityTend, PreviousNormalVelocityTend, VCoord,
                 Mesh);
      combineAB2(AB2VertVelocityTend, PreviousVertVelocityTend, VCoord, Mesh,
                 true);
   }

   deepCopy(NextPseudoThickness, CurPseudoThickness);
   deepCopy(NextNormalVelocity, CurNormalVelocity);
   deepCopy(NextVertVelocity, CurVertVelocity);
   deepCopy(NextPressure, CurPressure);

   OMEGA_SCOPE(LocVelocityTend, Tend->NormalVelocityTend);
   OMEGA_SCOPE(LocNextVelocity, NextNormalVelocity);
   OMEGA_SCOPE(LocMinLayerEdge, VCoord->MinLayerEdgeBot);
   OMEGA_SCOPE(LocMaxLayerEdge, VCoord->MaxLayerEdgeTop);
   parallelFor(
       {Mesh->NEdgesAll, VCoord->NVertLayers}, KOKKOS_LAMBDA(int IEdge, int K) {
          if (K >= LocMinLayerEdge(IEdge) && K <= LocMaxLayerEdge(IEdge))
             LocNextVelocity(IEdge, K) += DtSeconds * LocVelocityTend(IEdge, K);
       });

   OMEGA_SCOPE(LocVertTend, AB2VertVelocityTend);
   OMEGA_SCOPE(LocNextVertVelocity, NextVertVelocity);
   OMEGA_SCOPE(LocMinLayerCell, VCoord->MinLayerCell);
   OMEGA_SCOPE(LocMaxLayerCell, VCoord->MaxLayerCell);
   parallelFor(
       {Mesh->NCellsOwned, VCoord->NVertLayers + 1},
       KOKKOS_LAMBDA(int ICell, int K) {
          const int KMin = LocMinLayerCell(ICell);
          const int KMax = LocMaxLayerCell(ICell);
          if (K > KMin && K <= KMax)
             LocNextVertVelocity(ICell, K) += DtSeconds * LocVertTend(ICell, K);
       });

   Nonhydrostatic::addPressureGradient(CurPressure, NextNormalVelocity,
                                       NextVertVelocity, DtSeconds);

   Tend->computeTracerTendencies(State, AuxState, CurTracerArray, CurLevel,
                                 CurLevel, SimTime, TimeStep, 1.0_Real);
   deepCopy(CurrentTracerTend, Tend->TracerTend);
   if (HasPreviousTendencies) {
      OMEGA_SCOPE(LocTracerTend, Tend->TracerTend);
      OMEGA_SCOPE(LocPreviousTracerTend, PreviousTracerTend);
      OMEGA_SCOPE(LocTracerMinLayer, VCoord->MinLayerCell);
      OMEGA_SCOPE(LocTracerMaxLayer, VCoord->MaxLayerCell);
      parallelFor(
          {Tracers::getNumTracers(), Mesh->NCellsOwned, VCoord->NVertLayers},
          KOKKOS_LAMBDA(int ITracer, int ICell, int K) {
             if (K >= LocTracerMinLayer(ICell) && K <= LocTracerMaxLayer(ICell))
                LocTracerTend(ITracer, ICell, K) =
                    Real(1.5) * LocTracerTend(ITracer, ICell, K) -
                    Real(0.5) * LocPreviousTracerTend(ITracer, ICell, K);
          });
   }

   updateTracersByTend(NextTracerArray, CurTracerArray, State, NextLevel, State,
                       CurLevel, TimeStep);

   VertMix *VMix = VertMix::getInstance();
   if (VMix &&
       (VMix->VelVertMixSetup.Enabled || VMix->TracerVertMixSetup.Enabled)) {
      VMix->VertMixImplicit(State, AuxState, NextTracerArray,
                            Tracers::getNumTracers(), NextLevel);
      VMix->applyVertVelocityMixImplicit(State, NextLevel, DtSeconds);
      State->exchangeHalo(NextLevel, getBarotropicHalo());
      Tracers::exchangeHalo(NextLevel);
   }

   Config *OmegaConfig = Config::getOmegaConfig();
   OMEGA_REQUIRE(OmegaConfig, "NonhydrostaticAB2Stepper: Omega config is null");
   Config NHConfig("Nonhydrostatic");
   Error Err;
   Err += OmegaConfig->get(NHConfig);
   Real SolverAbsTol = 1.0e-12;
   int SolverMaxIter = 1000;
   Err += NHConfig.get("SolverAbsTol", SolverAbsTol);
   Err += NHConfig.get("SolverMaxIter", SolverMaxIter);
   CHECK_ERROR_ABORT(Err, "Nonhydrostatic solver settings are missing");
   Nonhydrostatic::project(NextNormalVelocity, NextVertVelocity, NextPressure,
                           DtSeconds, SolverAbsTol, SolverMaxIter);

   State->updateTimeLevels();
   Tracers::updateTimeLevels();

   deepCopy(PreviousNormalVelocityTend, CurrentNormalVelocityTend);
   deepCopy(PreviousVertVelocityTend, CurrentVertVelocityTend);
   deepCopy(PreviousTracerTend, CurrentTracerTend);
   HasPreviousTendencies = true;

   StepClock->advance();
   SimTime = StepClock->getCurrentTime();
   ++StepCount;

   prepareNextStep(State, Tracers::getAll(CurLevel));
}

} // end namespace OMEGA
