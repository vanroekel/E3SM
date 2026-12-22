//===-- ocn/Nonhydrostatic.cpp - nonhydrostatic projection ---*- C++ -*----===//
//
// The Nonhydrostatic class implements the nonhydrostatic pressure correction
// described in components/omega/doc/design/NonhydrostaticLES.md. Phase 1
// supports the linearized operator on a rigid-lid, flat-bottom configuration
// with a linear equation of state.
//
//===----------------------------------------------------------------------===//

#include "Nonhydrostatic.h"

#include "Config.h"
#include "Decomp.h"
#include "Eos.h"
#include "Error.h"
#include "FillValues.h"
#include "Logging.h"
#include "MachEnv.h"
#include "Reductions.h"
#include "TimeStepper.h"
#include "VertCoord.h"

#include <algorithm>
#include <limits>
#include <string>

namespace OMEGA {

//------------------------------------------------------------------------------
// Validate the Phase-1 nonhydrostatic configuration. Aborts on the first
// unsupported setting with a message describing how to fix it.
void Nonhydrostatic::validateConfig() {

   Error Err;
   Config *OmegaConfig = Config::getOmegaConfig();

   // The Enable key defaults to false so that the nonhydrostatic capability
   // is strictly opt-in.
   Config NHConfig("Nonhydrostatic");
   Err += OmegaConfig->get(NHConfig);
   CHECK_ERROR_ABORT(Err, "Nonhydrostatic: Nonhydrostatic group missing");
   bool Enable = false;
   Err += NHConfig.get("Enable", Enable);
   CHECK_ERROR_ABORT(Err, "Nonhydrostatic: Enable not found in "
                          "NonhydrostaticConfig");

   const bool StepperIsNonhydro =
       TimeStepper::getDefault()->getType() == TimeStepperType::NonhydrostaticAB2;

   // The two selectors must agree so that a run can never end up with a
   // nonhydrostatic stepper running unvalidated or a nonhydrostatic state
   // allocated without the stepper that uses it.
   if (Enable != StepperIsNonhydro) {
      ABORT_ERROR(
          "Nonhydrostatic configuration mismatch: Nonhydrostatic.Enable is "
          "{} but TimeIntegration selects {}. Set both consistently: either "
          "TimeIntegration: NonhydrostaticAB2 with Nonhydrostatic.Enable: "
          "true, or leave the default hydrostatic configuration.",
          Enable, StepperIsNonhydro ? "NonhydrostaticAB2" : "a hydrostatic stepper");
   }
   if (!Enable) {
      return;
   }

   // Solver settings
   std::string SolverBackend = "CG";
   Err += NHConfig.get("SolverBackend", SolverBackend);
   CHECK_ERROR_ABORT(Err, "Nonhydrostatic: SolverBackend not found");
   if (SolverBackend != "CG") {
      ABORT_ERROR(
          "Nonhydrostatic: SolverBackend '{}' is not supported. Phase 1 "
          "implements the preconditioned conjugate gradient solver only "
          "(SolverBackend: CG).",
          SolverBackend);
   }

   std::string Preconditioner = "ColumnTridiag";
   Err += NHConfig.get("Preconditioner", Preconditioner);
   CHECK_ERROR_ABORT(Err, "Nonhydrostatic: Preconditioner not found");
   if (Preconditioner != "Jacobi" && Preconditioner != "ColumnTridiag") {
      ABORT_ERROR("Nonhydrostatic: Preconditioner '{}' is not supported. "
                  "Choose 'Jacobi' or 'ColumnTridiag'.",
                  Preconditioner);
   }

   Real SolverAbsTol = 1.0e-12;
   Err += NHConfig.get("SolverAbsTol", SolverAbsTol);
   CHECK_ERROR_ABORT(Err, "Nonhydrostatic: SolverAbsTol not found");
   if (!(SolverAbsTol > 0.0)) {
      ABORT_ERROR("Nonhydrostatic: SolverAbsTol must be positive, got {}",
                  SolverAbsTol);
   }

   int SolverMaxIter = 1000;
   Err += NHConfig.get("SolverMaxIter", SolverMaxIter);
   CHECK_ERROR_ABORT(Err, "Nonhydrostatic: SolverMaxIter not found");
   if (SolverMaxIter < 1) {
      ABORT_ERROR("Nonhydrostatic: SolverMaxIter must be at least 1, got {}",
                  SolverMaxIter);
   }

   // Linear EOS is required: the Phase-1 operator assumes rho = rho0 is
   // constant in the nonhydrostatic terms.
   Eos *EosInstance = Eos::getInstance();
   if (EosInstance == nullptr ||
       EosInstance->EosChoice != EosType::LinearEos) {
      ABORT_ERROR(
          "Nonhydrostatic: Phase 1 requires the linear equation of state. "
          "Set Eos: EosType: Linear in the config.");
   }

   // Tracer flux limiters are not yet implemented for the nonhydrostatic
   // advection path.
   Config AdvectionConfig("Advection");
   Err += OmegaConfig->get(AdvectionConfig);
   CHECK_ERROR_ABORT(Err, "Nonhydrostatic: Advection group missing");
   bool HorzLimiter = true;
   Err += AdvectionConfig.get("HorzTracerFluxLimiterEnable", HorzLimiter);
   CHECK_ERROR_ABORT(Err,
                     "Nonhydrostatic: HorzTracerFluxLimiterEnable not found");
   bool VertLimiter = true;
   Err += AdvectionConfig.get("VerticalTracerFluxLimiterEnable", VertLimiter);
   CHECK_ERROR_ABORT(Err,
                     "Nonhydrostatic: VerticalTracerFluxLimiterEnable not found");
   if (HorzLimiter || VertLimiter) {
      ABORT_ERROR(
          "Nonhydrostatic: tracer flux limiters are not implemented for the "
          "nonhydrostatic phase. Set both Advection.HorzTracerFluxLimiterEnable "
          "and Advection.VerticalTracerFluxLimiterEnable to false.");
   }

   // The surface pressure solver assumes a mass-conserving free-surface-free
   // configuration; surface thickness forcing is not supported in Phase 1.
   Config TendConfig("Tendencies");
   Err += OmegaConfig->get(TendConfig);
   CHECK_ERROR_ABORT(Err, "Nonhydrostatic: Tendencies group missing");
   bool SfcThicknessForcing = false;
   Err += TendConfig.get("SfcThicknessForcingTendencyEnable",
                         SfcThicknessForcing);
   CHECK_ERROR_ABORT(
       Err, "Nonhydrostatic: SfcThicknessForcingTendencyEnable not found");
   if (SfcThicknessForcing) {
      ABORT_ERROR(
          "Nonhydrostatic: Tendencies.SfcThicknessForcingTendencyEnable must "
          "be false for Phase 1 (no surface mass fluxes).");
   }

   // Flat bottom: BottomGeomDepth must agree across all active cells. Land
   // (column with no active layers) is excluded. Tolerance 1e-6 m.
   VertCoord *DefVCoord = VertCoord::getDefault();
   Decomp *DefDecomp   = Decomp::getDefault();
   const I4 NCellsOwned = DefDecomp->NCellsOwned;
   Real LocalMin = std::numeric_limits<Real>::max();
   Real LocalMax = std::numeric_limits<Real>::lowest();
   bool FoundActive = false;
   for (I4 C = 0; C < NCellsOwned; C++) {
      const I4 KMin = DefVCoord->MinLayerCellH(C);
      const I4 KMax = DefVCoord->MaxLayerCellH(C);
      if (KMin > KMax)
         continue; // land cell
      const Real Depth = DefVCoord->BottomGeomDepthH(C);
      if (Depth == FillValueReal)
         continue;
      FoundActive    = true;
      LocalMin       = std::min(LocalMin, Depth);
      LocalMax       = std::max(LocalMax, Depth);
   }
   MPI_Comm Comm = MachEnv::getDefault()->getComm();
   // Combine "no active cells on this rank" with the global min/max by
   // contributing sentinel values that are ignored by the opposite reduction.
   const Real GlobalMin = globalMinVal(FoundActive ? LocalMin : Real(1.0e30), Comm);
   const Real GlobalMax = globalMaxVal(FoundActive ? LocalMax : Real(-1.0e30), Comm);
   if (GlobalMax > Real(1.0e30) || GlobalMin > GlobalMax) {
      LOG_WARN("Nonhydrostatic: no active cells found; skipping flat-bottom "
               "check");
      return;
   }
   if (GlobalMax - GlobalMin > Real(1.0e-6)) {
      ABORT_ERROR(
          "Nonhydrostatic: Phase 1 requires a flat bottom, but "
          "BottomGeomDepth varies from {} to {} m across the domain. "
          "Use a flat-bottom bathymetry for the nonhydrostatic capability.",
          GlobalMin, GlobalMax);
   }
}

} // end namespace OMEGA
