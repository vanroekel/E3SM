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
#include "Halo.h"
#include "HorzMesh.h"
#include "Logging.h"
#include "MachEnv.h"
#include "Reductions.h"
#include "TimeStepper.h"
#include "TriDiagSolvers.h"
#include "VertCoord.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace OMEGA {

namespace {

HorzMesh *PoissonMesh    = nullptr;
VertCoord *PoissonVCoord = nullptr;
Halo *PoissonHalo        = nullptr;
Array2DReal PoissonPreG;
Array2DReal PoissonPreH;
Array2DReal PoissonJacobi;

R8 poissonDot(const Array2DReal &A, const Array2DReal &B) {
   Real LocalSum        = 0;
   const I4 NCellsOwned = PoissonMesh->NCellsOwned;
   const I4 NVertLayers = PoissonVCoord->NVertLayers;
   OMEGA_SCOPE(LocArea, PoissonMesh->AreaCell);
   OMEGA_SCOPE(LocMinLayer, PoissonVCoord->MinLayerCell);
   OMEGA_SCOPE(LocMaxLayer, PoissonVCoord->MaxLayerCell);
   OMEGA_SCOPE(LocA, A);
   OMEGA_SCOPE(LocB, B);
   parallelReduce(
       {NCellsOwned, NVertLayers},
       KOKKOS_LAMBDA(int ICell, int K, Real &Accum) {
          if (K >= LocMinLayer(ICell) && K <= LocMaxLayer(ICell)) {
             Accum += LocArea(ICell) * LocA(ICell, K) * LocB(ICell, K);
          }
       },
       Kokkos::Sum<Real>(LocalSum));
   return globalSum(LocalSum, MachEnv::getDefault()->getComm());
}

void poissonRemoveMean(Array2DReal &Field) {
   Real LocalNumerator   = 0;
   Real LocalDenominator = 0;
   const I4 NCellsOwned  = PoissonMesh->NCellsOwned;
   const I4 NVertLayers  = PoissonVCoord->NVertLayers;
   OMEGA_SCOPE(LocArea, PoissonMesh->AreaCell);
   OMEGA_SCOPE(LocMinLayer, PoissonVCoord->MinLayerCell);
   OMEGA_SCOPE(LocMaxLayer, PoissonVCoord->MaxLayerCell);
   OMEGA_SCOPE(LocField, Field);
   parallelReduce(
       {NCellsOwned, NVertLayers},
       KOKKOS_LAMBDA(int ICell, int K, Real &Accum) {
          if (K >= LocMinLayer(ICell) && K <= LocMaxLayer(ICell)) {
             Accum += LocArea(ICell) * LocField(ICell, K);
          }
       },
       Kokkos::Sum<Real>(LocalNumerator));
   parallelReduce(
       {NCellsOwned, NVertLayers},
       KOKKOS_LAMBDA(int ICell, int K, Real &Accum) {
          if (K >= LocMinLayer(ICell) && K <= LocMaxLayer(ICell)) {
             Accum += LocArea(ICell);
          }
       },
       Kokkos::Sum<Real>(LocalDenominator));

   MPI_Comm Comm          = MachEnv::getDefault()->getComm();
   const Real Numerator   = globalSum(LocalNumerator, Comm);
   const Real Denominator = globalSum(LocalDenominator, Comm);
   if (Denominator == 0)
      return;
   const Real Mean = Numerator / Denominator;
   parallelFor(
       {NCellsOwned, NVertLayers}, KOKKOS_LAMBDA(int ICell, int K) {
          if (K >= LocMinLayer(ICell) && K <= LocMaxLayer(ICell)) {
             LocField(ICell, K) -= Mean;
          }
       });
}

void poissonApplyPreconditioner(Array2DReal &Field,
                                const std::string &Preconditioner) {
   if (Preconditioner == "Jacobi") {
      const I4 NCellsOwned = PoissonMesh->NCellsOwned;
      const I4 NVertLayers = PoissonVCoord->NVertLayers;
      OMEGA_SCOPE(LocField, Field);
      OMEGA_SCOPE(LocDiag, PoissonJacobi);
      parallelFor(
          {NCellsOwned, NVertLayers}, KOKKOS_LAMBDA(int ICell, int K) {
             if (LocDiag(ICell, K) != 0)
                LocField(ICell, K) /= LocDiag(ICell, K);
          });
   } else {
      TriDiagDiffSolver::solve(PoissonPreG, PoissonPreH, Field);
   }
   poissonRemoveMean(Field);
}

} // end anonymous namespace

//------------------------------------------------------------------------------
void Nonhydrostatic::initPoisson() {

   PoissonMesh   = HorzMesh::getDefault();
   PoissonVCoord = VertCoord::getDefault();
   PoissonHalo   = Halo::getDefault();

   OMEGA_REQUIRE(PoissonMesh,
                 "Nonhydrostatic: Poisson operator requires a horizontal mesh");
   OMEGA_REQUIRE(
       PoissonVCoord,
       "Nonhydrostatic: Poisson operator requires vertical coordinate");
   OMEGA_REQUIRE(PoissonHalo,
                 "Nonhydrostatic: Poisson operator requires a halo exchanger");

   const I4 NCellsOwned = PoissonMesh->NCellsOwned;
   const I4 NVertLayers = PoissonVCoord->NVertLayers;
   PoissonPreG =
       Array2DReal("NonhydrostaticPoissonPreG", NCellsOwned, NVertLayers);
   PoissonPreH =
       Array2DReal("NonhydrostaticPoissonPreH", NCellsOwned, NVertLayers);
   PoissonJacobi =
       Array2DReal("NonhydrostaticPoissonJacobi", NCellsOwned, NVertLayers);

   OMEGA_SCOPE(LocPreG, PoissonPreG);
   OMEGA_SCOPE(LocPreH, PoissonPreH);
   OMEGA_SCOPE(LocJacobi, PoissonJacobi);
   OMEGA_SCOPE(LocRefPseudo, PoissonVCoord->RefPseudoThickness);
   OMEGA_SCOPE(LocMinLayer, PoissonVCoord->MinLayerCell);
   OMEGA_SCOPE(LocMaxLayer, PoissonVCoord->MaxLayerCell);
   OMEGA_SCOPE(LocArea, PoissonMesh->AreaCell);
   OMEGA_SCOPE(LocDvEdge, PoissonMesh->DvEdge);
   OMEGA_SCOPE(LocDcEdge, PoissonMesh->DcEdge);
   OMEGA_SCOPE(LocCellsOnEdge, PoissonMesh->CellsOnEdge);
   OMEGA_SCOPE(LocNEdgesOnCell, PoissonMesh->NEdgesOnCell);
   OMEGA_SCOPE(LocEdgesOnCell, PoissonMesh->EdgesOnCell);

   parallelFor(
       {NCellsOwned, NVertLayers}, KOKKOS_LAMBDA(int ICell, int K) {
          LocPreG(ICell, K)   = 0;
          LocPreH(ICell, K)   = 1;
          LocJacobi(ICell, K) = 0;

          if (K < LocMinLayer(ICell) || K > LocMaxLayer(ICell))
             return;

          Real HorizontalDiag = 0;
          for (int J = 0; J < LocNEdgesOnCell(ICell); ++J) {
             const int JEdge  = LocEdgesOnCell(ICell, J);
             const int JCell0 = LocCellsOnEdge(JEdge, 0);
             const int JCell1 = LocCellsOnEdge(JEdge, 1);
             if (JCell0 == ICell || JCell1 == ICell) {
                const int JOther = JCell0 == ICell ? JCell1 : JCell0;
                if (K >= LocMinLayer(JOther) && K <= LocMaxLayer(JOther)) {
                   const Real MeanPseudo =
                       Real(0.5) *
                       (LocRefPseudo(ICell, K) + LocRefPseudo(JOther, K));
                   if (LocDcEdge(JEdge) != 0) {
                      HorizontalDiag += LocDvEdge(JEdge) * MeanPseudo /
                                        LocDcEdge(JEdge) / LocArea(ICell);
                   }
                }
             }
          }

          LocPreH(ICell, K) = HorizontalDiag;

          if (K > 0 && K - 1 >= LocMinLayer(ICell) &&
              LocRefPseudo(ICell, K) != 0 && LocRefPseudo(ICell, K - 1) != 0) {
             const Real DZ = Real(0.5) * (LocRefPseudo(ICell, K) +
                                          LocRefPseudo(ICell, K - 1));
             if (DZ != 0)
                LocJacobi(ICell, K) += Real(1) / DZ;
          }
          if (K + 1 <= LocMaxLayer(ICell) && LocRefPseudo(ICell, K) != 0 &&
              LocRefPseudo(ICell, K + 1) != 0) {
             const Real DZ = Real(0.5) * (LocRefPseudo(ICell, K) +
                                          LocRefPseudo(ICell, K + 1));
             if (DZ != 0)
                LocJacobi(ICell, K) += Real(1) / DZ;
          }

          LocJacobi(ICell, K) += HorizontalDiag;

          if (K < LocMaxLayer(ICell)) {
             const Real DZ = Real(0.5) * (LocRefPseudo(ICell, K) +
                                          LocRefPseudo(ICell, K + 1));
             if (DZ != 0)
                LocPreG(ICell, K) = Real(1) / DZ;
          }
       });
}

void Nonhydrostatic::clearPoisson() {
   PoissonMesh   = nullptr;
   PoissonVCoord = nullptr;
   PoissonHalo   = nullptr;
   PoissonPreG   = Array2DReal();
   PoissonPreH   = Array2DReal();
   PoissonJacobi = Array2DReal();
}

//------------------------------------------------------------------------------
void Nonhydrostatic::applyPoissonOperator(Array2DReal &Pressure,
                                          Array2DReal &OperatorPressure) {

   OMEGA_REQUIRE(PoissonMesh && PoissonVCoord && PoissonHalo,
                 "Nonhydrostatic Poisson operator not initialized");

   PoissonHalo->exchangeFullArrayHalo(Pressure, OnCell);

   const I4 NCellsOwned = PoissonMesh->NCellsOwned;
   const I4 NVertLayers = PoissonVCoord->NVertLayers;
   deepCopy(OperatorPressure, 0);

   OMEGA_SCOPE(LocPressure, Pressure);
   OMEGA_SCOPE(LocOperator, OperatorPressure);
   OMEGA_SCOPE(LocRefPseudo, PoissonVCoord->RefPseudoThickness);
   OMEGA_SCOPE(LocMinLayer, PoissonVCoord->MinLayerCell);
   OMEGA_SCOPE(LocMaxLayer, PoissonVCoord->MaxLayerCell);
   OMEGA_SCOPE(LocArea, PoissonMesh->AreaCell);
   OMEGA_SCOPE(LocDvEdge, PoissonMesh->DvEdge);
   OMEGA_SCOPE(LocDcEdge, PoissonMesh->DcEdge);
   OMEGA_SCOPE(LocCellsOnEdge, PoissonMesh->CellsOnEdge);
   OMEGA_SCOPE(LocNEdgesOnCell, PoissonMesh->NEdgesOnCell);
   OMEGA_SCOPE(LocEdgesOnCell, PoissonMesh->EdgesOnCell);

   parallelFor(
       {NCellsOwned, NVertLayers}, KOKKOS_LAMBDA(int ICell, int K) {
          if (K < LocMinLayer(ICell) || K > LocMaxLayer(ICell)) {
             LocOperator(ICell, K) = LocPressure(ICell, K);
             return;
          }

          Real Result = 0;

          for (int J = 0; J < LocNEdgesOnCell(ICell); ++J) {
             const int JEdge  = LocEdgesOnCell(ICell, J);
             const int JCell0 = LocCellsOnEdge(JEdge, 0);
             const int JCell1 = LocCellsOnEdge(JEdge, 1);
             if (JCell0 == ICell || JCell1 == ICell) {
                const int JOther = JCell0 == ICell ? JCell1 : JCell0;
                if (K >= LocMinLayer(JOther) && K <= LocMaxLayer(JOther) &&
                    LocDcEdge(JEdge) != 0) {
                   const Real MeanPseudo =
                       Real(0.5) *
                       (LocRefPseudo(ICell, K) + LocRefPseudo(JOther, K));
                   const Real Coefficient = LocDvEdge(JEdge) * MeanPseudo /
                                            LocDcEdge(JEdge) / LocArea(ICell);
                   Result += Coefficient *
                             (LocPressure(ICell, K) - LocPressure(JOther, K));
                }
             }
          }

          if (K > LocMinLayer(ICell) && LocRefPseudo(ICell, K) != 0 &&
              LocRefPseudo(ICell, K - 1) != 0) {
             const Real DZ = Real(0.5) * (LocRefPseudo(ICell, K) +
                                          LocRefPseudo(ICell, K - 1));
             if (DZ != 0)
                Result +=
                    (LocPressure(ICell, K) - LocPressure(ICell, K - 1)) / DZ;
          }
          if (K < LocMaxLayer(ICell) && LocRefPseudo(ICell, K) != 0 &&
              LocRefPseudo(ICell, K + 1) != 0) {
             const Real DZ = Real(0.5) * (LocRefPseudo(ICell, K) +
                                          LocRefPseudo(ICell, K + 1));
             if (DZ != 0)
                Result +=
                    (LocPressure(ICell, K) - LocPressure(ICell, K + 1)) / DZ;
          }

          LocOperator(ICell, K) = Result;
       });
}

//------------------------------------------------------------------------------
Real Nonhydrostatic::solvePoisson(Array2DReal &Pressure,
                                  const Array2DReal &RightHandSide,
                                  Real AbsoluteTolerance,
                                  I4 MaximumIterations) {

   OMEGA_REQUIRE(PoissonMesh && PoissonVCoord,
                 "Nonhydrostatic Poisson solver not initialized");
   OMEGA_REQUIRE(AbsoluteTolerance > 0,
                 "Nonhydrostatic Poisson absolute tolerance must be positive");
   OMEGA_REQUIRE(MaximumIterations >= 1,
                 "Nonhydrostatic Poisson maximum iterations must be positive");

   const I4 NCellsOwned = PoissonMesh->NCellsOwned;
   const I4 NVertLayers = PoissonVCoord->NVertLayers;

   std::string Preconditioner = "ColumnTridiag";
   Error Err;
   Config *OmegaConfig = Config::getOmegaConfig();
   if (OmegaConfig != nullptr) {
      Config NHConfig("Nonhydrostatic");
      Err += OmegaConfig->get(NHConfig);
      if (Err.isSuccess()) {
         std::string ConfigPreconditioner = "ColumnTridiag";
         Err += NHConfig.get("Preconditioner", ConfigPreconditioner);
         if (Err.isSuccess())
            Preconditioner = ConfigPreconditioner;
      }
   }

   Array2DReal RHS("NonhydrostaticPoissonRHS", NCellsOwned, NVertLayers);
   deepCopy(RHS, RightHandSide);
   poissonRemoveMean(RHS);

   poissonRemoveMean(Pressure);

   Array2DReal Residual("NonhydrostaticPoissonResidual", NCellsOwned,
                        NVertLayers);
   Array2DReal PreconResidual("NonhydrostaticPoissonPreconResidual",
                              NCellsOwned, NVertLayers);
   Array2DReal Direction("NonhydrostaticPoissonDirection",
                         PoissonMesh->NCellsSize, NVertLayers);
   Array2DReal ADirection("NonhydrostaticPoissonADirection", NCellsOwned,
                          NVertLayers);

   applyPoissonOperator(Pressure, ADirection);

   OMEGA_SCOPE(LocRHS, RHS);
   OMEGA_SCOPE(LocResidual, Residual);
   OMEGA_SCOPE(LocADirection, ADirection);
   OMEGA_SCOPE(LocMinLayer, PoissonVCoord->MinLayerCell);
   OMEGA_SCOPE(LocMaxLayer, PoissonVCoord->MaxLayerCell);
   parallelFor(
       {NCellsOwned, NVertLayers}, KOKKOS_LAMBDA(int ICell, int K) {
          if (K >= LocMinLayer(ICell) && K <= LocMaxLayer(ICell))
             LocResidual(ICell, K) = LocRHS(ICell, K) - LocADirection(ICell, K);
          else
             LocResidual(ICell, K) = 0;
       });

   poissonRemoveMean(Residual);
   deepCopy(PreconResidual, Residual);
   poissonApplyPreconditioner(PreconResidual, Preconditioner);
   deepCopy(Direction, 0);
   parallelFor(
       {NCellsOwned, NVertLayers}, KOKKOS_LAMBDA(int ICell, int K) {
          Direction(ICell, K) = PreconResidual(ICell, K);
       });

   R8 RZ           = poissonDot(Residual, Direction);
   R8 ResidualNorm = std::sqrt(poissonDot(Residual, Residual));

   I4 Iteration = 0;
   while (ResidualNorm > AbsoluteTolerance && Iteration < MaximumIterations) {
      applyPoissonOperator(Direction, ADirection);
      poissonRemoveMean(ADirection);

      const R8 DirectionADirection = poissonDot(Direction, ADirection);
      if (DirectionADirection <= 0) {
         LOG_ERROR("Nonhydrostatic: conjugate-gradient denominator is "
                   "not positive");
         return ResidualNorm;
      }

      const Real Alpha = RZ / DirectionADirection;

      OMEGA_SCOPE(LocPressure, Pressure);
      OMEGA_SCOPE(LocDirection, Direction);
      OMEGA_SCOPE(LocResidual, Residual);
      OMEGA_SCOPE(LocADirection, ADirection);
      OMEGA_SCOPE(LocMinLayer, PoissonVCoord->MinLayerCell);
      OMEGA_SCOPE(LocMaxLayer, PoissonVCoord->MaxLayerCell);
      parallelFor(
          {NCellsOwned, NVertLayers}, KOKKOS_LAMBDA(int ICell, int K) {
             if (K >= LocMinLayer(ICell) && K <= LocMaxLayer(ICell)) {
                LocPressure(ICell, K) += Alpha * LocDirection(ICell, K);
                LocResidual(ICell, K) -= Alpha * LocADirection(ICell, K);
             }
          });

      poissonRemoveMean(Pressure);
      poissonRemoveMean(Residual);

      deepCopy(PreconResidual, Residual);
      poissonApplyPreconditioner(PreconResidual, Preconditioner);

      const R8 RZNew = poissonDot(Residual, PreconResidual);
      if (RZ == 0) {
         LOG_ERROR("Nonhydrostatic: conjugate-gradient breakdown");
         return ResidualNorm;
      }
      const Real Beta = RZNew / RZ;

      OMEGA_SCOPE(LocDirectionNext, Direction);
      OMEGA_SCOPE(LocPreconResidual, PreconResidual);
      OMEGA_SCOPE(LocMinLayer2, PoissonVCoord->MinLayerCell);
      OMEGA_SCOPE(LocMaxLayer2, PoissonVCoord->MaxLayerCell);
      parallelFor(
          {PoissonMesh->NCellsSize, NVertLayers},
          KOKKOS_LAMBDA(int ICell, int K) {
             if (ICell < PoissonMesh->NCellsOwned && K >= LocMinLayer2(ICell) &&
                 K <= LocMaxLayer2(ICell))
                LocDirectionNext(ICell, K) =
                    LocPreconResidual(ICell, K) + Beta * LocDirection(ICell, K);
             else
                LocDirectionNext(ICell, K) = 0;
          });

      RZ           = RZNew;
      ResidualNorm = std::sqrt(poissonDot(Residual, Residual));
      ++Iteration;
   }

   LOG_INFO("Nonhydrostatic: Poisson CG {} iterations, residual {}", Iteration,
            ResidualNorm);
   if (ResidualNorm > AbsoluteTolerance) {
      LOG_ERROR("Nonhydrostatic: Poisson CG did not converge: residual {}, "
                "tolerance {}",
                ResidualNorm, AbsoluteTolerance);
   }
   return ResidualNorm;
}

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

   const bool StepperIsNonhydro = TimeStepper::getDefault()->getType() ==
                                  TimeStepperType::NonhydrostaticAB2;

   // The two selectors must agree so that a run can never end up with a
   // nonhydrostatic stepper running unvalidated or a nonhydrostatic state
   // allocated without the stepper that uses it.
   if (Enable != StepperIsNonhydro) {
      ABORT_ERROR(
          "Nonhydrostatic configuration mismatch: Nonhydrostatic.Enable is "
          "{} but TimeIntegration selects {}. Set both consistently: either "
          "TimeIntegration: NonhydrostaticAB2 with Nonhydrostatic.Enable: "
          "true, or leave the default hydrostatic configuration.",
          Enable,
          StepperIsNonhydro ? "NonhydrostaticAB2" : "a hydrostatic stepper");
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
   if (EosInstance == nullptr || EosInstance->EosChoice != EosType::LinearEos) {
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
   CHECK_ERROR_ABORT(
       Err, "Nonhydrostatic: VerticalTracerFluxLimiterEnable not found");
   if (HorzLimiter || VertLimiter) {
      ABORT_ERROR(
          "Nonhydrostatic: tracer flux limiters are not implemented for the "
          "nonhydrostatic phase. Set both "
          "Advection.HorzTracerFluxLimiterEnable "
          "and Advection.VerticalTracerFluxLimiterEnable to false.");
   }

   // The surface pressure solver assumes a mass-conserving free-surface-free
   // configuration; surface thickness forcing is not supported in Phase 1.
   Config TendConfig("Tendencies");
   Err += OmegaConfig->get(TendConfig);
   CHECK_ERROR_ABORT(Err, "Nonhydrostatic: Tendencies group missing");
   bool SfcThicknessForcing = false;
   Err +=
       TendConfig.get("SfcThicknessForcingTendencyEnable", SfcThicknessForcing);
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
   Decomp *DefDecomp    = Decomp::getDefault();
   const I4 NCellsOwned = DefDecomp->NCellsOwned;
   Real LocalMin        = std::numeric_limits<Real>::max();
   Real LocalMax        = std::numeric_limits<Real>::lowest();
   bool FoundActive     = false;
   for (I4 C = 0; C < NCellsOwned; C++) {
      const I4 KMin = DefVCoord->MinLayerCellH(C);
      const I4 KMax = DefVCoord->MaxLayerCellH(C);
      if (KMin > KMax)
         continue; // land cell
      const Real Depth = DefVCoord->BottomGeomDepthH(C);
      if (Depth == FillValueReal)
         continue;
      FoundActive = true;
      LocalMin    = std::min(LocalMin, Depth);
      LocalMax    = std::max(LocalMax, Depth);
   }
   MPI_Comm Comm = MachEnv::getDefault()->getComm();
   // Combine "no active cells on this rank" with the global min/max by
   // contributing sentinel values that are ignored by the opposite reduction.
   const Real GlobalMin =
       globalMinVal(FoundActive ? LocalMin : Real(1.0e30), Comm);
   const Real GlobalMax =
       globalMaxVal(FoundActive ? LocalMax : Real(-1.0e30), Comm);
   if (GlobalMax > Real(1.0e30) || GlobalMin > GlobalMax) {
      LOG_WARN("Nonhydrostatic: no active cells found; skipping flat-bottom "
               "check");
      initPoisson();
      return;
   }
   if (GlobalMax - GlobalMin > Real(1.0e-6)) {
      ABORT_ERROR(
          "Nonhydrostatic: Phase 1 requires a flat bottom, but "
          "BottomGeomDepth varies from {} to {} m across the domain. "
          "Use a flat-bottom bathymetry for the nonhydrostatic capability.",
          GlobalMin, GlobalMax);
   }
   initPoisson();
}

} // end namespace OMEGA
