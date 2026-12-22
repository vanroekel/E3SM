#include "Config.h"
#include "Decomp.h"
#include "Dimension.h"
#include "Field.h"
#include "Halo.h"
#include "HorzMesh.h"
#include "IO.h"
#include "IOStream.h"
#include "MachEnv.h"
#include "MathUtils.h"
#include "Nonhydrostatic.h"
#include "OceanTestCommon.h"
#include "Pacer.h"
#include "Reductions.h"
#include "TimeMgr.h"
#include "VertCoord.h"
#include "mpi.h"

using namespace OMEGA;

void initTest() {
   MachEnv::init(MPI_COMM_WORLD);
   MachEnv *Env = MachEnv::getDefault();
   initLogging(Env);

   Config("Omega");
   Config::readAll("omega.yml");

   IO::init(Env->getComm());
   Decomp::init("OmegaPlanarMesh.nc");
   Halo::init();

   Calendar::init("No Leap");
   TimeInstant StartTime(0, 1, 1, 0, 0, 0.0);
   TimeInterval TimeStep(1, TimeUnits::Hours);
   Clock ModelClockTmp(StartTime, TimeStep);
   Clock *ModelClock = &ModelClockTmp;
   Field::init(ModelClock);
   IOStream::init(ModelClock);
   HorzMesh::init(ModelClock);
   VertCoord::init(false, 15);
}

void finalizeTest() {
   IOStream::finalize();
   VertCoord::clear();
   HorzMesh::clear();
   Field::clear();
   Dimension::clear();
   Halo::clear();
   Decomp::clear();
   MachEnv::removeAll();
}

Real weightedDot(const Array2DReal &A, const Array2DReal &B) {
   HorzMesh *Mesh    = HorzMesh::getDefault();
   VertCoord *VCoord = VertCoord::getDefault();
   Real LocalSum     = 0;
   OMEGA_SCOPE(LocArea, Mesh->AreaCell);
   OMEGA_SCOPE(LocMin, VCoord->MinLayerCell);
   OMEGA_SCOPE(LocMax, VCoord->MaxLayerCell);
   OMEGA_SCOPE(LocA, A);
   OMEGA_SCOPE(LocB, B);
   parallelReduce(
       {Mesh->NCellsOwned, VCoord->NVertLayers},
       KOKKOS_LAMBDA(int ICell, int K, Real &Accum) {
          if (K >= LocMin(ICell) && K <= LocMax(ICell))
             Accum += LocArea(ICell) * LocA(ICell, K) * LocB(ICell, K);
       },
       Kokkos::Sum<Real>(LocalSum));
   return globalSum(LocalSum, MachEnv::getDefault()->getComm());
}

int testPoissonOperator() {
   HorzMesh *Mesh       = HorzMesh::getDefault();
   VertCoord *VCoord    = VertCoord::getDefault();
   const I4 NCellsSize  = Mesh->NCellsSize;
   const I4 NCellsOwned = Mesh->NCellsOwned;
   const I4 NVertLayers = VCoord->NVertLayers;

   parallelFor(
       {NCellsSize, NVertLayers}, KOKKOS_LAMBDA(int ICell, int K) {
          VCoord->RefPseudoThickness(ICell, K) = 10;
       });
   Halo::getDefault()->exchangeFullArrayHalo(VCoord->RefPseudoThickness,
                                             OnCell);
   Nonhydrostatic::initPoisson(VCoord->RefPseudoThickness, 1.0_Real);

   Array2DReal X1("PoissonTestX1", NCellsSize, NVertLayers);
   Array2DReal X2("PoissonTestX2", NCellsSize, NVertLayers);
   Array2DReal AX1("PoissonTestAX1", NCellsOwned, NVertLayers);
   Array2DReal AX2("PoissonTestAX2", NCellsOwned, NVertLayers);

   parallelFor(
       {NCellsSize, NVertLayers}, KOKKOS_LAMBDA(int ICell, int K) {
          X1(ICell, K) = 0.1 * (1 + ((ICell + 3 * K) % 11));
          X2(ICell, K) = 0.2 * (1 + ((ICell + 5 * K) % 7));
       });

   Nonhydrostatic::applyPoissonOperator(X1, AX1);
   Nonhydrostatic::applyPoissonOperator(X2, AX2);

   const Real Left  = weightedDot(AX1, X2);
   const Real Right = weightedDot(AX2, X1);
   if (Math::abs(Left - Right) > 1.0e-10) {
      LOG_ERROR("NonhydrostaticPoisson: symmetry FAIL, lhs {}, rhs {}", Left,
                Right);
      return 1;
   }

   Array2DReal Constant("PoissonTestConstant", NCellsSize, NVertLayers);
   deepCopy(Constant, 1);
   Array2DReal AConstant("PoissonTestAConstant", NCellsOwned, NVertLayers);
   Nonhydrostatic::applyPoissonOperator(Constant, AConstant);
   Real ConstantNorm;
   parallelReduce(
       {NCellsOwned, NVertLayers},
       KOKKOS_LAMBDA(int ICell, int K, Real &Accum) {
          Accum = Math::max(Accum, Math::abs(AConstant(ICell, K)));
       },
       Kokkos::Max<Real>(ConstantNorm));
   if (ConstantNorm > 1.0e-12) {
      LOG_ERROR("NonhydrostaticPoisson: constant null vector FAIL");
      return 1;
   }

   Array2DReal Exact("PoissonTestExact", NCellsSize, NVertLayers);
   Array2DReal RHS("PoissonTestRHS", NCellsOwned, NVertLayers);
   parallelFor(
       {NCellsSize, NVertLayers}, KOKKOS_LAMBDA(int ICell, int K) {
          Exact(ICell, K) = 0.25 * Math::sin(0.05 * ICell) * (1 + K);
       });
   Nonhydrostatic::applyPoissonOperator(Exact, RHS);

   Array2DReal Solution("PoissonTestSolution", NCellsSize, NVertLayers);
   deepCopy(Solution, 0);
   const Real Residual =
       Nonhydrostatic::solvePoisson(Solution, RHS, 1.0e-10, 1000);
   if (Residual > 1.0e-8) {
      LOG_ERROR("NonhydrostaticPoisson: PCG convergence FAIL, residual {}",
                Residual);
      return 1;
   }

   Array2DReal NormalVelocity("ProjectionTestNormalVelocity", Mesh->NEdgesSize,
                              NVertLayers);
   Array2DReal VertVelocity("ProjectionTestVertVelocity", NCellsSize,
                            NVertLayers + 1);
   Array2DReal Pressure("ProjectionTestPressure", NCellsSize, NVertLayers);
   parallelFor(
       {Mesh->NEdgesSize, NVertLayers}, KOKKOS_LAMBDA(int IEdge, int K) {
          NormalVelocity(IEdge, K) = 0.1 * Math::sin(0.13 * IEdge + 0.17 * K);
       });
   deepCopy(VertVelocity, 0);
   deepCopy(Pressure, 0);
   Halo::getDefault()->exchangeFullArrayHalo(NormalVelocity, OnEdge);
   const Real ProjectionResidual = Nonhydrostatic::project(
       NormalVelocity, VertVelocity, Pressure, 1.0, 1.0e-9, 1000);
   if (ProjectionResidual > 1.0e-8) {
      LOG_ERROR("NonhydrostaticPoisson: projection residual FAIL, residual {}",
                ProjectionResidual);
      return 1;
   }

   LOG_INFO("NonhydrostaticPoisson: symmetry, null-space, PCG, and projection "
            "PASS");
   return 0;
}

int main(int argc, char *argv[]) {
   MPI_Init(&argc, &argv);
   Kokkos::initialize(argc, argv);
   Pacer::initialize(MPI_COMM_WORLD);
   Pacer::setPrefix("Omega:");

   initTest();
   int RetVal = testPoissonOperator();
   Nonhydrostatic::clearPoisson();
   finalizeTest();

   Pacer::finalize();
   Kokkos::finalize();
   MPI_Barrier(MPI_COMM_WORLD);
   MPI_Finalize();
   return RetVal;
}
