#include "column-fracture/fn/MembraneSolverOperators.hpp"

#include "column-fracture/fn/RigidPlateMultigrid.hpp"
#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture::detail {
namespace {

inline void storeResidualPreSmoothAndAccumulateNorm(std::uint32_t cellIndex, double residualEast, double residualNorth,
                                                    const SymmetricBlock2x2* inverseDiagonals,
                                                    TangentVector2D* residualData, TangentVector2D* fineSmoothedData,
                                                    world::CompensatedSum& localResidualInOut) noexcept {
    residualData[cellIndex] = TangentVector2D{.east = residualEast, .north = residualNorth};
    const auto& inverse = inverseDiagonals[cellIndex];
    fineSmoothedData[cellIndex] = TangentVector2D{
        .east =
            rigidPlateFineSmootherDampingFactor * (inverse.eastEast * residualEast + inverse.eastNorth * residualNorth),
        .north = rigidPlateFineSmootherDampingFactor *
                 (inverse.eastNorth * residualEast + inverse.northNorth * residualNorth),
    };
    world::accumulate(localResidualInOut, residualEast * residualEast + residualNorth * residualNorth);
}

} // namespace

// Truncated Flexible Preconditioned Conjugate Gradient FPCG(1) (Notay 2000, SIAM J. Sci. Comput. 22(4):1444-1460;
// docs/credits.md) paired with the nonlinear K-cycle 3-DOF rigid-body algebraic multigrid preconditioner. Fuses
// (z . A d_{k-1}) into the fine post-smooth sweep and uses deterministic fixed-size chunk reductions for exact
// 1T == NT bitwise parity.
MembraneSolveReport solveFlexibleMembraneWithRigidPlateMultigrid(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t maximumIterations, double relativeTolerance,
    double rightHandSideNormSquared, MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t chunkCount = workspace.chunkResidualSums.size();
    auto& multigridWorkspace = workspace.rigidPlateMultigridWorkspace;
    constexpr std::size_t ringCapacity = RigidPlateMultigridWorkspace::flexibleKrylovRingCapacity;
    static_assert(RigidPlateMultigridWorkspace::flexibleKrylovHistoryCapacity == 1U && ringCapacity == 2U);

    for (std::size_t ringSlot = 0U; ringSlot < ringCapacity; ++ringSlot) {
        multigridWorkspace.flexibleDirections[ringSlot].resize(cellCount);
        multigridWorkspace.flexibleActions[ringSlot].resize(cellCount);
    }
    multigridWorkspace.chunkProjectionScratch.resize(chunkCount);

    const auto* inverseDiagonals = workspace.inverseBlocks.data();
    auto* residualData = workspace.residual.data();
    auto* fineSmoothedData = multigridWorkspace.fineSmoothedSolution.data();

    (void)applyCompactTangentOperatorAndDot(grid, workspace, workspace.solution, workspace.action,
                                            workspace.chunkResidualSums, workQueue);
    dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
            world::CompensatedSum localResidual{};
            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double residualEast = residualData[cellIndex].east - workspace.action[cellIndex].east;
                const double residualNorth = residualData[cellIndex].north - workspace.action[cellIndex].north;
                storeResidualPreSmoothAndAccumulateNorm(cellIndex, residualEast, residualNorth, inverseDiagonals,
                                                        residualData, fineSmoothedData, localResidual);
            }
            workspace.chunkResidualSums[chunkIndex] = world::combined(localResidual);
        });

    double residualNormSquared = sumChunkReductions(workspace.chunkResidualSums);
    const double toleranceSquared = relativeTolerance * relativeTolerance * rightHandSideNormSquared;
    std::uint32_t completedIterations = 0U;
    if (residualNormSquared <= toleranceSquared) {
        return MembraneSolveReport{
            .iterations = 0U,
            .relativeResidual = std::sqrt(residualNormSquared / rightHandSideNormSquared),
        };
    }

    bool hasPreviousDirection = false;
    std::size_t previousSlot = 0U;
    double previousCurvature = 0.0;

    for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
        const std::size_t currentSlot = hasPreviousDirection ? (1U - previousSlot) : 0U;
        auto& searchDirection = multigridWorkspace.flexibleDirections[currentSlot];
        auto& searchAction = multigridWorkspace.flexibleActions[currentSlot];

        const std::span<const TangentVector2D> previousActionSpan =
            hasPreviousDirection ? std::span<const TangentVector2D>(multigridWorkspace.flexibleActions[previousSlot])
                                 : std::span<const TangentVector2D>{};
        const std::span<double> projectionChunks =
            hasPreviousDirection ? std::span<double>(multigridWorkspace.chunkProjectionScratch) : std::span<double>{};
        applyRigidPlateMultigridPreconditioner(workspace, workspace.rigidPlateMultigridHierarchy, workspace.residual,
                                               workspace.preconditioned, multigridWorkspace, workQueue,
                                               previousActionSpan, projectionChunks, true);

        const double orthogonalizationWeight =
            hasPreviousDirection ? (sumChunkReductions(multigridWorkspace.chunkProjectionScratch) / previousCurvature)
                                 : 0.0;
        const TangentVector2D* previousDirectionData =
            hasPreviousDirection ? multigridWorkspace.flexibleDirections[previousSlot].data() : nullptr;

        // Fused A-orthogonal direction update + (d . r) numerator reduction in one barrier.
        dispatchCellChunks(
            cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
                world::CompensatedSum localNumerator{};
                for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    double directionEast = workspace.preconditioned[cellIndex].east;
                    double directionNorth = workspace.preconditioned[cellIndex].north;
                    if (previousDirectionData != nullptr) {
                        const auto priorDirection = previousDirectionData[cellIndex];
                        directionEast -= orthogonalizationWeight * priorDirection.east;
                        directionNorth -= orthogonalizationWeight * priorDirection.north;
                    }
                    searchDirection[cellIndex] = TangentVector2D{.east = directionEast, .north = directionNorth};
                    const auto residualVector = workspace.residual[cellIndex];
                    world::accumulate(localNumerator,
                                      directionEast * residualVector.east + directionNorth * residualVector.north);
                }
                workspace.chunkRhoSums[chunkIndex] = world::combined(localNumerator);
            });
        const double directionResidualDot = sumChunkReductions(workspace.chunkRhoSums);
        const double denominator = applyCompactTangentOperatorAndDot(grid, workspace, searchDirection, searchAction,
                                                                     workspace.chunkResidualSums, workQueue);
        if (!(denominator > 1.0e-60)) {
            break;
        }
        const double stepAlpha = directionResidualDot / denominator;
        dispatchCellChunks(
            cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
                world::CompensatedSum localResidual{};
                for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    workspace.solution[cellIndex].east += stepAlpha * searchDirection[cellIndex].east;
                    workspace.solution[cellIndex].north += stepAlpha * searchDirection[cellIndex].north;
                    const double residualEast = residualData[cellIndex].east - stepAlpha * searchAction[cellIndex].east;
                    const double residualNorth =
                        residualData[cellIndex].north - stepAlpha * searchAction[cellIndex].north;
                    storeResidualPreSmoothAndAccumulateNorm(cellIndex, residualEast, residualNorth, inverseDiagonals,
                                                            residualData, fineSmoothedData, localResidual);
                }
                workspace.chunkResidualSums[chunkIndex] = world::combined(localResidual);
            });
        completedIterations = iteration + 1U;
        residualNormSquared = sumChunkReductions(workspace.chunkResidualSums);
        if (residualNormSquared <= toleranceSquared) {
            break;
        }

        hasPreviousDirection = true;
        previousSlot = currentSlot;
        previousCurvature = denominator;
    }

    return MembraneSolveReport{
        .iterations = completedIterations,
        .relativeResidual = std::sqrt(residualNormSquared / rightHandSideNormSquared),
    };
}

} // namespace derivean::simulation::columnFracture::detail
