#include "column-fracture/fn/RigidPlateMultigrid.hpp"

#include "column-fracture/fn/MembraneSolverOperators.hpp"
#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"
#include "column-fracture/fn/RigidPlateMultigridSmoothers.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture {
namespace {

constexpr double fineSmootherDampingFactor = 0.78;
constexpr double coarseJacobiDampingFactor = 0.72;
constexpr std::size_t krylovCycleMaximumDepth = 1U;

void runCoarseRigidPlateCycle(std::size_t levelIndex, const RigidPlateMultigridHierarchy& hierarchy,
                              const double* rightHandSideData, std::vector<double>& solutionInOut,
                              RigidPlateMultigridWorkspace& workspace, core::WorkQueue* workQueue) {
    const RigidPlateMultigridLevel& level = hierarchy.coarseLevels[levelIndex];
    const std::size_t scalarDimension = static_cast<std::size_t>(level.aggregateCount) * 3U;
    if (levelIndex + 1U == hierarchy.coarseLevels.size()) {
        if (hierarchy.hasCoarsestCholesky) {
            sphericalMultigrid::solveDenseCholesky(hierarchy.coarsestCholesky,
                                                   std::span<const double>(rightHandSideData, scalarDimension),
                                                   std::span<double>(solutionInOut.data(), scalarDimension));
            return;
        }
        detail::smoothBlock3x3SerialGaussSeidel(level, rightHandSideData, solutionInOut.data(), false, true);
        for (int sweep = 0; sweep < 5; ++sweep) {
            detail::smoothBlock3x3SerialGaussSeidel(level, rightHandSideData, solutionInOut.data(), false, false);
        }
        for (int sweep = 0; sweep < 6; ++sweep) {
            detail::smoothBlock3x3SerialGaussSeidel(level, rightHandSideData, solutionInOut.data(), true, false);
        }
        return;
    }

    // Smoother choice depends strictly on aggregateCount (never on workQueue) for exact 1T == NT bitwise parity.
    const bool useParallelBlockJacobi = level.aggregateCount >= detail::rigidPlateParallelAggregateThreshold;
    if (useParallelBlockJacobi) {
        detail::smoothBlock3x3JacobiPre(level, rightHandSideData, solutionInOut.data(), coarseJacobiDampingFactor,
                                        workQueue);
    } else {
        detail::smoothBlock3x3SerialGaussSeidel(level, rightHandSideData, solutionInOut.data(), false, true);
    }

    // Fused residual & restriction to levelIndex + 1 (eliminates coarse Ax write/read traffic and one queue barrier).
    const RigidPlateMultigridLevel& nextLevel = hierarchy.coarseLevels[levelIndex + 1U];
    double* nextRightHandSide = workspace.levelRightHandSides[levelIndex + 1U].data();
    detail::restrictCoarseResidualToNextLevel(level, nextLevel.aggregateCount, rightHandSideData, solutionInOut.data(),
                                              nextRightHandSide, workQueue);

    auto& nextSolutionVector = workspace.levelSolutions[levelIndex + 1U];
    const std::size_t nextDimension = static_cast<std::size_t>(nextLevel.aggregateCount) * 3U;
    if (levelIndex >= krylovCycleMaximumDepth || levelIndex + 2U == hierarchy.coarseLevels.size()) {
        runCoarseRigidPlateCycle(levelIndex + 1U, hierarchy, nextRightHandSide, nextSolutionVector, workspace,
                                 workQueue);
    } else {
        // Notay & Vassilevski (2008, NLAA 15(5):473-487; docs/credits.md) 2-step Krylov K-cycle stabilizes rigid AMG.
        auto& primaryDirection = workspace.levelKrylovPrimaryDirection[levelIndex + 1U];
        auto& primaryAction = workspace.levelKrylovPrimaryAction[levelIndex + 1U];
        runCoarseRigidPlateCycle(levelIndex + 1U, hierarchy, nextRightHandSide, primaryDirection, workspace, workQueue);
        detail::applyBlock3x3MatrixVector(nextLevel, primaryDirection.data(), primaryAction.data(), workQueue);
        double primaryCurvature = 0.0;
        double primaryProjection = 0.0;
        double rightHandSideNormSquared = 0.0;
        for (std::size_t index = 0U; index < nextDimension; ++index) {
            primaryCurvature += primaryDirection[index] * primaryAction[index];
            primaryProjection += primaryDirection[index] * nextRightHandSide[index];
            rightHandSideNormSquared += nextRightHandSide[index] * nextRightHandSide[index];
        }
        if (primaryCurvature > 1.0e-60) {
            const double primaryStep = primaryProjection / primaryCurvature;
            auto& krylovResidual = workspace.levelKrylovResidual[levelIndex + 1U];
            double residualNormSquared = 0.0;
            for (std::size_t index = 0U; index < nextDimension; ++index) {
                const double residualValue = nextRightHandSide[index] - primaryStep * primaryAction[index];
                krylovResidual[index] = residualValue;
                residualNormSquared += residualValue * residualValue;
            }
            if (residualNormSquared <= 0.0625 * rightHandSideNormSquared) {
                for (std::size_t index = 0U; index < nextDimension; ++index) {
                    nextSolutionVector[index] = primaryStep * primaryDirection[index];
                }
            } else {
                auto& secondaryDirection = workspace.levelKrylovSecondaryDirection[levelIndex + 1U];
                auto& secondaryAction = workspace.levelKrylovSecondaryAction[levelIndex + 1U];
                runCoarseRigidPlateCycle(levelIndex + 1U, hierarchy, krylovResidual.data(), secondaryDirection,
                                         workspace, workQueue);
                detail::applyBlock3x3MatrixVector(nextLevel, secondaryDirection.data(), secondaryAction.data(),
                                                  workQueue);
                double couplingCross = 0.0;
                double secondaryCurvature = 0.0;
                double secondaryProjection = 0.0;
                for (std::size_t index = 0U; index < nextDimension; ++index) {
                    couplingCross += secondaryDirection[index] * primaryAction[index];
                    secondaryCurvature += secondaryDirection[index] * secondaryAction[index];
                    secondaryProjection += secondaryDirection[index] * krylovResidual[index];
                }
                const double schurCurvature = secondaryCurvature - (couplingCross * couplingCross) / primaryCurvature;
                if (secondaryCurvature > 1.0e-60 && schurCurvature > 1.0e-12 * secondaryCurvature &&
                    schurCurvature > 1.0e-60 && std::isfinite(schurCurvature)) {
                    const double secondaryWeight = secondaryProjection / schurCurvature;
                    const double adjustedPrimaryWeight =
                        primaryStep - (couplingCross / primaryCurvature) * secondaryWeight;
                    for (std::size_t index = 0U; index < nextDimension; ++index) {
                        nextSolutionVector[index] = adjustedPrimaryWeight * primaryDirection[index] +
                                                    secondaryWeight * secondaryDirection[index];
                    }
                } else {
                    for (std::size_t index = 0U; index < nextDimension; ++index) {
                        nextSolutionVector[index] = primaryStep * primaryDirection[index];
                    }
                }
            }
        } else {
            std::ranges::fill(nextSolutionVector, 0.0);
        }
    }

    detail::prolongateCoarseCorrectionToFineLevel(level, nextSolutionVector.data(), solutionInOut.data(), workQueue);

    if (useParallelBlockJacobi) {
        detail::smoothBlock3x3JacobiPost(level, rightHandSideData, coarseJacobiDampingFactor, solutionInOut,
                                         workspace.levelSmootherScratch[levelIndex], workQueue);
    } else {
        detail::smoothBlock3x3SerialGaussSeidel(level, rightHandSideData, solutionInOut.data(), true, false);
    }
}

} // namespace

void applyRigidPlateMultigridPreconditioner(const MembraneSolverWorkspace& membraneWorkspace,
                                            const RigidPlateMultigridHierarchy& hierarchy,
                                            std::span<const TangentVector2D> residual,
                                            std::span<TangentVector2D> preconditionedOut,
                                            RigidPlateMultigridWorkspace& workspace, core::WorkQueue* workQueue,
                                            std::span<const TangentVector2D> projectionAction,
                                            std::span<double> chunkProjectionSumsOut) {
    const std::uint32_t cellCount = hierarchy.fineCellCount;
    const auto* inverseDiagonals = membraneWorkspace.inverseBlocks.data();
    const auto* residualData = residual.data();
    auto* smoothedData = workspace.fineSmoothedSolution.data();

    detail::dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto& inverse = inverseDiagonals[cellIndex];
                const double residualEast = residualData[cellIndex].east;
                const double residualNorth = residualData[cellIndex].north;
                smoothedData[cellIndex] = TangentVector2D{
                    .east = fineSmootherDampingFactor *
                            (inverse.eastEast * residualEast + inverse.eastNorth * residualNorth),
                    .north = fineSmootherDampingFactor *
                             (inverse.eastNorth * residualEast + inverse.northNorth * residualNorth),
                };
            }
        });

    const auto* coarseFrames = membraneWorkspace.geometry->coarseTangentFrames.data();
    double* firstLevelRightHandSide = workspace.levelRightHandSides.front().data();
    detail::restrictFineResidualToFirstLevel(membraneWorkspace, hierarchy, residualData, smoothedData,
                                             firstLevelRightHandSide, workQueue);

    auto& firstLevelSolution = workspace.levelSolutions.front();
    runCoarseRigidPlateCycle(0U, hierarchy, firstLevelRightHandSide, firstLevelSolution, workspace, workQueue);

    const double* eulerVectors = firstLevelSolution.data();
    const std::uint32_t* aggregateByCell = hierarchy.fineCellToFirstLevelAggregate.data();
    detail::dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const std::size_t base = static_cast<std::size_t>(aggregateByCell[cellIndex]) * 3U;
                const double eulerX = eulerVectors[base + 0U];
                const double eulerY = eulerVectors[base + 1U];
                const double eulerZ = eulerVectors[base + 2U];
                const auto& frame = coarseFrames[cellIndex];
                smoothedData[cellIndex].east += eulerX * static_cast<double>(frame.northX) +
                                                eulerY * static_cast<double>(frame.northY) +
                                                eulerZ * static_cast<double>(frame.northZ);
                smoothedData[cellIndex].north -= eulerX * static_cast<double>(frame.eastX) +
                                                 eulerY * static_cast<double>(frame.eastY) +
                                                 eulerZ * static_cast<double>(frame.eastZ);
            }
        });

    auto* outputData = preconditionedOut.data();
    const std::size_t expectedChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, detail::computeMembraneSolverChunkSize(cellCount));
    const bool accumulateProjection =
        (projectionAction.size() == cellCount) && (chunkProjectionSumsOut.size() >= expectedChunkCount);
    const TangentVector2D* actionData = accumulateProjection ? projectionAction.data() : nullptr;
    detail::dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
            world::CompensatedSum localProjection{};
            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                double actionEast = 0.0;
                double actionNorth = 0.0;
                detail::computeFineTangentAction(membraneWorkspace, smoothedData, cellIndex, actionEast, actionNorth);
                const double residualEast = residualData[cellIndex].east - actionEast;
                const double residualNorth = residualData[cellIndex].north - actionNorth;
                const auto& inverse = inverseDiagonals[cellIndex];
                const double preconditionedEast =
                    smoothedData[cellIndex].east +
                    fineSmootherDampingFactor * (inverse.eastEast * residualEast + inverse.eastNorth * residualNorth);
                const double preconditionedNorth =
                    smoothedData[cellIndex].north +
                    fineSmootherDampingFactor * (inverse.eastNorth * residualEast + inverse.northNorth * residualNorth);
                outputData[cellIndex] = TangentVector2D{.east = preconditionedEast, .north = preconditionedNorth};
                if (actionData != nullptr) {
                    const auto actionVector = actionData[cellIndex];
                    world::accumulate(localProjection, preconditionedEast * actionVector.east +
                                                           preconditionedNorth * actionVector.north);
                }
            }
            if (actionData != nullptr) {
                chunkProjectionSumsOut[chunkIndex] = world::combined(localProjection);
            }
        });
}

} // namespace derivean::simulation::columnFracture
