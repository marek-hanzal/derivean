// Cohesive 3-DOF rigid-plate algebraic multigrid K-cycle preconditioner driver (273 lines; see docs/credits.md: Notay
// & Vassilevski 2008; Baker et al. 2011): executes chunk-local symmetric Gauss-Seidel fine/L0 smoothers and 6-vector
// FPCG dot fusion.
#include "column-fracture/fn/RigidPlateMultigrid.hpp"

#include "column-fracture/fn/MembraneSolverOperators.hpp"
#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"
#include "column-fracture/fn/RigidPlateMultigridSmoothers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture {
namespace {

constexpr std::size_t krylovCycleMaximumDepth = 1U;

void runCoarseRigidPlateCycle(std::size_t levelIndex, const RigidPlateMultigridHierarchy& hierarchy,
                              const double* rightHandSideData, std::vector<double>& solutionInOut,
                              RigidPlateMultigridWorkspace& workspace, core::WorkQueue* workQueue,
                              bool preSmoothAlreadyComputed = false, bool deferPostSmoothToCaller = false) {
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
    const bool useChunkParallelGaussSeidel = level.aggregateCount >= detail::rigidPlateParallelAggregateThreshold;
    const std::uint32_t forwardGaussSeidelChunkSize =
        useChunkParallelGaussSeidel ? detail::computeDeterministicAggregateChunkSize(level.aggregateCount) : 0U;
    if (useChunkParallelGaussSeidel) {
        if (!preSmoothAlreadyComputed) {
            detail::smoothBlock3x3ChunkGaussSeidelPre(level, rightHandSideData, solutionInOut.data(), workQueue);
        }
    } else {
        detail::smoothBlock3x3SerialGaussSeidel(level, rightHandSideData, solutionInOut.data(), false, true);
    }

    // Fused residual & restriction to levelIndex + 1 (eliminates coarse Ax write/read traffic and diagonal multiplies).
    const RigidPlateMultigridLevel& nextLevel = hierarchy.coarseLevels[levelIndex + 1U];
    double* nextRightHandSide = workspace.levelRightHandSides[levelIndex + 1U].data();
    detail::restrictCoarseResidualToNextLevel(level, nextLevel.aggregateCount, rightHandSideData, solutionInOut.data(),
                                              nextRightHandSide, workQueue, true, forwardGaussSeidelChunkSize);

    auto& nextSolutionVector = workspace.levelSolutions[levelIndex + 1U];
    const std::size_t nextDimension = static_cast<std::size_t>(nextLevel.aggregateCount) * 3U;
    if (levelIndex >= krylovCycleMaximumDepth || levelIndex + 2U == hierarchy.coarseLevels.size()) {
        runCoarseRigidPlateCycle(levelIndex + 1U, hierarchy, nextRightHandSide, nextSolutionVector, workspace,
                                 workQueue);
    } else {
        // Notay & Vassilevski (2008, NLAA 15(5):473-487; docs/credits.md) 2-step Krylov K-cycle stabilizes rigid AMG.
        auto& primaryDirection = workspace.levelKrylovPrimaryDirection[levelIndex + 1U];
        auto& primaryAction = workspace.levelKrylovPrimaryAction[levelIndex + 1U];
        auto& krylovResidual = workspace.levelKrylovResidual[levelIndex + 1U];
        runCoarseRigidPlateCycle(levelIndex + 1U, hierarchy, nextRightHandSide, primaryDirection, workspace, workQueue);
        detail::applyBlock3x3MatrixVector(nextLevel, primaryDirection.data(), primaryAction.data(), workQueue);
        double primaryCurvature = 0.0;
        double primaryStep = 0.0;
        if (detail::evaluatePrimaryCoarseKrylovStep(nextDimension, primaryDirection.data(), primaryAction.data(),
                                                    nextRightHandSide, krylovResidual.data(), nextSolutionVector.data(),
                                                    primaryCurvature, primaryStep)) {
            auto& secondaryDirection = workspace.levelKrylovSecondaryDirection[levelIndex + 1U];
            auto& secondaryAction = workspace.levelKrylovSecondaryAction[levelIndex + 1U];
            runCoarseRigidPlateCycle(levelIndex + 1U, hierarchy, krylovResidual.data(), secondaryDirection, workspace,
                                     workQueue);
            detail::applyBlock3x3MatrixVector(nextLevel, secondaryDirection.data(), secondaryAction.data(), workQueue);
            detail::combineSecondaryCoarseKrylovStep(
                nextDimension, primaryCurvature, primaryStep, primaryDirection.data(), primaryAction.data(),
                krylovResidual.data(), secondaryDirection.data(), secondaryAction.data(), nextSolutionVector.data());
        }
    }

    detail::prolongateCoarseCorrectionToFineLevel(level, nextSolutionVector.data(), solutionInOut.data(), workQueue);
    if (deferPostSmoothToCaller) {
        return;
    }

    if (useChunkParallelGaussSeidel) {
        detail::smoothBlock3x3ChunkGaussSeidelPost(level, rightHandSideData, solutionInOut,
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
                                            std::span<const TangentVector2D* const> projectionActions,
                                            std::span<double> chunkProjectionSumsOut,
                                            bool finePreSmoothAlreadyComputed) {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;

    const std::uint32_t cellCount = hierarchy.fineCellCount;
    const auto* residualData = residual.data();
    auto* smoothedData = workspace.fineSmoothedSolution.data();

    if (!finePreSmoothAlreadyComputed) {
        detail::dispatchCellChunks(
            cellCount, workQueue, [&](std::size_t, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
                for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    detail::relaxFineChunkForwardGaussSeidelNode(membraneWorkspace, beginCell, cellIndex,
                                                                 residualData[cellIndex].east,
                                                                 residualData[cellIndex].north, smoothedData);
                }
            });
    }

    const auto* coarseFrames = membraneWorkspace.geometry->coarseTangentFrames.data();
    double* firstLevelRightHandSide = workspace.levelRightHandSides.front().data();
    auto& firstLevelSolution = workspace.levelSolutions.front();
    const auto& firstLevel = hierarchy.coarseLevels.front();
    const bool hasMultipleCoarseLevels = hierarchy.coarseLevels.size() > 1U;
    const bool useChunkParallelFirstLevelGaussSeidel =
        firstLevel.aggregateCount >= detail::rigidPlateParallelAggregateThreshold;
    const bool fuseFirstLevelForwardGaussSeidel = hasMultipleCoarseLevels && useChunkParallelFirstLevelGaussSeidel;
    detail::restrictFineResidualToFirstLevel(
        membraneWorkspace, hierarchy, residualData, smoothedData, firstLevelRightHandSide,
        fuseFirstLevelForwardGaussSeidel ? firstLevelSolution.data() : nullptr, workQueue);

    runCoarseRigidPlateCycle(0U, hierarchy, firstLevelRightHandSide, firstLevelSolution, workspace, workQueue,
                             fuseFirstLevelForwardGaussSeidel, hasMultipleCoarseLevels);

    if (hasMultipleCoarseLevels) {
        detail::smoothFirstLevelPostAndProlongateToFine(membraneWorkspace, hierarchy, firstLevelRightHandSide,
                                                        useChunkParallelFirstLevelGaussSeidel,
                                                        firstLevelSolution.data(), smoothedData, workQueue);
    } else {
        const double* eulerVectors = firstLevelSolution.data();
        const std::uint32_t firstLevelCount = firstLevel.aggregateCount;
        detail::dispatchAggregateChunks(
            firstLevelCount, detail::rigidPlateParallelDispatchAggregateThreshold, workQueue,
            [&](std::uint32_t beginAggregate, std::uint32_t endAggregate) noexcept {
                for (std::uint32_t aggregateIndex = beginAggregate; aggregateIndex < endAggregate; ++aggregateIndex) {
                    const std::size_t base = static_cast<std::size_t>(aggregateIndex) * 3U;
                    detail::prolongateAggregateEulerToFineCells(hierarchy, coarseFrames, aggregateIndex,
                                                                eulerVectors[base + 0U], eulerVectors[base + 1U],
                                                                eulerVectors[base + 2U], smoothedData);
                }
            });
    }

    auto* outputData = preconditionedOut.data();
    const std::size_t expectedChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, detail::computeMembraneSolverChunkSize(cellCount));
    const std::size_t projectionCount =
        std::min(projectionActions.size(), RigidPlateMultigridWorkspace::flexibleKrylovHistoryCapacity);
    const bool accumulateProjections =
        (projectionCount > 0U) && (chunkProjectionSumsOut.size() >= projectionCount * expectedChunkCount);
    detail::dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
            const auto evaluatePreconditionedPair = [&](std::uint32_t cellIndex) noexcept {
                return detail::relaxFineChunkBackwardGaussSeidelNodePair(membraneWorkspace, endCell, cellIndex,
                                                                         residualData, smoothedData, outputData);
            };

            if (!accumulateProjections) {
                for (std::uint32_t cellIndex = endCell; cellIndex-- > beginCell;) {
                    static_cast<void>(evaluatePreconditionedPair(cellIndex));
                }
                return;
            }

            if (projectionCount == RigidPlateMultigridWorkspace::flexibleKrylovHistoryCapacity) {
                const TangentVector2D* action0 = projectionActions[0U];
                const TangentVector2D* action1 = projectionActions[1U];
                const TangentVector2D* action2 = projectionActions[2U];
                const TangentVector2D* action3 = projectionActions[3U];
                const TangentVector2D* action4 = projectionActions[4U];
                const TangentVector2D* action5 = projectionActions[5U];
                auto sum0 = highway::Zero(doublePairTag);
                auto error0 = highway::Zero(doublePairTag);
                auto sum1 = highway::Zero(doublePairTag);
                auto error1 = highway::Zero(doublePairTag);
                auto sum2 = highway::Zero(doublePairTag);
                auto error2 = highway::Zero(doublePairTag);
                auto sum3 = highway::Zero(doublePairTag);
                auto error3 = highway::Zero(doublePairTag);
                auto sum4 = highway::Zero(doublePairTag);
                auto error4 = highway::Zero(doublePairTag);
                auto sum5 = highway::Zero(doublePairTag);
                auto error5 = highway::Zero(doublePairTag);
                for (std::uint32_t cellIndex = endCell; cellIndex-- > beginCell;) {
                    const auto preconditionedPair = evaluatePreconditionedPair(cellIndex);
                    detail::accumulateSimdTwoSumPair(
                        doublePairTag,
                        highway::Mul(preconditionedPair, highway::LoadU(doublePairTag, &action0[cellIndex].east)), sum0,
                        error0);
                    detail::accumulateSimdTwoSumPair(
                        doublePairTag,
                        highway::Mul(preconditionedPair, highway::LoadU(doublePairTag, &action1[cellIndex].east)), sum1,
                        error1);
                    detail::accumulateSimdTwoSumPair(
                        doublePairTag,
                        highway::Mul(preconditionedPair, highway::LoadU(doublePairTag, &action2[cellIndex].east)), sum2,
                        error2);
                    detail::accumulateSimdTwoSumPair(
                        doublePairTag,
                        highway::Mul(preconditionedPair, highway::LoadU(doublePairTag, &action3[cellIndex].east)), sum3,
                        error3);
                    detail::accumulateSimdTwoSumPair(
                        doublePairTag,
                        highway::Mul(preconditionedPair, highway::LoadU(doublePairTag, &action4[cellIndex].east)), sum4,
                        error4);
                    detail::accumulateSimdTwoSumPair(
                        doublePairTag,
                        highway::Mul(preconditionedPair, highway::LoadU(doublePairTag, &action5[cellIndex].east)), sum5,
                        error5);
                }
                chunkProjectionSumsOut[0U * expectedChunkCount + chunkIndex] =
                    detail::reduceSimdTwoSumPair(doublePairTag, sum0, error0);
                chunkProjectionSumsOut[1U * expectedChunkCount + chunkIndex] =
                    detail::reduceSimdTwoSumPair(doublePairTag, sum1, error1);
                chunkProjectionSumsOut[2U * expectedChunkCount + chunkIndex] =
                    detail::reduceSimdTwoSumPair(doublePairTag, sum2, error2);
                chunkProjectionSumsOut[3U * expectedChunkCount + chunkIndex] =
                    detail::reduceSimdTwoSumPair(doublePairTag, sum3, error3);
                chunkProjectionSumsOut[4U * expectedChunkCount + chunkIndex] =
                    detail::reduceSimdTwoSumPair(doublePairTag, sum4, error4);
                chunkProjectionSumsOut[5U * expectedChunkCount + chunkIndex] =
                    detail::reduceSimdTwoSumPair(doublePairTag, sum5, error5);
                return;
            }

            using PairVector = decltype(highway::Zero(doublePairTag));
            std::array<PairVector, RigidPlateMultigridWorkspace::flexibleKrylovHistoryCapacity> projectionSums{};
            std::array<PairVector, RigidPlateMultigridWorkspace::flexibleKrylovHistoryCapacity> projectionErrors{};
            for (std::size_t historyIndex = 0U; historyIndex < projectionCount; ++historyIndex) {
                projectionSums[historyIndex] = highway::Zero(doublePairTag);
                projectionErrors[historyIndex] = highway::Zero(doublePairTag);
            }
            for (std::uint32_t cellIndex = endCell; cellIndex-- > beginCell;) {
                const auto preconditionedPair = evaluatePreconditionedPair(cellIndex);
                for (std::size_t historyIndex = 0U; historyIndex < projectionCount; ++historyIndex) {
                    const auto actionPair =
                        highway::LoadU(doublePairTag, &projectionActions[historyIndex][cellIndex].east);
                    detail::accumulateSimdTwoSumPair(doublePairTag, highway::Mul(preconditionedPair, actionPair),
                                                     projectionSums[historyIndex], projectionErrors[historyIndex]);
                }
            }
            for (std::size_t historyIndex = 0U; historyIndex < projectionCount; ++historyIndex) {
                chunkProjectionSumsOut[historyIndex * expectedChunkCount + chunkIndex] = detail::reduceSimdTwoSumPair(
                    doublePairTag, projectionSums[historyIndex], projectionErrors[historyIndex]);
            }
        });
}

} // namespace derivean::simulation::columnFracture
