// Cohesive truncated Flexible Preconditioned Conjugate Gradient FPCG(6) membrane solver (256 lines; see
// docs/credits.md: Notay 2000; Baker et al. 2011): pairs the rigid-plate K-cycle preconditioner with Google Highway
// SIMD TwoSum inner products.
#include "column-fracture/fn/MembraneSolverOperators.hpp"

#include "column-fracture/fn/RigidPlateMultigrid.hpp"
#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"
#include "column-fracture/fn/RigidPlateMultigridSmoothers.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture::detail {
namespace {

template <class DoublePairTag, class DoublePairVector>
inline void storeResidualPreSmoothAndAccumulateTwoSum(const MembraneSolverWorkspace& workspace, std::uint32_t beginCell,
                                                      std::uint32_t cellIndex, DoublePairTag doublePairTag,
                                                      DoublePairVector residualPair, TangentVector2D* residualData,
                                                      TangentVector2D* fineSmoothedData,
                                                      DoublePairVector& residualSumInOut,
                                                      DoublePairVector& residualErrorInOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    highway::StoreU(residualPair, doublePairTag, &residualData[cellIndex].east);
    const double residualEast = highway::ExtractLane(residualPair, 0);
    const double residualNorth = highway::ExtractLane(residualPair, 1);
    relaxFineChunkForwardGaussSeidelNode(workspace, beginCell, cellIndex, residualEast, residualNorth,
                                         fineSmoothedData);
    accumulateSimdTwoSumPair(doublePairTag, highway::Mul(residualPair, residualPair), residualSumInOut,
                             residualErrorInOut);
}

} // namespace

// Truncated Flexible Preconditioned Conjugate Gradient FPCG(6) (Notay 2000, SIAM J. Sci. Comput. 22(4):1444-1460;
// docs/credits.md) paired with the nonlinear K-cycle 3-DOF rigid-body algebraic multigrid preconditioner. Fuses up to
// 6 (z . A d_j) inner products into the fine post-smooth sweep, uses Google Highway 2-wide double SIMD with Knuth
// TwoSum lane accumulation for direction orthogonalization and solution/residual updates, and maintains exact 1T == NT
// bitwise parity.
MembraneSolveReport solveFlexibleMembraneWithRigidPlateMultigrid(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t maximumIterations, double relativeTolerance,
    double rightHandSideNormSquared, MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;

    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t chunkCount = workspace.chunkResidualSums.size();
    auto& multigridWorkspace = workspace.rigidPlateMultigridWorkspace;
    constexpr std::size_t historyCapacity = RigidPlateMultigridWorkspace::flexibleKrylovHistoryCapacity;
    constexpr std::size_t ringCapacity = RigidPlateMultigridWorkspace::flexibleKrylovRingCapacity;
    static_assert(historyCapacity == 6U && ringCapacity == 7U);

    for (std::size_t ringSlot = 0U; ringSlot < ringCapacity; ++ringSlot) {
        multigridWorkspace.flexibleDirections[ringSlot].resize(cellCount);
        multigridWorkspace.flexibleActions[ringSlot].resize(cellCount);
    }
    multigridWorkspace.chunkProjectionScratch.resize(historyCapacity * chunkCount);

    const auto* actionData = workspace.action.data();
    auto* solutionData = workspace.solution.data();
    auto* residualData = workspace.residual.data();
    const auto* preconditionedData = workspace.preconditioned.data();
    auto* fineSmoothedData = multigridWorkspace.fineSmoothedSolution.data();

    (void)applyCompactTangentOperatorAndDot(grid, workspace, workspace.solution, workspace.action,
                                            workspace.chunkResidualSums, workQueue);
    dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
            auto sumPair = highway::Zero(doublePairTag);
            auto errorPair = highway::Zero(doublePairTag);
            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto residualPair = highway::Sub(highway::LoadU(doublePairTag, &residualData[cellIndex].east),
                                                       highway::LoadU(doublePairTag, &actionData[cellIndex].east));
                storeResidualPreSmoothAndAccumulateTwoSum(workspace, beginCell, cellIndex, doublePairTag, residualPair,
                                                          residualData, fineSmoothedData, sumPair, errorPair);
            }
            workspace.chunkResidualSums[chunkIndex] = reduceSimdTwoSumPair(doublePairTag, sumPair, errorPair);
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

    std::array<std::size_t, historyCapacity> activeHistorySlots{};
    std::size_t historyCount = 0U;
    std::size_t nextRingSlot = 0U;

    for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
        const std::size_t currentSlot = nextRingSlot;
        nextRingSlot = (nextRingSlot + 1U) % ringCapacity;
        auto& searchDirection = multigridWorkspace.flexibleDirections[currentSlot];
        auto& searchAction = multigridWorkspace.flexibleActions[currentSlot];
        auto* searchDirectionData = searchDirection.data();

        std::array<const TangentVector2D*, historyCapacity> historyActionPointers{};
        std::array<const TangentVector2D*, historyCapacity> historyDirectionPointers{};
        for (std::size_t historyIndex = 0U; historyIndex < historyCount; ++historyIndex) {
            const std::size_t slot = activeHistorySlots[historyIndex];
            historyActionPointers[historyIndex] = multigridWorkspace.flexibleActions[slot].data();
            historyDirectionPointers[historyIndex] = multigridWorkspace.flexibleDirections[slot].data();
        }
        const std::span<const TangentVector2D* const> projectionActionsSpan(historyActionPointers.data(), historyCount);
        const std::span<double> projectionChunksSpan(multigridWorkspace.chunkProjectionScratch.data(),
                                                     historyCount * chunkCount);
        applyRigidPlateMultigridPreconditioner(workspace, workspace.rigidPlateMultigridHierarchy, workspace.residual,
                                               workspace.preconditioned, multigridWorkspace, workQueue,
                                               projectionActionsSpan, projectionChunksSpan, true);

        std::array<double, historyCapacity> orthogonalizationWeights{};
        for (std::size_t historyIndex = 0U; historyIndex < historyCount; ++historyIndex) {
            const std::size_t slot = activeHistorySlots[historyIndex];
            const std::span<const double> slotChunkSums(
                multigridWorkspace.chunkProjectionScratch.data() + historyIndex * chunkCount, chunkCount);
            orthogonalizationWeights[historyIndex] =
                sumChunkReductions(slotChunkSums) / multigridWorkspace.flexibleCurvatures[slot];
        }

        // Fused A-orthogonal direction update across up to 6 history vectors + SIMD TwoSum (d . r) numerator reduction.
        dispatchCellChunks(
            cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
                auto numeratorSum = highway::Zero(doublePairTag);
                auto numeratorError = highway::Zero(doublePairTag);
                if (historyCount == historyCapacity) {
                    const TangentVector2D* direction0 = historyDirectionPointers[0U];
                    const TangentVector2D* direction1 = historyDirectionPointers[1U];
                    const TangentVector2D* direction2 = historyDirectionPointers[2U];
                    const TangentVector2D* direction3 = historyDirectionPointers[3U];
                    const TangentVector2D* direction4 = historyDirectionPointers[4U];
                    const TangentVector2D* direction5 = historyDirectionPointers[5U];
                    const auto weight0 = highway::Set(doublePairTag, orthogonalizationWeights[0U]);
                    const auto weight1 = highway::Set(doublePairTag, orthogonalizationWeights[1U]);
                    const auto weight2 = highway::Set(doublePairTag, orthogonalizationWeights[2U]);
                    const auto weight3 = highway::Set(doublePairTag, orthogonalizationWeights[3U]);
                    const auto weight4 = highway::Set(doublePairTag, orthogonalizationWeights[4U]);
                    const auto weight5 = highway::Set(doublePairTag, orthogonalizationWeights[5U]);
                    for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                        auto directionPair = highway::LoadU(doublePairTag, &preconditionedData[cellIndex].east);
                        directionPair = highway::NegMulAdd(
                            weight0, highway::LoadU(doublePairTag, &direction0[cellIndex].east), directionPair);
                        directionPair = highway::NegMulAdd(
                            weight1, highway::LoadU(doublePairTag, &direction1[cellIndex].east), directionPair);
                        directionPair = highway::NegMulAdd(
                            weight2, highway::LoadU(doublePairTag, &direction2[cellIndex].east), directionPair);
                        directionPair = highway::NegMulAdd(
                            weight3, highway::LoadU(doublePairTag, &direction3[cellIndex].east), directionPair);
                        directionPair = highway::NegMulAdd(
                            weight4, highway::LoadU(doublePairTag, &direction4[cellIndex].east), directionPair);
                        directionPair = highway::NegMulAdd(
                            weight5, highway::LoadU(doublePairTag, &direction5[cellIndex].east), directionPair);
                        highway::StoreU(directionPair, doublePairTag, &searchDirectionData[cellIndex].east);
                        const auto residualPair = highway::LoadU(doublePairTag, &residualData[cellIndex].east);
                        accumulateSimdTwoSumPair(doublePairTag, highway::Mul(directionPair, residualPair), numeratorSum,
                                                 numeratorError);
                    }
                } else {
                    for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                        auto directionPair = highway::LoadU(doublePairTag, &preconditionedData[cellIndex].east);
                        for (std::size_t historyIndex = 0U; historyIndex < historyCount; ++historyIndex) {
                            const auto priorPair =
                                highway::LoadU(doublePairTag, &historyDirectionPointers[historyIndex][cellIndex].east);
                            directionPair =
                                highway::NegMulAdd(highway::Set(doublePairTag, orthogonalizationWeights[historyIndex]),
                                                   priorPair, directionPair);
                        }
                        highway::StoreU(directionPair, doublePairTag, &searchDirectionData[cellIndex].east);
                        const auto residualPair = highway::LoadU(doublePairTag, &residualData[cellIndex].east);
                        accumulateSimdTwoSumPair(doublePairTag, highway::Mul(directionPair, residualPair), numeratorSum,
                                                 numeratorError);
                    }
                }
                workspace.chunkRhoSums[chunkIndex] = reduceSimdTwoSumPair(doublePairTag, numeratorSum, numeratorError);
            });
        double directionResidualDot = sumChunkReductions(workspace.chunkRhoSums);
        if (!(directionResidualDot > 0.0) && historyCount > 0U) {
            // Safeguarded Notay (2000) restart if variable preconditioning loses positive descent direction.
            historyCount = 0U;
            dispatchCellChunks(
                cellCount, workQueue,
                [&](std::size_t chunkIndex, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
                    auto numeratorSum = highway::Zero(doublePairTag);
                    auto numeratorError = highway::Zero(doublePairTag);
                    for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                        const auto preconditionedPair =
                            highway::LoadU(doublePairTag, &preconditionedData[cellIndex].east);
                        highway::StoreU(preconditionedPair, doublePairTag, &searchDirectionData[cellIndex].east);
                        const auto residualPair = highway::LoadU(doublePairTag, &residualData[cellIndex].east);
                        accumulateSimdTwoSumPair(doublePairTag, highway::Mul(preconditionedPair, residualPair),
                                                 numeratorSum, numeratorError);
                    }
                    workspace.chunkRhoSums[chunkIndex] =
                        reduceSimdTwoSumPair(doublePairTag, numeratorSum, numeratorError);
                });
            directionResidualDot = sumChunkReductions(workspace.chunkRhoSums);
        }
        const double denominator = applyCompactTangentOperatorAndDot(grid, workspace, searchDirection, searchAction,
                                                                     workspace.chunkResidualSums, workQueue);
        if (!(denominator > 1.0e-60) || !(directionResidualDot > 0.0)) {
            break;
        }
        const double stepAlpha = directionResidualDot / denominator;
        const auto* searchActionData = searchAction.data();
        dispatchCellChunks(
            cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
                auto residualSum = highway::Zero(doublePairTag);
                auto residualError = highway::Zero(doublePairTag);
                const auto stepVector = highway::Set(doublePairTag, stepAlpha);
                for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    const auto updatedSolution =
                        highway::MulAdd(stepVector, highway::LoadU(doublePairTag, &searchDirectionData[cellIndex].east),
                                        highway::LoadU(doublePairTag, &solutionData[cellIndex].east));
                    highway::StoreU(updatedSolution, doublePairTag, &solutionData[cellIndex].east);
                    const auto updatedResidual =
                        highway::NegMulAdd(stepVector, highway::LoadU(doublePairTag, &searchActionData[cellIndex].east),
                                           highway::LoadU(doublePairTag, &residualData[cellIndex].east));
                    storeResidualPreSmoothAndAccumulateTwoSum(workspace, beginCell, cellIndex, doublePairTag,
                                                              updatedResidual, residualData, fineSmoothedData,
                                                              residualSum, residualError);
                }
                workspace.chunkResidualSums[chunkIndex] =
                    reduceSimdTwoSumPair(doublePairTag, residualSum, residualError);
            });
        completedIterations = iteration + 1U;
        residualNormSquared = sumChunkReductions(workspace.chunkResidualSums);
        if (residualNormSquared <= toleranceSquared) {
            break;
        }

        multigridWorkspace.flexibleCurvatures[currentSlot] = denominator;
        if (historyCount < historyCapacity) {
            activeHistorySlots[historyCount++] = currentSlot;
        } else {
            for (std::size_t shiftIndex = 1U; shiftIndex < historyCapacity; ++shiftIndex) {
                activeHistorySlots[shiftIndex - 1U] = activeHistorySlots[shiftIndex];
            }
            activeHistorySlots[historyCapacity - 1U] = currentSlot;
        }
    }

    return MembraneSolveReport{
        .iterations = completedIterations,
        .relativeResidual = std::sqrt(residualNormSquared / rightHandSideNormSquared),
    };
}

} // namespace derivean::simulation::columnFracture::detail
