#include "spherical-multigrid/fn/SolveScalarMultigridSystem.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/ScalarConjugateGradientKernelsInternal.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {
namespace {
namespace highway = hwy::HWY_NAMESPACE;

[[nodiscard]] inline double evaluateScalarMatrixRowProduct(const ScalarMatrixView& matrix, const double* inputData,
                                                           std::size_t row) noexcept {
    const std::size_t* rowOffsets = matrix.rowOffsets.data();
    const std::uint32_t* neighbors = matrix.neighborCells.data();
    const double* conductances = matrix.neighborConductances.data();
    double neighborSum = 0.0;
    for (std::size_t slot = rowOffsets[row]; slot < rowOffsets[row + 1U]; ++slot) {
        neighborSum += conductances[slot] * inputData[neighbors[slot]];
    }
    return matrix.diagonalEntries[row] * inputData[row] - matrix.conductanceScale * neighborSum;
}

[[nodiscard]] inline double combineChunkSums(std::span<const double> chunkSums) noexcept {
    world::CompensatedSum totalSum{};
    for (double value : chunkSums) {
        world::accumulate(totalSum, value);
    }
    return world::combined(totalSum);
}

[[nodiscard]] inline double* resizeChunkSumBuffer(std::size_t count, std::vector<double>& chunkSums) {
    const std::size_t chunkSize = detail::chooseConjugateGradientChunkSize(count);
    chunkSums.resize(std::max<std::size_t>(1U, (count + chunkSize - 1U) / chunkSize));
    return chunkSums.data();
}
} // namespace

namespace detail {

double computeDeterministicSimdDotProduct(std::span<const double> left, std::span<const double> right,
                                          std::vector<double>& chunkSums, core::WorkQueue* workQueue) {
    const std::size_t count = left.size();
    double* chunkSumData = resizeChunkSumBuffer(count, chunkSums);
    const double* leftData = left.data();
    const double* rightData = right.data();
    dispatchConjugateGradientChunks(
        count, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) noexcept {
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            auto vectorSum = highway::Zero(doubleTag);
            std::size_t index = begin;
            for (; index + laneCount <= end; index += laneCount) {
                vectorSum = highway::MulAdd(highway::LoadU(doubleTag, leftData + index),
                                            highway::LoadU(doubleTag, rightData + index), vectorSum);
            }
            double localSum = highway::ReduceSum(doubleTag, vectorSum);
            for (; index < end; ++index) {
                localSum += leftData[index] * rightData[index];
            }
            chunkSumData[chunkIndex] = localSum;
        });
    return combineChunkSums(chunkSums);
}

double multiplyScalarMatrixAndDotProduct(const ScalarMatrixView& matrix, std::span<const double> input,
                                         std::span<double> output, std::vector<double>& chunkSums,
                                         core::WorkQueue* workQueue) {
    const std::size_t count = matrix.cellCount;
    double* chunkSumData = resizeChunkSumBuffer(count, chunkSums);
    const double* inputData = input.data();
    double* outputData = output.data();

    dispatchConjugateGradientChunks(
        count, workQueue, [&](std::size_t chunkIndex, std::size_t beginRow, std::size_t endRow) noexcept {
            world::CompensatedSum localDot{};
            for (std::size_t row = beginRow; row < endRow; ++row) {
                const double product = evaluateScalarMatrixRowProduct(matrix, inputData, row);
                outputData[row] = product;
                world::accumulate(localDot, inputData[row] * product);
            }
            chunkSumData[chunkIndex] = world::combined(localDot);
        });
    return combineChunkSums(chunkSums);
}

void applyFusedScalarPreSmoothAndResidual(const ScalarMatrixView& matrix, std::span<const double> inverseDiagonals,
                                          std::span<const double> rightHandSide, std::span<double> solutionOut,
                                          std::span<double> residualOut, core::WorkQueue* workQueue) {
    const std::size_t count = matrix.cellCount;
    const double scale = matrix.conductanceScale;
    const double* diagonals = matrix.diagonalEntries.data();
    const std::size_t* rowOffsets = matrix.rowOffsets.data();
    const std::uint32_t* neighbors = matrix.neighborCells.data();
    const double* conductances = matrix.neighborConductances.data();
    const double* inverseDiagonalData = inverseDiagonals.data();
    const double* rightHandSideData = rightHandSide.data();
    double* solutionData = solutionOut.data();
    double* residualData = residualOut.data();

    dispatchConjugateGradientChunks(
        count, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginRow, std::size_t endRow) noexcept {
            for (std::size_t row = beginRow; row < endRow; ++row) {
                const double initialValue =
                    fusedScalarJacobiDampingFactor * inverseDiagonalData[row] * rightHandSideData[row];
                solutionData[row] = initialValue;
                double neighborSum = 0.0;
                const std::size_t begin = rowOffsets[row];
                const std::size_t end = rowOffsets[row + 1U];
                for (std::size_t slot = begin; slot < end; ++slot) {
                    const std::uint32_t neighborIndex = neighbors[slot];
                    const double neighborInitial = fusedScalarJacobiDampingFactor * inverseDiagonalData[neighborIndex] *
                                                   rightHandSideData[neighborIndex];
                    neighborSum += conductances[slot] * neighborInitial;
                }
                residualData[row] = rightHandSideData[row] - (diagonals[row] * initialValue - scale * neighborSum);
            }
        });
}

double applyFusedScalarPostSmoothAndDotProduct(const ScalarMatrixView& matrix, std::span<const double> inverseDiagonals,
                                               std::span<const double> rightHandSide,
                                               std::span<const double> currentSolution,
                                               std::span<double> smoothedSolutionOut, std::vector<double>& chunkSums,
                                               core::WorkQueue* workQueue) {
    const std::size_t count = matrix.cellCount;
    double* chunkSumData = resizeChunkSumBuffer(count, chunkSums);
    const double* inverseDiagonalData = inverseDiagonals.data();
    const double* rightHandSideData = rightHandSide.data();
    const double* currentData = currentSolution.data();
    double* outputData = smoothedSolutionOut.data();

    dispatchConjugateGradientChunks(
        count, workQueue, [&](std::size_t chunkIndex, std::size_t beginRow, std::size_t endRow) noexcept {
            world::CompensatedSum localDot{};
            for (std::size_t row = beginRow; row < endRow; ++row) {
                const double rightHandValue = rightHandSideData[row];
                const double product = evaluateScalarMatrixRowProduct(matrix, currentData, row);
                const double smoothedValue = currentData[row] + fusedScalarJacobiDampingFactor *
                                                                    inverseDiagonalData[row] *
                                                                    (rightHandValue - product);
                outputData[row] = smoothedValue;
                world::accumulate(localDot, rightHandValue * smoothedValue);
            }
            chunkSumData[chunkIndex] = world::combined(localDot);
        });
    return combineChunkSums(chunkSums);
}

} // namespace detail

void updateConjugateGradientSearchDirection(std::span<const double> preconditionedResidual, double directionScale,
                                            std::span<double> searchDirectionInOut, core::WorkQueue* workQueue) {
    const std::size_t count = searchDirectionInOut.size();
    const double* preconditionedData = preconditionedResidual.data();
    double* directionData = searchDirectionInOut.data();
    core::WorkQueue* activeQueue = (count >= 16384U) ? workQueue : nullptr;
    detail::dispatchConjugateGradientChunks(
        count, activeQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto scaleVector = highway::Set(doubleTag, directionScale);
            std::size_t index = begin;
            for (; index + laneCount <= end; index += laneCount) {
                const auto nextDirection =
                    highway::MulAdd(scaleVector, highway::LoadU(doubleTag, directionData + index),
                                    highway::LoadU(doubleTag, preconditionedData + index));
                highway::StoreU(nextDirection, doubleTag, directionData + index);
            }
            for (; index < end; ++index) {
                directionData[index] = preconditionedData[index] + directionScale * directionData[index];
            }
        });
}

ActiveSetSignTransitionCounts summarizeActiveSetSignTransition(std::span<const std::int8_t> currentSigns,
                                                               std::span<const std::int8_t> previousSigns,
                                                               std::span<const std::int8_t> hierarchyBuiltSigns,
                                                               core::WorkQueue* workQueue) {
    const std::size_t edgeCount = currentSigns.size();
    const std::size_t chunkSize = detail::chooseConjugateGradientChunkSize(edgeCount);
    const std::size_t chunkCount = std::max<std::size_t>(1U, (edgeCount + chunkSize - 1U) / chunkSize);
    std::vector<ActiveSetSignTransitionCounts> chunkCounts(chunkCount);
    const std::int8_t* currentData = currentSigns.data();
    const std::int8_t* previousData = previousSigns.data();
    const std::int8_t* hierarchyData = hierarchyBuiltSigns.data();
    detail::dispatchConjugateGradientChunks(edgeCount, workQueue,
                                            [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) noexcept {
                                                ActiveSetSignTransitionCounts local{};
                                                for (std::size_t edgeIndex = begin; edgeIndex < end; ++edgeIndex) {
                                                    const std::int8_t sign = currentData[edgeIndex];
                                                    if (sign != 0) {
                                                        ++local.activeEdgeCount;
                                                    }
                                                    if (sign != previousData[edgeIndex]) {
                                                        ++local.changedFromPreviousCount;
                                                    }
                                                    if (sign != hierarchyData[edgeIndex]) {
                                                        ++local.changedFromHierarchyCount;
                                                    }
                                                }
                                                chunkCounts[chunkIndex] = local;
                                            });
    ActiveSetSignTransitionCounts totals{};
    for (const auto& local : chunkCounts) {
        totals.activeEdgeCount += local.activeEdgeCount;
        totals.changedFromPreviousCount += local.changedFromPreviousCount;
        totals.changedFromHierarchyCount += local.changedFromHierarchyCount;
    }
    return totals;
}

} // namespace derivean::simulation::sphericalMultigrid
