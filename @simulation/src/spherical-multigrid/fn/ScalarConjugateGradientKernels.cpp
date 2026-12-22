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
} // namespace

namespace detail {

double computeDeterministicSimdDotProduct(std::span<const double> left, std::span<const double> right,
                                          std::vector<double>& chunkSums, core::WorkQueue* workQueue) {
    const std::size_t count = left.size();
    const std::size_t chunkSize = chooseConjugateGradientChunkSize(count);
    const std::size_t chunkCount = std::max<std::size_t>(1U, (count + chunkSize - 1U) / chunkSize);
    chunkSums.resize(chunkCount);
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
            chunkSums[chunkIndex] = localSum;
        });
    world::CompensatedSum totalSum{};
    for (double value : chunkSums) {
        world::accumulate(totalSum, value);
    }
    return world::combined(totalSum);
}

} // namespace detail

void updateConjugateGradientSearchDirection(std::span<const double> preconditionedResidual, double directionScale,
                                            std::span<double> searchDirectionInOut, core::WorkQueue* workQueue) {
    const std::size_t count = searchDirectionInOut.size();
    const double* preconditionedData = preconditionedResidual.data();
    double* directionData = searchDirectionInOut.data();
    detail::dispatchConjugateGradientChunks(
        count, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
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
