#pragma once

#include "spherical-multigrid/fn/SmoothTangentBlockLevel.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <span>
#include <vector>

namespace derivean::simulation::sphericalMultigrid::detail {

inline constexpr std::size_t parallelBlockChunkSize = 2048U;

template <typename Callback>
inline void dispatchBlockCells(std::size_t cellCount, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && cellCount >= parallelBlockSmoothingCellThreshold) {
        const std::size_t chunkSize =
            (cellCount >= 20000U) ? parallelBlockChunkSize : ((cellCount >= 8192U) ? 1024U : 256U);
        const std::size_t chunkCount = (cellCount + chunkSize - 1U) / chunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginCell = chunkIndex * chunkSize;
            const std::size_t endCell = std::min(beginCell + chunkSize, cellCount);
            callback(beginCell, endCell);
        });
    } else {
        callback(0U, cellCount);
    }
}

void prolongAndAddBlockCorrection(std::span<const float> coarseCorrection, const SphericalHierarchyTransfer& transfer,
                                  std::span<float> fineSolution, core::WorkQueue* workQueue);

void runCoarseBlockCycle(std::size_t coarseLevelIndex, const TangentBlockMultigridHierarchy& hierarchy,
                         std::span<const float> rightHandSide, std::vector<float>& solutionInOut,
                         bool preSmoothedByParent, TangentBlockMultigridWorkspace& workspace,
                         core::WorkQueue* workQueue);

void accumulateSerialInnerProduct(std::span<const double> residualForInnerProduct, std::span<const double> solutionOut,
                                  std::vector<double>* chunkInnerProductSumsOut) noexcept;

} // namespace derivean::simulation::sphericalMultigrid::detail
