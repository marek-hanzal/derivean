#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/SparseSdfBrickPoolState.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::render::sparseSdf {

[[nodiscard]] inline std::uint32_t countQuarantinedSparseSdfSlots(const SparseSdfBrickPoolState& poolState) noexcept {
    std::uint32_t total = 0U;
    for (const auto& bucket : poolState.quarantineBuckets) {
        total += static_cast<std::uint32_t>(bucket.size());
    }
    return total;
}

inline void releaseMaturedSparseSdfQuarantineSlots(SparseSdfBrickPoolState& poolState,
                                                   std::uint64_t currentFrameNumber) {
    for (std::size_t bucketIndex = 0U; bucketIndex < poolState.quarantineBuckets.size(); ++bucketIndex) {
        auto& bucket = poolState.quarantineBuckets[bucketIndex];
        if (!bucket.empty() && currentFrameNumber >= poolState.quarantineReleaseFrames[bucketIndex]) {
            poolState.freeSlotIndices.insert(poolState.freeSlotIndices.end(), bucket.begin(), bucket.end());
            bucket.clear();
            poolState.quarantineReleaseFrames[bucketIndex] = 0U;
        }
    }
}

inline void quarantineSparseSdfBrickSlot(SparseSdfBrickPoolState& poolState, std::uint32_t slotIndex,
                                         std::uint64_t currentFrameNumber) {
    if (slotIndex >= sparseSdfTotalBrickSlotCapacity) {
        return;
    }
    if (poolState.activeAllocatedSlotCount > 0U) {
        --poolState.activeAllocatedSlotCount;
    }
    const std::size_t bucketIndex = static_cast<std::size_t>(currentFrameNumber % poolState.quarantineBuckets.size());
    poolState.quarantineBuckets[bucketIndex].push_back(slotIndex);
    poolState.quarantineReleaseFrames[bucketIndex] = std::max(
        poolState.quarantineReleaseFrames[bucketIndex], currentFrameNumber + sparseSdfSlotEvictionQuarantineFrames);
}

inline void evictAllSparseSdfRingSlots(SparseSdfBrickPoolState& poolState, std::uint64_t currentFrameNumber) {
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfRingCount; ++ringIndex) {
        auto& ring = poolState.rings[ringIndex];
        for (std::size_t cellIndex = 0U; cellIndex < ring.slotByWrappedIndex.size(); ++cellIndex) {
            if (ring.slotByWrappedIndex[cellIndex] < sparseSdfTotalBrickSlotCapacity) {
                quarantineSparseSdfBrickSlot(poolState, ring.slotByWrappedIndex[cellIndex], currentFrameNumber);
            }
            ring.slotByWrappedIndex[cellIndex] = sparseSdfBrickEmptyAirSentinel;
            ring.populatedByWrappedIndex[cellIndex] = 0U;
        }
        poolState.ringInitialized[ringIndex] = false;
    }
    poolState.warmedUp = false;
}

} // namespace derivean::render::sparseSdf
