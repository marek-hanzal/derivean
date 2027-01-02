#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/SparseSdfBrickPoolState.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::terrain::sparseSdf {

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

inline void registerActiveSparseSdfBrick(SparseSdfBrickPoolState& poolState, const ActiveSparseSdfBrickRecord& record) {
    if (record.slotIndex >= sparseSdfTotalBrickSlotCapacity) {
        return;
    }
    if (poolState.activeBrickIndexBySlot.size() < sparseSdfTotalBrickSlotCapacity) {
        poolState.activeBrickIndexBySlot.assign(sparseSdfTotalBrickSlotCapacity, sparseSdfInvalidActiveBrickIndex);
    }
    const std::uint32_t existingIndex = poolState.activeBrickIndexBySlot[record.slotIndex];
    if (existingIndex < poolState.activeBricks.size()) {
        poolState.activeBricks[existingIndex] = record;
        return;
    }
    poolState.activeBrickIndexBySlot[record.slotIndex] = static_cast<std::uint32_t>(poolState.activeBricks.size());
    poolState.activeBricks.push_back(record);
}

inline void unregisterActiveSparseSdfBrick(SparseSdfBrickPoolState& poolState, std::uint32_t slotIndex) noexcept {
    if (slotIndex >= poolState.activeBrickIndexBySlot.size()) {
        return;
    }
    const std::uint32_t activeIndex = poolState.activeBrickIndexBySlot[slotIndex];
    if (activeIndex == sparseSdfInvalidActiveBrickIndex || activeIndex >= poolState.activeBricks.size()) {
        return;
    }
    const std::uint32_t lastIndex = static_cast<std::uint32_t>(poolState.activeBricks.size() - 1U);
    if (activeIndex != lastIndex) {
        const ActiveSparseSdfBrickRecord movedRecord = poolState.activeBricks[lastIndex];
        poolState.activeBricks[activeIndex] = movedRecord;
        poolState.activeBrickIndexBySlot[movedRecord.slotIndex] = activeIndex;
    }
    poolState.activeBricks.pop_back();
    poolState.activeBrickIndexBySlot[slotIndex] = sparseSdfInvalidActiveBrickIndex;
}

inline void quarantineSparseSdfBrickSlot(SparseSdfBrickPoolState& poolState, std::uint32_t slotIndex,
                                         std::uint64_t currentFrameNumber) {
    if (slotIndex >= sparseSdfTotalBrickSlotCapacity) {
        return;
    }
    unregisterActiveSparseSdfBrick(poolState, slotIndex);
    if (poolState.activeAllocatedSlotCount > 0U) {
        --poolState.activeAllocatedSlotCount;
    }
    const std::size_t bucketIndex = static_cast<std::size_t>(currentFrameNumber % poolState.quarantineBuckets.size());
    poolState.quarantineBuckets[bucketIndex].push_back(slotIndex);
    poolState.quarantineReleaseFrames[bucketIndex] = std::max(
        poolState.quarantineReleaseFrames[bucketIndex], currentFrameNumber + sparseSdfSlotEvictionQuarantineFrames);
}

inline void markSparseSdfWrappedIndexDirty(SparseSdfRingResidentTable& ring, std::uint32_t wrappedFlatIndex) {
    if (wrappedFlatIndex < ring.dirtyIndirectionMarks.size() && ring.dirtyIndirectionMarks[wrappedFlatIndex] == 0U) {
        ring.dirtyIndirectionMarks[wrappedFlatIndex] = 1U;
        ring.dirtyWrappedIndices.push_back(wrappedFlatIndex);
    }
}

inline void evictAllSparseSdfRingSlots(SparseSdfBrickPoolState& poolState, std::uint64_t currentFrameNumber) {
    for (const ActiveSparseSdfBrickRecord& record : poolState.activeBricks) {
        const std::size_t bucketIndex =
            static_cast<std::size_t>(currentFrameNumber % poolState.quarantineBuckets.size());
        poolState.quarantineBuckets[bucketIndex].push_back(record.slotIndex);
        poolState.quarantineReleaseFrames[bucketIndex] = std::max(
            poolState.quarantineReleaseFrames[bucketIndex], currentFrameNumber + sparseSdfSlotEvictionQuarantineFrames);
        if (record.slotIndex < poolState.activeBrickIndexBySlot.size()) {
            poolState.activeBrickIndexBySlot[record.slotIndex] = sparseSdfInvalidActiveBrickIndex;
        }
        if (record.ringIndex < sparseSdfRingCount) {
            markSparseSdfWrappedIndexDirty(poolState.rings[record.ringIndex], record.wrappedFlatIndex);
        }
    }
    poolState.activeBricks.clear();
    poolState.activeAllocatedSlotCount = 0U;
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfRingCount; ++ringIndex) {
        auto& ring = poolState.rings[ringIndex];
        std::fill(ring.slotByWrappedIndex.begin(), ring.slotByWrappedIndex.end(), sparseSdfBrickEmptyAirSentinel);
        std::fill(ring.populatedByWrappedIndex.begin(), ring.populatedByWrappedIndex.end(), 0U);
        poolState.ringInitialized[ringIndex] = false;
        poolState.ringHasPendingBricks[ringIndex] = false;
    }
    poolState.activeBricksMinimumElevationMeters = -1.0e6f;
    poolState.activeBricksMaximumElevationMeters = 1.0e6f;
    poolState.minimumDistanceToActiveBrickMeters = 1.0e6f;
    poolState.lastPlannedObserverChartMeters = glm::vec3{0.0f, 0.0f, 0.0f};
    poolState.hasLastPlannedObserverSnapshot = false;
    poolState.hasPendingRingThreeBricks = false;
    poolState.ringThreeWarmedUp = false;
    poolState.warmedUp = false;
}

} // namespace derivean::terrain::sparseSdf
