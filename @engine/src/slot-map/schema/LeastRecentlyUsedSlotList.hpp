#pragma once

#include "slot-map/constant/SlotMapConstants.hpp"
#include "slot-map/fn/SlotCapacityGrowth.hpp"
#include "slot-map/schema/LeastRecentlyUsedSlotLink.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::slotMap {

// Contiguous intrusive index-based doubly-linked recency list keyed by sparse slotIndex.
// Shared by LeastRecentlyUsedSlotMap and LeastRecentlyUsedSplitSlotMap with zero heap node allocations.
struct LeastRecentlyUsedSlotList {
    void reserve(std::size_t requestedCapacity) {
        links_.reserve(requestedCapacity);
    }

    void prepareCapacityForSlotCount(std::size_t requiredSlotCount) {
        if (requiredSlotCount > links_.capacity()) {
            links_.reserve(computeGeometricSlotCapacity(links_.capacity(), requiredSlotCount, maximumSlotMapCapacity));
        }
    }

    void ensureSlotCount(std::size_t slotCount) {
        if (links_.size() < slotCount) {
            links_.resize(slotCount);
        }
    }

    void linkAtMostRecentlyUsed(std::uint32_t slotIndex) noexcept {
        LeastRecentlyUsedSlotLink& link = links_[slotIndex];
        link.previousSlotIndex = invalidSlotIndex;
        link.nextSlotIndex = mostRecentlyUsedSlotIndex_;
        if (mostRecentlyUsedSlotIndex_ != invalidSlotIndex) {
            links_[mostRecentlyUsedSlotIndex_].previousSlotIndex = slotIndex;
        } else {
            leastRecentlyUsedSlotIndex_ = slotIndex;
        }
        mostRecentlyUsedSlotIndex_ = slotIndex;
    }

    void unlinkSlot(std::uint32_t slotIndex) noexcept {
        LeastRecentlyUsedSlotLink& link = links_[slotIndex];
        const std::uint32_t previousIndex = link.previousSlotIndex;
        const std::uint32_t nextIndex = link.nextSlotIndex;
        if (previousIndex != invalidSlotIndex) {
            links_[previousIndex].nextSlotIndex = nextIndex;
        } else {
            mostRecentlyUsedSlotIndex_ = nextIndex;
        }
        if (nextIndex != invalidSlotIndex) {
            links_[nextIndex].previousSlotIndex = previousIndex;
        } else {
            leastRecentlyUsedSlotIndex_ = previousIndex;
        }
        link = LeastRecentlyUsedSlotLink{};
    }

    void moveToMostRecentlyUsed(std::uint32_t slotIndex) noexcept {
        if (slotIndex == mostRecentlyUsedSlotIndex_) {
            return;
        }
        unlinkSlot(slotIndex);
        linkAtMostRecentlyUsed(slotIndex);
    }

    void clear() noexcept {
        std::uint32_t currentSlotIndex = mostRecentlyUsedSlotIndex_;
        while (currentSlotIndex != invalidSlotIndex) {
            const std::uint32_t nextSlotIndex = links_[currentSlotIndex].nextSlotIndex;
            links_[currentSlotIndex] = LeastRecentlyUsedSlotLink{};
            currentSlotIndex = nextSlotIndex;
        }
        mostRecentlyUsedSlotIndex_ = invalidSlotIndex;
        leastRecentlyUsedSlotIndex_ = invalidSlotIndex;
    }

    [[nodiscard]] std::uint32_t mostRecentlyUsedSlotIndex() const noexcept {
        return mostRecentlyUsedSlotIndex_;
    }

    [[nodiscard]] std::uint32_t leastRecentlyUsedSlotIndex() const noexcept {
        return leastRecentlyUsedSlotIndex_;
    }

    [[nodiscard]] std::uint32_t previousSlotIndex(std::uint32_t slotIndex) const noexcept {
        return links_[slotIndex].previousSlotIndex;
    }

    [[nodiscard]] std::size_t capacity() const noexcept {
        return links_.capacity();
    }

  private:
    std::vector<LeastRecentlyUsedSlotLink> links_{};
    std::uint32_t mostRecentlyUsedSlotIndex_ = invalidSlotIndex;
    std::uint32_t leastRecentlyUsedSlotIndex_ = invalidSlotIndex;
};

} // namespace derivean::engine::slotMap
