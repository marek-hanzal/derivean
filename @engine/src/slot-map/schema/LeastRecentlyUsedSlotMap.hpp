#pragma once

#include "slot-map/constant/SlotMapConstants.hpp"
#include "slot-map/fn/SlotCapacityGrowth.hpp"
#include "slot-map/schema/LeastRecentlyUsedSlotLink.hpp"
#include "slot-map/schema/SlotMap.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

namespace derivean::engine::slotMap {

// Generational SlotMap paired with a contiguous intrusive index-based doubly-linked recency list:
// - O(1) generation-checked handle lookup, recency touch, insertion, and erasure with zero std::list node allocations;
// - 100% contiguous linear traversal over live values() in L1 cache;
// - deterministic O(1) least-recently-used and most-recently-used handle access.
template <typename ValueType, typename TagType = ValueType> struct LeastRecentlyUsedSlotMap {
    using Handle = SlotHandle<TagType>;

    void reserve(std::size_t requestedCapacity) {
        storage_.reserve(requestedCapacity);
        recencyLinks_.reserve(requestedCapacity);
    }

    template <typename... ArgumentTypes> [[nodiscard]] Handle emplaceMostRecentlyUsed(ArgumentTypes&&... arguments) {
        if (!storage_.hasVacantReusableSlot()) {
            const std::size_t requiredSlots = storage_.slotCount() + 1U;
            if (requiredSlots > recencyLinks_.capacity()) {
                recencyLinks_.reserve(
                    computeGeometricSlotCapacity(recencyLinks_.capacity(), requiredSlots, maximumSlotMapCapacity));
            }
        }
        const Handle allocatedHandle = storage_.emplace(std::forward<ArgumentTypes>(arguments)...);
        if (recencyLinks_.size() < storage_.slotCount()) {
            recencyLinks_.resize(storage_.slotCount());
        }
        linkAtMostRecentlyUsed(allocatedHandle.slotIndex);
        return allocatedHandle;
    }

    [[nodiscard]] Handle insertMostRecentlyUsed(const ValueType& value) {
        return emplaceMostRecentlyUsed(value);
    }

    [[nodiscard]] Handle insertMostRecentlyUsed(ValueType&& value) {
        return emplaceMostRecentlyUsed(std::move(value));
    }

    bool touchMostRecentlyUsed(Handle handle) noexcept {
        if (!storage_.contains(handle)) {
            return false;
        }
        if (handle.slotIndex == mostRecentlyUsedSlotIndex_) {
            return true;
        }
        unlinkSlot(handle.slotIndex);
        linkAtMostRecentlyUsed(handle.slotIndex);
        return true;
    }

    [[nodiscard]] bool contains(Handle handle) const noexcept {
        return storage_.contains(handle);
    }

    [[nodiscard]] ValueType* find(Handle handle) noexcept {
        return storage_.find(handle);
    }

    [[nodiscard]] const ValueType* find(Handle handle) const noexcept {
        return storage_.find(handle);
    }

    bool erase(Handle handle) noexcept(std::is_nothrow_move_assignable_v<ValueType>) {
        if (!storage_.erase(handle)) {
            return false;
        }
        unlinkSlot(handle.slotIndex);
        return true;
    }

    [[nodiscard]] std::optional<ValueType> eraseAndExtract(Handle handle) {
        std::optional<ValueType> extracted = storage_.eraseAndExtract(handle);
        if (extracted.has_value()) {
            unlinkSlot(handle.slotIndex);
        }
        return extracted;
    }

    void clear() noexcept {
        std::uint32_t currentSlotIndex = mostRecentlyUsedSlotIndex_;
        while (currentSlotIndex != invalidSlotIndex) {
            const std::uint32_t nextSlotIndex = recencyLinks_[currentSlotIndex].nextSlotIndex;
            recencyLinks_[currentSlotIndex] = LeastRecentlyUsedSlotLink{};
            currentSlotIndex = nextSlotIndex;
        }
        mostRecentlyUsedSlotIndex_ = invalidSlotIndex;
        leastRecentlyUsedSlotIndex_ = invalidSlotIndex;
        storage_.clear();
    }

    [[nodiscard]] Handle mostRecentlyUsedHandle() const noexcept {
        if (mostRecentlyUsedSlotIndex_ == invalidSlotIndex) {
            return Handle{};
        }
        return storage_.handleForSlotIndex(mostRecentlyUsedSlotIndex_);
    }

    [[nodiscard]] Handle leastRecentlyUsedHandle() const noexcept {
        if (leastRecentlyUsedSlotIndex_ == invalidSlotIndex) {
            return Handle{};
        }
        return storage_.handleForSlotIndex(leastRecentlyUsedSlotIndex_);
    }

    template <typename PredicateType>
    [[nodiscard]] Handle findLeastRecentlyUsedHandleMatching(PredicateType&& predicate) const {
        std::uint32_t currentSlotIndex = leastRecentlyUsedSlotIndex_;
        while (currentSlotIndex != invalidSlotIndex) {
            const Handle candidateHandle = storage_.handleForSlotIndex(currentSlotIndex);
            const ValueType* entry = storage_.find(candidateHandle);
            if (entry != nullptr && predicate(*entry)) {
                return candidateHandle;
            }
            currentSlotIndex = recencyLinks_[currentSlotIndex].previousSlotIndex;
        }
        return Handle{};
    }

    template <typename VisitorType> void forEachFromLeastRecentlyUsed(VisitorType&& visitor) const {
        std::uint32_t currentSlotIndex = leastRecentlyUsedSlotIndex_;
        while (currentSlotIndex != invalidSlotIndex) {
            const Handle candidateHandle = storage_.handleForSlotIndex(currentSlotIndex);
            const ValueType* entry = storage_.find(candidateHandle);
            if (entry != nullptr) {
                visitor(candidateHandle, *entry);
            }
            currentSlotIndex = recencyLinks_[currentSlotIndex].previousSlotIndex;
        }
    }

    [[nodiscard]] std::span<ValueType> values() noexcept {
        return storage_.values();
    }

    [[nodiscard]] std::span<const ValueType> values() const noexcept {
        return storage_.values();
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return storage_.size();
    }

    [[nodiscard]] bool empty() const noexcept {
        return storage_.empty();
    }

    [[nodiscard]] std::size_t capacity() const noexcept {
        return storage_.capacity();
    }

    [[nodiscard]] std::size_t recencyLinkCapacity() const noexcept {
        return recencyLinks_.capacity();
    }

    [[nodiscard]] std::size_t slotCount() const noexcept {
        return storage_.slotCount();
    }

  private:
    void linkAtMostRecentlyUsed(std::uint32_t slotIndex) noexcept {
        LeastRecentlyUsedSlotLink& link = recencyLinks_[slotIndex];
        link.previousSlotIndex = invalidSlotIndex;
        link.nextSlotIndex = mostRecentlyUsedSlotIndex_;
        if (mostRecentlyUsedSlotIndex_ != invalidSlotIndex) {
            recencyLinks_[mostRecentlyUsedSlotIndex_].previousSlotIndex = slotIndex;
        } else {
            leastRecentlyUsedSlotIndex_ = slotIndex;
        }
        mostRecentlyUsedSlotIndex_ = slotIndex;
    }

    void unlinkSlot(std::uint32_t slotIndex) noexcept {
        LeastRecentlyUsedSlotLink& link = recencyLinks_[slotIndex];
        const std::uint32_t previousIndex = link.previousSlotIndex;
        const std::uint32_t nextIndex = link.nextSlotIndex;
        if (previousIndex != invalidSlotIndex) {
            recencyLinks_[previousIndex].nextSlotIndex = nextIndex;
        } else {
            mostRecentlyUsedSlotIndex_ = nextIndex;
        }
        if (nextIndex != invalidSlotIndex) {
            recencyLinks_[nextIndex].previousSlotIndex = previousIndex;
        } else {
            leastRecentlyUsedSlotIndex_ = previousIndex;
        }
        link = LeastRecentlyUsedSlotLink{};
    }

    SlotMap<ValueType, TagType> storage_{};
    std::vector<LeastRecentlyUsedSlotLink> recencyLinks_{};
    std::uint32_t mostRecentlyUsedSlotIndex_ = invalidSlotIndex;
    std::uint32_t leastRecentlyUsedSlotIndex_ = invalidSlotIndex;
};

} // namespace derivean::engine::slotMap
