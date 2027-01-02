#pragma once

#include "slot-map/constant/SlotMapConstants.hpp"
#include "slot-map/schema/LeastRecentlyUsedSlotList.hpp"
#include "slot-map/schema/SlotMap.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <type_traits>
#include <utility>

namespace derivean::engine::slotMap {

// Generational SlotMap paired with a contiguous intrusive index-based doubly-linked recency list:
// - O(1) generation-checked handle lookup, recency touch, insertion, and erasure with zero std::list node allocations;
// - 100% contiguous linear traversal over live values() in L1 cache;
// - deterministic O(1) least-recently-used and most-recently-used handle access.
template <typename ValueType, typename TagType = ValueType> struct LeastRecentlyUsedSlotMap {
    using Handle = SlotHandle<TagType>;

    void reserve(std::size_t requestedCapacity) {
        storage_.reserve(requestedCapacity);
        recencyList_.reserve(requestedCapacity);
    }

    template <typename... ArgumentTypes> [[nodiscard]] Handle emplaceMostRecentlyUsed(ArgumentTypes&&... arguments) {
        if (!storage_.hasVacantReusableSlot()) {
            recencyList_.prepareCapacityForSlotCount(storage_.slotCount() + 1U);
        }
        const Handle allocatedHandle = storage_.emplace(std::forward<ArgumentTypes>(arguments)...);
        recencyList_.ensureSlotCount(storage_.slotCount());
        recencyList_.linkAtMostRecentlyUsed(allocatedHandle.slotIndex);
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
        recencyList_.moveToMostRecentlyUsed(handle.slotIndex);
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
        recencyList_.unlinkSlot(handle.slotIndex);
        return true;
    }

    [[nodiscard]] std::optional<ValueType> eraseAndExtract(Handle handle) {
        std::optional<ValueType> extracted = storage_.eraseAndExtract(handle);
        if (extracted.has_value()) {
            recencyList_.unlinkSlot(handle.slotIndex);
        }
        return extracted;
    }

    void clear() noexcept {
        recencyList_.clear();
        storage_.clear();
    }

    [[nodiscard]] Handle mostRecentlyUsedHandle() const noexcept {
        const std::uint32_t headSlotIndex = recencyList_.mostRecentlyUsedSlotIndex();
        return headSlotIndex != invalidSlotIndex ? storage_.handleForSlotIndex(headSlotIndex) : Handle{};
    }

    [[nodiscard]] Handle leastRecentlyUsedHandle() const noexcept {
        const std::uint32_t tailSlotIndex = recencyList_.leastRecentlyUsedSlotIndex();
        return tailSlotIndex != invalidSlotIndex ? storage_.handleForSlotIndex(tailSlotIndex) : Handle{};
    }

    template <typename PredicateType>
    [[nodiscard]] Handle findLeastRecentlyUsedHandleMatching(PredicateType&& predicate) const {
        std::uint32_t currentSlotIndex = recencyList_.leastRecentlyUsedSlotIndex();
        while (currentSlotIndex != invalidSlotIndex) {
            const Handle candidateHandle = storage_.handleForSlotIndex(currentSlotIndex);
            const ValueType* entry = storage_.find(candidateHandle);
            if (entry != nullptr && predicate(*entry)) {
                return candidateHandle;
            }
            currentSlotIndex = recencyList_.previousSlotIndex(currentSlotIndex);
        }
        return Handle{};
    }

    template <typename VisitorType> void forEachFromLeastRecentlyUsed(VisitorType&& visitor) const {
        std::uint32_t currentSlotIndex = recencyList_.leastRecentlyUsedSlotIndex();
        while (currentSlotIndex != invalidSlotIndex) {
            const Handle candidateHandle = storage_.handleForSlotIndex(currentSlotIndex);
            const ValueType* entry = storage_.find(candidateHandle);
            if (entry != nullptr) {
                visitor(candidateHandle, *entry);
            }
            currentSlotIndex = recencyList_.previousSlotIndex(currentSlotIndex);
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
        return recencyList_.capacity();
    }

    [[nodiscard]] std::size_t slotCount() const noexcept {
        return storage_.slotCount();
    }

  private:
    SlotMap<ValueType, TagType> storage_{};
    LeastRecentlyUsedSlotList recencyList_{};
};

} // namespace derivean::engine::slotMap
