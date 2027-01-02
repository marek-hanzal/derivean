#pragma once

#include "slot-map/constant/SlotMapConstants.hpp"
#include "slot-map/schema/LeastRecentlyUsedSlotList.hpp"
#include "slot-map/schema/SplitHotColdSlotMap.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <type_traits>
#include <utility>

namespace derivean::engine::slotMap {

// Generational hot/cold split SlotMap paired with a contiguous intrusive doubly-linked recency list:
// - recency eviction scans touch strictly compact HotValueType[] with zero cold payload cache pollution;
// - cold payloads remain lockstep-synchronized across swap-and-pop evictions under the exact same SlotHandle.
template <typename HotValueType, typename ColdValueType, typename TagType = HotValueType>
struct LeastRecentlyUsedSplitSlotMap {
    using Handle = SlotHandle<TagType>;
    using ExtractedValues = SplitHotColdValues<HotValueType, ColdValueType>;

    void reserve(std::size_t requestedCapacity) {
        splitStorage_.reserve(requestedCapacity);
        recencyList_.reserve(requestedCapacity);
    }

    template <typename HotArgumentType, typename ColdArgumentType>
    [[nodiscard]] Handle emplaceMostRecentlyUsed(HotArgumentType&& hotValue, ColdArgumentType&& coldValue) {
        if (!splitStorage_.hasVacantReusableSlot()) {
            recencyList_.prepareCapacityForSlotCount(splitStorage_.slotCount() + 1U);
        }
        const Handle allocatedHandle =
            splitStorage_.emplace(std::forward<HotArgumentType>(hotValue), std::forward<ColdArgumentType>(coldValue));
        recencyList_.ensureSlotCount(splitStorage_.slotCount());
        recencyList_.linkAtMostRecentlyUsed(allocatedHandle.slotIndex);
        return allocatedHandle;
    }

    [[nodiscard]] Handle insertMostRecentlyUsed(const HotValueType& hotValue, const ColdValueType& coldValue) {
        return emplaceMostRecentlyUsed(hotValue, coldValue);
    }

    [[nodiscard]] Handle insertMostRecentlyUsed(const HotValueType& hotValue, ColdValueType&& coldValue) {
        return emplaceMostRecentlyUsed(hotValue, std::move(coldValue));
    }

    [[nodiscard]] Handle insertMostRecentlyUsed(HotValueType&& hotValue, ColdValueType&& coldValue) {
        return emplaceMostRecentlyUsed(std::move(hotValue), std::move(coldValue));
    }

    bool touchMostRecentlyUsed(Handle handle) noexcept {
        if (!splitStorage_.contains(handle)) {
            return false;
        }
        recencyList_.moveToMostRecentlyUsed(handle.slotIndex);
        return true;
    }

    [[nodiscard]] bool contains(Handle handle) const noexcept {
        return splitStorage_.contains(handle);
    }

    [[nodiscard]] HotValueType* findHot(Handle handle) noexcept {
        return splitStorage_.findHot(handle);
    }

    [[nodiscard]] const HotValueType* findHot(Handle handle) const noexcept {
        return splitStorage_.findHot(handle);
    }

    [[nodiscard]] ColdValueType* findCold(Handle handle) noexcept {
        return splitStorage_.findCold(handle);
    }

    [[nodiscard]] const ColdValueType* findCold(Handle handle) const noexcept {
        return splitStorage_.findCold(handle);
    }

    [[nodiscard]] std::optional<std::uint32_t> denseIndexOf(Handle handle) const noexcept {
        return splitStorage_.denseIndexOf(handle);
    }

    bool erase(Handle handle) noexcept(std::is_nothrow_move_assignable_v<HotValueType> &&
                                       std::is_nothrow_move_assignable_v<ColdValueType>) {
        if (!splitStorage_.erase(handle)) {
            return false;
        }
        recencyList_.unlinkSlot(handle.slotIndex);
        return true;
    }

    [[nodiscard]] std::optional<ExtractedValues> eraseAndExtract(Handle handle) {
        std::optional<ExtractedValues> extracted = splitStorage_.eraseAndExtract(handle);
        if (extracted.has_value()) {
            recencyList_.unlinkSlot(handle.slotIndex);
        }
        return extracted;
    }

    void clear() noexcept {
        recencyList_.clear();
        splitStorage_.clear();
    }

    [[nodiscard]] Handle mostRecentlyUsedHandle() const noexcept {
        const std::uint32_t headSlotIndex = recencyList_.mostRecentlyUsedSlotIndex();
        return headSlotIndex != invalidSlotIndex ? splitStorage_.handleForSlotIndex(headSlotIndex) : Handle{};
    }

    [[nodiscard]] Handle leastRecentlyUsedHandle() const noexcept {
        const std::uint32_t tailSlotIndex = recencyList_.leastRecentlyUsedSlotIndex();
        return tailSlotIndex != invalidSlotIndex ? splitStorage_.handleForSlotIndex(tailSlotIndex) : Handle{};
    }

    template <typename HotPredicateType>
    [[nodiscard]] Handle findLeastRecentlyUsedHandleMatchingHot(HotPredicateType&& predicate) const {
        std::uint32_t currentSlotIndex = recencyList_.leastRecentlyUsedSlotIndex();
        while (currentSlotIndex != invalidSlotIndex) {
            const Handle candidateHandle = splitStorage_.handleForSlotIndex(currentSlotIndex);
            const HotValueType* hotEntry = splitStorage_.findHot(candidateHandle);
            if (hotEntry != nullptr && predicate(*hotEntry)) {
                return candidateHandle;
            }
            currentSlotIndex = recencyList_.previousSlotIndex(currentSlotIndex);
        }
        return Handle{};
    }

    template <typename HotVisitorType> void forEachHotFromLeastRecentlyUsed(HotVisitorType&& visitor) const {
        std::uint32_t currentSlotIndex = recencyList_.leastRecentlyUsedSlotIndex();
        while (currentSlotIndex != invalidSlotIndex) {
            const Handle candidateHandle = splitStorage_.handleForSlotIndex(currentSlotIndex);
            const HotValueType* hotEntry = splitStorage_.findHot(candidateHandle);
            if (hotEntry != nullptr) {
                visitor(candidateHandle, *hotEntry);
            }
            currentSlotIndex = recencyList_.previousSlotIndex(currentSlotIndex);
        }
    }

    [[nodiscard]] std::span<HotValueType> hotSpan() noexcept {
        return splitStorage_.hotSpan();
    }

    [[nodiscard]] std::span<const HotValueType> hotSpan() const noexcept {
        return splitStorage_.hotSpan();
    }

    [[nodiscard]] std::span<ColdValueType> coldSpan() noexcept {
        return splitStorage_.coldSpan();
    }

    [[nodiscard]] std::span<const ColdValueType> coldSpan() const noexcept {
        return splitStorage_.coldSpan();
    }

    [[nodiscard]] HotValueType& hotAtDenseIndex(std::size_t denseIndex) noexcept {
        return splitStorage_.hotAtDenseIndex(denseIndex);
    }

    [[nodiscard]] const HotValueType& hotAtDenseIndex(std::size_t denseIndex) const noexcept {
        return splitStorage_.hotAtDenseIndex(denseIndex);
    }

    [[nodiscard]] ColdValueType& coldAtDenseIndex(std::size_t denseIndex) noexcept {
        return splitStorage_.coldAtDenseIndex(denseIndex);
    }

    [[nodiscard]] const ColdValueType& coldAtDenseIndex(std::size_t denseIndex) const noexcept {
        return splitStorage_.coldAtDenseIndex(denseIndex);
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return splitStorage_.size();
    }

    [[nodiscard]] bool empty() const noexcept {
        return splitStorage_.empty();
    }

    [[nodiscard]] std::size_t capacity() const noexcept {
        return splitStorage_.capacity();
    }

    [[nodiscard]] std::size_t coldCapacity() const noexcept {
        return splitStorage_.coldCapacity();
    }

    [[nodiscard]] std::size_t recencyLinkCapacity() const noexcept {
        return recencyList_.capacity();
    }

    [[nodiscard]] std::size_t slotCount() const noexcept {
        return splitStorage_.slotCount();
    }

  private:
    SplitHotColdSlotMap<HotValueType, ColdValueType, TagType> splitStorage_{};
    LeastRecentlyUsedSlotList recencyList_{};
};

} // namespace derivean::engine::slotMap
