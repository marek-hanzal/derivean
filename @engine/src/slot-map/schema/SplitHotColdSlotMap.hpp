#pragma once

#include "slot-map/constant/SlotMapConstants.hpp"
#include "slot-map/fn/SlotCapacityGrowth.hpp"
#include "slot-map/schema/SlotMap.hpp"
#include "slot-map/schema/SplitHotColdValues.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace derivean::engine::slotMap {

// Generational hot/cold split handle pool layered over SlotMap<HotValueType, TagType>:
// - hotSpan() traverses strictly contiguous HotValueType[] with zero cold metadata polluting L1 cache lines;
// - findCold(handle) and coldAtDenseIndex(denseIndex) address the lockstep parallel ColdValueType[] strictly on cold
//   paths (inspector queries, setup/teardown, eviction, or diagnostics);
// - swap-and-pop removal keeps hotValues_, coldValues_, and denseToSparseSlotIndices_ 100% synchronized.
template <typename HotValueType, typename ColdValueType, typename TagType = HotValueType> struct SplitHotColdSlotMap {
    using Handle = SlotHandle<TagType>;
    using ExtractedValues = SplitHotColdValues<HotValueType, ColdValueType>;

    void reserve(std::size_t requestedCapacity) {
        if (requestedCapacity > static_cast<std::size_t>(maximumSlotMapCapacity)) {
            throw std::length_error("SplitHotColdSlotMap requested capacity exceeds 32-bit slot address space");
        }
        hotStorage_.reserve(requestedCapacity);
        coldValues_.reserve(requestedCapacity);
    }

    template <typename HotArgumentType, typename ColdArgumentType>
    [[nodiscard]] Handle emplace(HotArgumentType&& hotValue, ColdArgumentType&& coldValue) {
        const std::size_t targetDenseCount = coldValues_.size() + 1U;
        if (targetDenseCount > static_cast<std::size_t>(maximumSlotMapCapacity)) {
            throw std::length_error("SplitHotColdSlotMap dense capacity exhausted");
        }
        if (targetDenseCount > coldValues_.capacity()) {
            coldValues_.reserve(
                computeGeometricSlotCapacity(coldValues_.capacity(), targetDenseCount, maximumSlotMapCapacity));
        }
        coldValues_.emplace_back(std::forward<ColdArgumentType>(coldValue));
        try {
            return hotStorage_.emplace(std::forward<HotArgumentType>(hotValue));
        } catch (...) {
            coldValues_.pop_back();
            throw;
        }
    }

    [[nodiscard]] Handle insert(const HotValueType& hotValue, const ColdValueType& coldValue) {
        return emplace(hotValue, coldValue);
    }

    [[nodiscard]] Handle insert(const HotValueType& hotValue, ColdValueType&& coldValue) {
        return emplace(hotValue, std::move(coldValue));
    }

    [[nodiscard]] Handle insert(HotValueType&& hotValue, ColdValueType&& coldValue) {
        return emplace(std::move(hotValue), std::move(coldValue));
    }

    [[nodiscard]] bool contains(Handle handle) const noexcept {
        return hotStorage_.contains(handle);
    }

    [[nodiscard]] HotValueType* findHot(Handle handle) noexcept {
        return hotStorage_.find(handle);
    }

    [[nodiscard]] const HotValueType* findHot(Handle handle) const noexcept {
        return hotStorage_.find(handle);
    }

    [[nodiscard]] ColdValueType* findCold(Handle handle) noexcept {
        const std::optional<std::uint32_t> denseIndex = hotStorage_.denseIndexOf(handle);
        return denseIndex.has_value() ? &coldValues_[*denseIndex] : nullptr;
    }

    [[nodiscard]] const ColdValueType* findCold(Handle handle) const noexcept {
        const std::optional<std::uint32_t> denseIndex = hotStorage_.denseIndexOf(handle);
        return denseIndex.has_value() ? &coldValues_[*denseIndex] : nullptr;
    }

    [[nodiscard]] std::optional<std::uint32_t> denseIndexOf(Handle handle) const noexcept {
        return hotStorage_.denseIndexOf(handle);
    }

    [[nodiscard]] Handle handleAtDenseIndex(std::size_t denseIndex) const noexcept {
        return hotStorage_.handleAtDenseIndex(denseIndex);
    }

    [[nodiscard]] Handle handleForSlotIndex(std::uint32_t slotIndex) const noexcept {
        return hotStorage_.handleForSlotIndex(slotIndex);
    }

    bool erase(Handle handle) noexcept(std::is_nothrow_move_assignable_v<HotValueType> &&
                                       std::is_nothrow_move_assignable_v<ColdValueType>) {
        const std::optional<std::uint32_t> denseIndexOptional = hotStorage_.denseIndexOf(handle);
        if (!denseIndexOptional.has_value()) {
            return false;
        }
        const std::uint32_t denseIndex = *denseIndexOptional;
        const auto lastDenseIndex = static_cast<std::uint32_t>(coldValues_.size() - 1U);
        if constexpr (std::is_nothrow_move_assignable_v<ColdValueType>) {
            if (!hotStorage_.erase(handle)) {
                return false;
            }
            if (denseIndex != lastDenseIndex) {
                coldValues_[denseIndex] = std::move(coldValues_[lastDenseIndex]);
            }
            coldValues_.pop_back();
            return true;
        } else {
            // Move cold tail before erasing hot, and pop_back cold ONLY after hotStorage_.erase succeeds, so even
            // when both HotValueType and ColdValueType have throwing move-assignment, hotStorage_.size() ==
            // coldValues_.size() always holds.
            if (denseIndex != lastDenseIndex) {
                coldValues_[denseIndex] = std::move(coldValues_[lastDenseIndex]);
            }
            if (!hotStorage_.erase(handle)) {
                return false;
            }
            coldValues_.pop_back();
            return true;
        }
    }

    [[nodiscard]] std::optional<ExtractedValues> eraseAndExtract(Handle handle) noexcept(
        std::is_nothrow_move_constructible_v<HotValueType> && std::is_nothrow_move_assignable_v<HotValueType> &&
        std::is_nothrow_move_constructible_v<ColdValueType> && std::is_nothrow_move_assignable_v<ColdValueType>) {
        const std::optional<std::uint32_t> denseIndexOptional = hotStorage_.denseIndexOf(handle);
        if (!denseIndexOptional.has_value()) {
            return std::nullopt;
        }
        const std::uint32_t denseIndex = *denseIndexOptional;
        // Extract both payloads before shrinking either dense vector so a throwing move-constructor or throwing
        // swap-and-pop assignment never desynchronizes hotStorage_.size() and coldValues_.size().
        std::optional<ExtractedValues> extracted(std::in_place, std::move(hotStorage_.values()[denseIndex]),
                                                 std::move(coldValues_[denseIndex]));
        static_cast<void>(erase(handle));
        return extracted;
    }

    void clear() noexcept {
        hotStorage_.clear();
        coldValues_.clear();
    }

    [[nodiscard]] std::span<HotValueType> hotSpan() noexcept {
        return hotStorage_.values();
    }

    [[nodiscard]] std::span<const HotValueType> hotSpan() const noexcept {
        return hotStorage_.values();
    }

    [[nodiscard]] std::span<ColdValueType> coldSpan() noexcept {
        return coldValues_;
    }

    [[nodiscard]] std::span<const ColdValueType> coldSpan() const noexcept {
        return coldValues_;
    }

    [[nodiscard]] HotValueType& hotAtDenseIndex(std::size_t denseIndex) noexcept {
        return hotStorage_.values()[denseIndex];
    }

    [[nodiscard]] const HotValueType& hotAtDenseIndex(std::size_t denseIndex) const noexcept {
        return hotStorage_.values()[denseIndex];
    }

    [[nodiscard]] ColdValueType& coldAtDenseIndex(std::size_t denseIndex) noexcept {
        return coldValues_[denseIndex];
    }

    [[nodiscard]] const ColdValueType& coldAtDenseIndex(std::size_t denseIndex) const noexcept {
        return coldValues_[denseIndex];
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return hotStorage_.size();
    }

    [[nodiscard]] bool empty() const noexcept {
        return hotStorage_.empty();
    }

    [[nodiscard]] std::size_t capacity() const noexcept {
        return hotStorage_.capacity();
    }

    [[nodiscard]] std::size_t coldCapacity() const noexcept {
        return coldValues_.capacity();
    }

    [[nodiscard]] std::size_t slotCount() const noexcept {
        return hotStorage_.slotCount();
    }

    [[nodiscard]] bool hasVacantReusableSlot() const noexcept {
        return hotStorage_.hasVacantReusableSlot();
    }

    [[nodiscard]] std::uint32_t retiredSlotCount() const noexcept {
        return hotStorage_.retiredSlotCount();
    }

  private:
    SlotMap<HotValueType, TagType> hotStorage_{};
    std::vector<ColdValueType> coldValues_{};
};

} // namespace derivean::engine::slotMap
