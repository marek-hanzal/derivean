#pragma once

#include "slot-map/constant/SlotMapConstants.hpp"
#include "slot-map/fn/SlotCapacityGrowth.hpp"
#include "slot-map/fn/SlotGenerationOperations.hpp"
#include "slot-map/schema/SlotHandle.hpp"
#include "slot-map/schema/SlotMapSparseEntry.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace derivean::engine::slotMap {

// Dense-sparse generational handle pool providing O(1) lookup, insertion, and swap-and-pop erasure, immunity against
// dangling/stale handles, and 100% contiguous L1-cache-friendly linear iteration over live values.
// See Deutsch (2017, WG21 P0661R0) and Frykholm (2014, Bitsquid Data-Oriented Entity System) in docs/credits.md.
template <typename ValueType, typename TagType = ValueType> struct SlotMap {
    using Handle = SlotHandle<TagType>;

    void reserve(std::size_t requestedCapacity) {
        if (requestedCapacity > static_cast<std::size_t>(maximumSlotMapCapacity)) {
            throw std::length_error("SlotMap requested capacity exceeds 32-bit slot address space");
        }
        denseValues_.reserve(requestedCapacity);
        denseToSparseSlotIndices_.reserve(requestedCapacity);
        if (requestedCapacity > sparseEntries_.capacity()) {
            sparseEntries_.reserve(requestedCapacity);
        }
    }

    template <typename... ArgumentTypes> [[nodiscard]] Handle emplace(ArgumentTypes&&... arguments) {
        const bool reuseFreeSlot = freeListHead_ != invalidSlotIndex;
        if (!reuseFreeSlot && sparseEntries_.size() >= static_cast<std::size_t>(maximumSlotMapCapacity)) {
            throw std::length_error("SlotMap sparse slot capacity exhausted");
        }

        const std::size_t targetDenseCount = denseValues_.size() + 1U;
        if (targetDenseCount > denseToSparseSlotIndices_.capacity()) {
            denseToSparseSlotIndices_.reserve(computeGeometricSlotCapacity(denseToSparseSlotIndices_.capacity(),
                                                                           targetDenseCount, maximumSlotMapCapacity));
        }
        if (!reuseFreeSlot && sparseEntries_.size() == sparseEntries_.capacity()) {
            sparseEntries_.reserve(computeGeometricSlotCapacity(sparseEntries_.capacity(), sparseEntries_.size() + 1U,
                                                                maximumSlotMapCapacity));
        }

        // Construct the dense value before mutating sparse slots or free-list links for strong exception safety.
        const auto allocatedDenseIndex = static_cast<std::uint32_t>(denseValues_.size());
        denseValues_.emplace_back(std::forward<ArgumentTypes>(arguments)...);

        std::uint32_t allocatedSlotIndex = invalidSlotIndex;
        std::uint32_t assignedGeneration = invalidSlotGeneration;
        if (reuseFreeSlot) {
            allocatedSlotIndex = freeListHead_;
            SlotMapSparseEntry& reusedEntry = sparseEntries_[allocatedSlotIndex];
            freeListHead_ = reusedEntry.denseIndexOrNextFree;
            assignedGeneration = advanceSlotGenerationOnAcquire(reusedEntry.generation);
            reusedEntry.denseIndexOrNextFree = allocatedDenseIndex;
            reusedEntry.generation = assignedGeneration;
        } else {
            allocatedSlotIndex = static_cast<std::uint32_t>(sparseEntries_.size());
            assignedGeneration = initialOccupiedSlotGeneration;
            sparseEntries_.push_back(SlotMapSparseEntry{
                .denseIndexOrNextFree = allocatedDenseIndex,
                .generation = assignedGeneration,
            });
        }
        denseToSparseSlotIndices_.push_back(allocatedSlotIndex);

        return Handle{
            .slotIndex = allocatedSlotIndex,
            .generation = assignedGeneration,
        };
    }

    [[nodiscard]] Handle insert(const ValueType& value) {
        return emplace(value);
    }

    [[nodiscard]] Handle insert(ValueType&& value) {
        return emplace(std::move(value));
    }

    [[nodiscard]] bool contains(Handle handle) const noexcept {
        return handle.isValid() && static_cast<std::size_t>(handle.slotIndex) < sparseEntries_.size() &&
               sparseEntries_[handle.slotIndex].generation == handle.generation;
    }

    [[nodiscard]] ValueType* find(Handle handle) noexcept {
        return contains(handle) ? &denseValues_[sparseEntries_[handle.slotIndex].denseIndexOrNextFree] : nullptr;
    }

    [[nodiscard]] const ValueType* find(Handle handle) const noexcept {
        return contains(handle) ? &denseValues_[sparseEntries_[handle.slotIndex].denseIndexOrNextFree] : nullptr;
    }

    [[nodiscard]] std::optional<std::uint32_t> denseIndexOf(Handle handle) const noexcept {
        return contains(handle) ? std::optional<std::uint32_t>{sparseEntries_[handle.slotIndex].denseIndexOrNextFree}
                                : std::nullopt;
    }

    [[nodiscard]] Handle handleAtDenseIndex(std::size_t denseIndex) const noexcept {
        if (denseIndex >= denseToSparseSlotIndices_.size()) {
            return Handle{};
        }
        const std::uint32_t slotIndex = denseToSparseSlotIndices_[denseIndex];
        return Handle{
            .slotIndex = slotIndex,
            .generation = sparseEntries_[slotIndex].generation,
        };
    }

    [[nodiscard]] Handle handleForSlotIndex(std::uint32_t slotIndex) const noexcept {
        if (static_cast<std::size_t>(slotIndex) >= sparseEntries_.size()) {
            return Handle{};
        }
        const std::uint32_t generation = sparseEntries_[slotIndex].generation;
        if (!isOccupiedSlotGeneration(generation)) {
            return Handle{};
        }
        return Handle{
            .slotIndex = slotIndex,
            .generation = generation,
        };
    }

    bool erase(Handle handle) noexcept(std::is_nothrow_move_assignable_v<ValueType>) {
        if (!contains(handle)) {
            return false;
        }
        eraseValidatedSlot(handle.slotIndex);
        return true;
    }

    [[nodiscard]] std::optional<ValueType> eraseAndExtract(Handle handle) {
        if (!contains(handle)) {
            return std::nullopt;
        }
        const std::uint32_t denseIndex = sparseEntries_[handle.slotIndex].denseIndexOrNextFree;
        std::optional<ValueType> extracted(std::move(denseValues_[denseIndex]));
        eraseValidatedSlot(handle.slotIndex);
        return extracted;
    }

    void clear() noexcept {
        for (const std::uint32_t slotIndex : denseToSparseSlotIndices_) {
            releaseSparseSlot(slotIndex);
        }
        denseValues_.clear();
        denseToSparseSlotIndices_.clear();
    }

    [[nodiscard]] std::span<ValueType> values() noexcept {
        return denseValues_;
    }

    [[nodiscard]] std::span<const ValueType> values() const noexcept {
        return denseValues_;
    }

    [[nodiscard]] ValueType* begin() noexcept {
        return denseValues_.data();
    }

    [[nodiscard]] const ValueType* begin() const noexcept {
        return denseValues_.data();
    }

    [[nodiscard]] const ValueType* cbegin() const noexcept {
        return denseValues_.data();
    }

    [[nodiscard]] ValueType* end() noexcept {
        return denseValues_.data() + denseValues_.size();
    }

    [[nodiscard]] const ValueType* end() const noexcept {
        return denseValues_.data() + denseValues_.size();
    }

    [[nodiscard]] const ValueType* cend() const noexcept {
        return denseValues_.data() + denseValues_.size();
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return denseValues_.size();
    }

    [[nodiscard]] bool empty() const noexcept {
        return denseValues_.empty();
    }

    [[nodiscard]] std::size_t capacity() const noexcept {
        return denseValues_.capacity();
    }

    [[nodiscard]] std::size_t slotCount() const noexcept {
        return sparseEntries_.size();
    }

    [[nodiscard]] bool hasVacantReusableSlot() const noexcept {
        return freeListHead_ != invalidSlotIndex;
    }

    [[nodiscard]] std::uint32_t retiredSlotCount() const noexcept {
        return retiredSlotCount_;
    }

  private:
    void eraseValidatedSlot(std::uint32_t slotIndex) noexcept(std::is_nothrow_move_assignable_v<ValueType>) {
        const std::uint32_t denseIndex = sparseEntries_[slotIndex].denseIndexOrNextFree;
        const auto lastDenseIndex = static_cast<std::uint32_t>(denseValues_.size() - 1U);
        if (denseIndex != lastDenseIndex) {
            denseValues_[denseIndex] = std::move(denseValues_[lastDenseIndex]);
            const std::uint32_t movedSlotIndex = denseToSparseSlotIndices_[lastDenseIndex];
            denseToSparseSlotIndices_[denseIndex] = movedSlotIndex;
            sparseEntries_[movedSlotIndex].denseIndexOrNextFree = denseIndex;
        }
        denseValues_.pop_back();
        denseToSparseSlotIndices_.pop_back();
        releaseSparseSlot(slotIndex);
    }

    void releaseSparseSlot(std::uint32_t slotIndex) noexcept {
        SlotMapSparseEntry& sparseEntry = sparseEntries_[slotIndex];
        const std::uint32_t nextGeneration = advanceSlotGenerationOnRelease(sparseEntry.generation);
        sparseEntry.generation = nextGeneration;
        if (isRetiredSlotGeneration(nextGeneration)) {
            sparseEntry.denseIndexOrNextFree = invalidSlotIndex;
            ++retiredSlotCount_;
        } else {
            sparseEntry.denseIndexOrNextFree = freeListHead_;
            freeListHead_ = slotIndex;
        }
    }

    std::vector<SlotMapSparseEntry> sparseEntries_{};
    std::vector<ValueType> denseValues_{};
    std::vector<std::uint32_t> denseToSparseSlotIndices_{};
    std::uint32_t freeListHead_ = invalidSlotIndex;
    std::uint32_t retiredSlotCount_ = 0U;
};

} // namespace derivean::engine::slotMap
