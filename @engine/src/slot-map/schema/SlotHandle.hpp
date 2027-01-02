#pragma once

#include "slot-map/constant/SlotMapConstants.hpp"
#include "slot-map/fn/SlotGenerationOperations.hpp"

#include <compare>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <type_traits>

namespace derivean::engine::slotMap {

// Strongly typed 64-bit generational handle (32-bit sparse slot index + 32-bit odd-occupied generation counter).
// Guarantees zero-valued null representation and non-zero packed 64-bit encoding for every live handle, including
// slotIndex == 0.
template <typename TagType> struct SlotHandle {
    std::uint32_t slotIndex = 0U;
    std::uint32_t generation = invalidSlotGeneration;

    [[nodiscard]] constexpr bool isNull() const noexcept {
        return generation == invalidSlotGeneration;
    }

    [[nodiscard]] constexpr bool isValid() const noexcept {
        return isOccupiedSlotGeneration(generation);
    }

    [[nodiscard]] explicit constexpr operator bool() const noexcept {
        return isValid();
    }

    [[nodiscard]] constexpr std::uint64_t toPackedUnsigned64() const noexcept {
        return packSlotHandleUnsigned64(slotIndex, generation);
    }

    [[nodiscard]] static constexpr SlotHandle fromPackedUnsigned64(std::uint64_t packedHandle) noexcept {
        const std::uint32_t unpackedGeneration = unpackSlotHandleGeneration(packedHandle);
        if (unpackedGeneration == invalidSlotGeneration) {
            return SlotHandle{};
        }
        return SlotHandle{
            .slotIndex = unpackSlotHandleIndex(packedHandle),
            .generation = unpackedGeneration,
        };
    }

    [[nodiscard]] constexpr auto operator<=>(const SlotHandle&) const noexcept = default;
};

template <typename TagType> struct SlotHandleHash {
    [[nodiscard]] std::size_t operator()(const SlotHandle<TagType>& handle) const noexcept {
        return std::hash<std::uint64_t>{}(handle.toPackedUnsigned64());
    }
};

struct SlotHandleLayoutValidationTag {};

static_assert(sizeof(SlotHandle<SlotHandleLayoutValidationTag>) == 8U);
static_assert(std::is_trivially_copyable_v<SlotHandle<SlotHandleLayoutValidationTag>>);

} // namespace derivean::engine::slotMap
