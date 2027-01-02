#pragma once

#include "frame-arena/schema/ArenaFlatIdentifierSet.hpp"
#include "frame-arena/service/LinearArenaAllocator.hpp"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace derivean::engine::frameArena {

template <typename ElementType> using ArenaVector = std::vector<ElementType, LinearArenaAllocator<ElementType>>;

using ArenaString = std::basic_string<char, std::char_traits<char>, LinearArenaAllocator<char>>;

template <typename ElementType>
[[nodiscard]] ArenaVector<ElementType> makeArenaVector(LinearBumpArena& arena, std::size_t reserveElementCount = 0U) {
    ArenaVector<ElementType> container{LinearArenaAllocator<ElementType>(arena)};
    if (reserveElementCount > 0U) {
        container.reserve(reserveElementCount);
    }
    return container;
}

template <typename ElementType>
[[nodiscard]] ArenaVector<ElementType> makeFilledArenaVector(LinearBumpArena& arena, std::size_t elementCount,
                                                             const ElementType& initialValue = ElementType{}) {
    return ArenaVector<ElementType>(elementCount, initialValue, LinearArenaAllocator<ElementType>(arena));
}

[[nodiscard]] inline ArenaString makeArenaString(LinearBumpArena& arena, std::size_t reserveByteCount = 0U) {
    ArenaString text{LinearArenaAllocator<char>(arena)};
    if (reserveByteCount > 0U) {
        text.reserve(reserveByteCount);
    }
    return text;
}

[[nodiscard]] constexpr std::size_t hashUnsignedIdentifier(std::uint32_t identifier) noexcept {
    std::uint32_t mixed = identifier;
    mixed ^= mixed >> 16U;
    mixed *= 0x7FEB352DU;
    mixed ^= mixed >> 15U;
    mixed *= 0x846CA68BU;
    mixed ^= mixed >> 16U;
    return static_cast<std::size_t>(mixed);
}

inline void initializeArenaFlatIdentifierSet(ArenaFlatIdentifierSet& identifierSet, std::size_t expectedElementCount) {
    const std::size_t minimumBucketCount = std::max<std::size_t>(expectedElementCount * 2U, 16U);
    const std::size_t bucketCount = std::bit_ceil(minimumBucketCount);
    identifierSet.slots.assign(bucketCount, ArenaFlatIdentifierSet::emptySlotSentinel);
    identifierSet.bucketMask = bucketCount - 1U;
    identifierSet.occupiedCount = 0U;
}

[[nodiscard]] inline bool containsArenaFlatIdentifier(const ArenaFlatIdentifierSet& identifierSet,
                                                      std::uint32_t identifier) noexcept {
    if (identifier == ArenaFlatIdentifierSet::emptySlotSentinel || identifierSet.slots.empty()) {
        return false;
    }
    std::size_t slotIndex = hashUnsignedIdentifier(identifier) & identifierSet.bucketMask;
    while (true) {
        const std::uint32_t stored = identifierSet.slots[slotIndex];
        if (stored == identifier) {
            return true;
        }
        if (stored == ArenaFlatIdentifierSet::emptySlotSentinel) {
            return false;
        }
        slotIndex = (slotIndex + 1U) & identifierSet.bucketMask;
    }
}

inline bool insertArenaFlatIdentifier(ArenaFlatIdentifierSet& identifierSet, std::uint32_t identifier) {
    if (identifier == ArenaFlatIdentifierSet::emptySlotSentinel) {
        return false;
    }
    if (identifierSet.slots.empty()) {
        initializeArenaFlatIdentifierSet(identifierSet, 16U);
    } else if ((identifierSet.occupiedCount + 1U) * 10U >= identifierSet.slots.size() * 7U) {
        const std::size_t nextBucketCount = identifierSet.slots.size() * 2U;
        const std::size_t nextBucketMask = nextBucketCount - 1U;
        ArenaVector<std::uint32_t> rehashedSlots(nextBucketCount, ArenaFlatIdentifierSet::emptySlotSentinel,
                                                 identifierSet.slots.get_allocator());
        for (const std::uint32_t existing : identifierSet.slots) {
            if (existing == ArenaFlatIdentifierSet::emptySlotSentinel) {
                continue;
            }
            std::size_t targetIndex = hashUnsignedIdentifier(existing) & nextBucketMask;
            while (rehashedSlots[targetIndex] != ArenaFlatIdentifierSet::emptySlotSentinel) {
                targetIndex = (targetIndex + 1U) & nextBucketMask;
            }
            rehashedSlots[targetIndex] = existing;
        }
        identifierSet.slots = std::move(rehashedSlots);
        identifierSet.bucketMask = nextBucketMask;
    }

    std::size_t slotIndex = hashUnsignedIdentifier(identifier) & identifierSet.bucketMask;
    while (true) {
        const std::uint32_t stored = identifierSet.slots[slotIndex];
        if (stored == identifier) {
            return false;
        }
        if (stored == ArenaFlatIdentifierSet::emptySlotSentinel) {
            identifierSet.slots[slotIndex] = identifier;
            ++identifierSet.occupiedCount;
            return true;
        }
        slotIndex = (slotIndex + 1U) & identifierSet.bucketMask;
    }
}

} // namespace derivean::engine::frameArena
