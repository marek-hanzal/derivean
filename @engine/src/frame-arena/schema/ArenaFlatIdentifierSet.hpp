#pragma once

#include "frame-arena/service/LinearArenaAllocator.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::frameArena {

// Open-addressed contiguous flat hash set of 32-bit unsigned identifiers allocated in a LinearBumpArena.
// Replaces per-call std::unordered_set<std::uint32_t> node allocations in traversal hot paths.
struct ArenaFlatIdentifierSet {
    static constexpr std::uint32_t emptySlotSentinel = std::numeric_limits<std::uint32_t>::max();

    std::vector<std::uint32_t, LinearArenaAllocator<std::uint32_t>> slots;
    std::size_t bucketMask = 0U;
    std::size_t occupiedCount = 0U;

    explicit ArenaFlatIdentifierSet(LinearBumpArena& arena) noexcept
        : slots(LinearArenaAllocator<std::uint32_t>(arena)) {
    }
};

} // namespace derivean::engine::frameArena
