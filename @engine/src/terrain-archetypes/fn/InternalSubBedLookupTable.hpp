#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Compact 1 KB (128 x 8 B) L1-resident lookup table of deterministic bimodal uneven sub-bed properties, keyed lazily
// per thread by strataSeed so 1T == NT bitwise parity holds with zero locks or per-voxel SplitMix64/sqrt overhead.
struct SubBedLookupEntry {
    float hardnessDelta = 0.0f;
    float tintDelta = 0.0f;
};

static_assert(sizeof(SubBedLookupEntry) == 8U);

inline constexpr std::size_t subBedLookupEntryCount = 128U;
inline constexpr std::size_t subBedLookupIndexMask = subBedLookupEntryCount - 1U;

struct ThreadLocalSubBedLookupCache {
    std::uint64_t cachedSeed = 0U;
    bool initialized = false;
    std::array<SubBedLookupEntry, subBedLookupEntryCount> entries{};
};

[[nodiscard]] inline SubBedLookupEntry computeUnevenSubBedLookupEntry(std::size_t slotIndex,
                                                                      std::uint64_t strataSeed) noexcept {
    const std::uint64_t baseHash =
        mixSplitMix64Bits(static_cast<std::uint64_t>(slotIndex) * 0x9E3779B97F4A7C15ULL ^ strataSeed);
    const std::uint64_t tintHash = mixSplitMix64Bits(baseHash ^ 0x517CC1B727220A95ULL);
    const double signedUniform = 2.0 * convertBitsToUnitDouble(baseHash) - 1.0;
    const double absoluteUniform = std::abs(signedUniform);
    const double bimodalHardnessDelta =
        std::copysign(std::lerp(std::sqrt(absoluteUniform), absoluteUniform, 0.30), signedUniform);
    const double signedTint = 2.0 * convertBitsToUnitDouble(tintHash) - 1.0;
    return SubBedLookupEntry{
        .hardnessDelta = static_cast<float>(bimodalHardnessDelta),
        .tintDelta = static_cast<float>(signedTint),
    };
}

[[nodiscard]] inline const std::array<SubBedLookupEntry, subBedLookupEntryCount>& acquireSubBedLookupTable(
    std::uint64_t strataSeed) noexcept {
    thread_local ThreadLocalSubBedLookupCache lookupCache{};
    if (!lookupCache.initialized || lookupCache.cachedSeed != strataSeed) {
        for (std::size_t slotIndex = 0U; slotIndex < subBedLookupEntryCount; ++slotIndex) {
            lookupCache.entries[slotIndex] = computeUnevenSubBedLookupEntry(slotIndex, strataSeed);
        }
        lookupCache.cachedSeed = strataSeed;
        lookupCache.initialized = true;
    }
    return lookupCache.entries;
}

} // namespace derivean::engine::terrainArchetypes::detail
