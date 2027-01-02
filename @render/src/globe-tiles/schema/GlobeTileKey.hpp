#pragma once

#include <compare>
#include <cstddef>
#include <cstdint>
#include <flat_map>

namespace derivean::render::world {

// Unique equiangular cubed-sphere quadtree tile identifier across faces [0..5] and levels [0..12].
struct GlobeTileKey {
    std::uint8_t cubeFaceIndex = 0U;
    std::uint8_t levelOfDetail = 0U;
    std::uint16_t tileColumn = 0U;
    std::uint16_t tileRow = 0U;

    [[nodiscard]] constexpr bool operator==(const GlobeTileKey& other) const noexcept = default;
};

[[nodiscard]] constexpr std::uint64_t packGlobeTileKeyBits(const GlobeTileKey& key) noexcept {
    return (static_cast<std::uint64_t>(key.cubeFaceIndex) << 40U) |
           (static_cast<std::uint64_t>(key.levelOfDetail) << 32U) | (static_cast<std::uint64_t>(key.tileRow) << 16U) |
           static_cast<std::uint64_t>(key.tileColumn);
}

[[nodiscard]] constexpr std::strong_ordering operator<=>(const GlobeTileKey& left, const GlobeTileKey& right) noexcept {
    return packGlobeTileKeyBits(left) <=> packGlobeTileKeyBits(right);
}

using GlobeTileResidentSliceMap = std::flat_map<GlobeTileKey, std::uint32_t>;

[[nodiscard]] constexpr GlobeTileKey makeParentGlobeTileKey(const GlobeTileKey& key) noexcept {
    if (key.levelOfDetail == 0U) {
        return key;
    }
    return GlobeTileKey{
        .cubeFaceIndex = key.cubeFaceIndex,
        .levelOfDetail = static_cast<std::uint8_t>(key.levelOfDetail - 1U),
        .tileColumn = static_cast<std::uint16_t>(key.tileColumn >> 1U),
        .tileRow = static_cast<std::uint16_t>(key.tileRow >> 1U),
    };
}

struct GlobeTileKeyHash {
    [[nodiscard]] std::size_t operator()(const GlobeTileKey& key) const noexcept {
        // SplitMix64 finalizer (Steele, Lea & Flood 2014, docs/credits.md).
        std::uint64_t value = packGlobeTileKeyBits(key);
        value ^= value >> 30U;
        value *= 0xBF58476D1CE4E5B9ULL;
        value ^= value >> 27U;
        value *= 0x94D049BB133111EBULL;
        value ^= value >> 31U;
        return static_cast<std::size_t>(value);
    }
};

} // namespace derivean::render::world
