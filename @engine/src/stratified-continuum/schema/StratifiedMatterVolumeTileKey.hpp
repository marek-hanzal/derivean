#pragma once

#include <compare>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

inline constexpr std::uint32_t explicitStratifiedTileCubeFaceIndex = 0xFFFF'FFFFU;

// Planet-fixed equiangular cubed-sphere tile identifier (or explicit local patch key when cubeFaceIndex equals
// explicitStratifiedTileCubeFaceIndex) for LRU caching and deterministic mutation lookup.
struct StratifiedMatterVolumeTileKey {
    std::uint32_t cubeFaceIndex = 0U;
    std::uint32_t tileIndexEast = 0U;
    std::uint32_t tileIndexNorth = 0U;

    [[nodiscard]] friend auto operator<=>(const StratifiedMatterVolumeTileKey&,
                                          const StratifiedMatterVolumeTileKey&) noexcept = default;
};

struct StratifiedMatterVolumeTileKeyHash {
    [[nodiscard]] std::size_t operator()(const StratifiedMatterVolumeTileKey& tileKey) const noexcept {
        std::uint64_t hashValue = static_cast<std::uint64_t>(tileKey.cubeFaceIndex) * 0x9E37'79B9'7F4A'7C15ULL;
        hashValue ^= static_cast<std::uint64_t>(tileKey.tileIndexEast) * 0xBF58'476D'1CE4'E5B9ULL + 0x9E37'79B9ULL +
                     (hashValue << 6U) + (hashValue >> 2U);
        hashValue ^= static_cast<std::uint64_t>(tileKey.tileIndexNorth) * 0x94D0'49BB'1331'11EBULL + 0x9E37'79B9ULL +
                     (hashValue << 6U) + (hashValue >> 2U);
        return static_cast<std::size_t>(hashValue);
    }
};

} // namespace derivean::engine::stratifiedContinuum
