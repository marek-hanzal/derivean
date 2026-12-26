#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <compare>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceVolumetricTerrain {

// Identifies a chart-aligned 16x16x16 volumetric terrain brick by its integer meter origin, edge length, and
// balanced-quadtree coarse-neighbor bitmask.
struct VolumetricTerrainBrickKey {
    std::int32_t originEastMeters = 0;
    std::int32_t originElevationMeters = 0;
    std::int32_t originSouthMeters = 0;
    std::uint32_t brickEdgeMeters = volumetricMinimumBrickEdgeMeters;
    std::uint8_t coarseEdgesMask = 0U;

    [[nodiscard]] friend bool operator==(const VolumetricTerrainBrickKey&,
                                         const VolumetricTerrainBrickKey&) noexcept = default;
    [[nodiscard]] friend auto operator<=>(const VolumetricTerrainBrickKey&,
                                          const VolumetricTerrainBrickKey&) noexcept = default;
};

struct VolumetricTerrainBrickKeyHash {
    [[nodiscard]] std::size_t operator()(const VolumetricTerrainBrickKey& key) const noexcept {
        constexpr std::uint64_t goldenMix = 0x9E3779B97F4A7C15ULL;
        const auto combineWord = [](std::uint64_t accumulator, std::uint64_t word) noexcept -> std::uint64_t {
            accumulator ^= word + goldenMix + (accumulator << 6U) + (accumulator >> 2U);
            return accumulator;
        };
        std::uint64_t state = static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.originEastMeters));
        state = combineWord(state, static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.originElevationMeters)));
        state = combineWord(state, static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.originSouthMeters)));
        state = combineWord(state, (static_cast<std::uint64_t>(key.brickEdgeMeters) << 8U) |
                                       static_cast<std::uint64_t>(key.coarseEdgesMask));
        return static_cast<std::size_t>(state);
    }
};

} // namespace derivean::engine::surfaceVolumetricTerrain
