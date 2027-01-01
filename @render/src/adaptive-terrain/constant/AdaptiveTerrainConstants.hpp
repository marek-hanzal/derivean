#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::adaptiveTerrain {

inline constexpr std::uint32_t adaptiveTerrainRootGridSide = 8U;
inline constexpr std::uint32_t adaptiveTerrainRootNodeCount = adaptiveTerrainRootGridSide * adaptiveTerrainRootGridSide;
inline constexpr std::uint32_t adaptiveTerrainMaximumLevel = 15U;
inline constexpr std::uint32_t adaptiveTerrainMaximumQueueNodes = 16384U;
inline constexpr std::uint32_t adaptiveTerrainMaximumLeafPatches = 16384U;
inline constexpr std::uint32_t adaptiveTerrainCounterWordCount = 32U;
inline constexpr std::uint32_t adaptiveTerrainIndirectDrawByteOffset = 0U;
inline constexpr std::uint32_t adaptiveTerrainIndirectDispatchByteOffset = 24U * sizeof(std::uint32_t);
inline constexpr std::uint32_t adaptiveTerrainQuadtreeNodeByteSize = 16U;

// Target projected screen-space width [pixels] of an 8x8-quad adaptive patch on flat terrain (~6 px per triangle
// edge on flat plains, scaling down to ~2.0 px per edge on steep canyon rims & ridges via 3x relief priority).
inline constexpr float adaptiveTerrainTargetPatchPixels = 48.0f;
inline constexpr float adaptiveTerrainShadowCasterKeepRadiusMeters = 1200.0f;

// Mathematically overflow-proof per-level child queue capacities across levels 0..14:
// sum == 21,760 (5,440 max splits) -> total leaves <= 64 + 3 * 5,440 = 16,384 == adaptiveTerrainMaximumLeafPatches!
inline constexpr std::array<std::uint32_t, adaptiveTerrainMaximumLevel> adaptiveTerrainChildCapacityPerLevel{{
    256U,
    512U,
    1024U,
    1536U,
    2048U,
    2048U,
    2048U,
    2048U,
    2048U,
    2048U,
    1792U,
    1536U,
    1280U,
    1024U,
    512U,
}};

} // namespace derivean::render::adaptiveTerrain
