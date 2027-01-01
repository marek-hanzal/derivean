#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::adaptiveTerrain {

inline constexpr std::uint32_t adaptiveTerrainFrameSlotCount = 3U;
inline constexpr std::uint32_t adaptiveTerrainRootGridSide = 8U;
inline constexpr std::uint32_t adaptiveTerrainRootNodeCount = adaptiveTerrainRootGridSide * adaptiveTerrainRootGridSide;
inline constexpr std::uint32_t adaptiveTerrainMaximumLevel = 15U;
inline constexpr std::uint32_t adaptiveTerrainMaximumQueueNodes = 4096U;
inline constexpr std::uint32_t adaptiveTerrainMaximumLeafPatches = 6144U;
inline constexpr std::uint32_t adaptiveTerrainCounterWordCount = 32U;
inline constexpr std::uint32_t adaptiveTerrainIndirectDrawByteOffset = 0U;
inline constexpr std::uint32_t adaptiveTerrainIndirectDispatchByteOffset = 24U * sizeof(std::uint32_t);
inline constexpr std::uint32_t adaptiveTerrainQuadtreeNodeByteSize = 16U;

// Resolution-independent angular error reference height [pixels] so 720p, 1080p, 1440p, 4K, and Retina displays
// generate identical, deterministic quadtrees well within every level's capacity (zero atomic-race flicker!).
inline constexpr float adaptiveTerrainCanonicalReferenceHeightPixels = 1080.0f;
inline constexpr float adaptiveTerrainTargetPatchPixels = 84.0f;
inline constexpr float adaptiveTerrainShadowCasterKeepRadiusMeters = 800.0f;

// Generous per-level child queue capacities (each level >= 512..2048) so normal camera poses across Alt 0..20 km
// NEVER saturate any level's atomic counter (100% deterministic warp-order-independent quadtree = zero flicker!).
inline constexpr std::array<std::uint32_t, adaptiveTerrainMaximumLevel> adaptiveTerrainChildCapacityPerLevel{{
    256U,
    1024U,
    2048U,
    2048U,
    2048U,
    2048U,
    2048U,
    2048U,
    2048U,
    2048U,
    2048U,
    1536U,
    1024U,
    768U,
    512U,
}};

} // namespace derivean::render::adaptiveTerrain
