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
inline constexpr float adaptiveTerrainTargetPatchPixels = 92.0f;
inline constexpr float adaptiveTerrainShadowCasterKeepRadiusMeters = 11000.0f;

// Uniform generous 2048-child (512-split) capacity across ALL levels 2..14 — including close-up Levels 11..14!
// Prevents warp-order atomic-race oscillation even when standing inside a narrow steep V-gorge surrounded by
// 100 m vertical cliff walls filling 90% of the screen.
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
    2048U,
    2048U,
    2048U,
    2048U,
}};

} // namespace derivean::render::adaptiveTerrain
