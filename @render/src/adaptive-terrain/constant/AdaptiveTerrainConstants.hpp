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
inline constexpr std::uint32_t adaptiveTerrainMaximumLeafPatches = 8192U;
inline constexpr std::uint32_t adaptiveTerrainCounterWordCount = 64U;
inline constexpr std::uint32_t adaptiveTerrainIndirectDrawByteOffset = 0U;
inline constexpr std::uint32_t adaptiveTerrainIndirectDispatchByteOffset = 24U * sizeof(std::uint32_t);
inline constexpr std::uint32_t adaptiveTerrainQuadtreeNodeByteSize = 16U;

// Resolution-independent angular error reference height [pixels] so 720p, 1080p, 1440p, 4K, and Retina displays
// generate identical, deterministic quadtrees well within every level's capacity (zero atomic-race flicker!).
inline constexpr float adaptiveTerrainCanonicalReferenceHeightPixels = 1080.0f;
inline constexpr float adaptiveTerrainTargetPatchPixels = 92.0f;
inline constexpr float adaptiveTerrainShadowCasterKeepRadiusMeters = 800.0f;

// Uniform generous 4096-child (1024-split) capacity across ALL mid/fine levels 2..14 so even narrow steep V-canyon
// ditches with walls 3 m from the camera never saturate any level's split counter or cause warp-order oscillation!
inline constexpr std::array<std::uint32_t, adaptiveTerrainMaximumLevel> adaptiveTerrainChildCapacityPerLevel{{
    256U,
    1024U,
    4096U,
    4096U,
    4096U,
    4096U,
    4096U,
    4096U,
    4096U,
    4096U,
    4096U,
    4096U,
    4096U,
    4096U,
    4096U,
}};

} // namespace derivean::render::adaptiveTerrain
