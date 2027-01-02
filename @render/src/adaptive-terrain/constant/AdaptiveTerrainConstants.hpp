#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::adaptiveTerrain {

inline constexpr std::uint32_t adaptiveTerrainFrameSlotCount = 2U;
inline constexpr std::uint32_t adaptiveTerrainRootGridSide = 8U;
inline constexpr std::uint32_t adaptiveTerrainRootNodeCount = adaptiveTerrainRootGridSide * adaptiveTerrainRootGridSide;
inline constexpr std::uint32_t adaptiveTerrainMaximumLevel = 15U;
inline constexpr std::uint32_t adaptiveTerrainMaximumQueueNodes = 4096U;
inline constexpr std::uint32_t adaptiveTerrainMaximumLeafPatches = 12288U;
inline constexpr std::uint32_t adaptiveTerrainCounterWordCount = 64U;
inline constexpr std::uint32_t adaptiveTerrainIndirectDrawByteOffset = 0U;
inline constexpr std::uint32_t adaptiveTerrainIndirectDispatchByteOffset = 24U * sizeof(std::uint32_t);
inline constexpr std::uint32_t adaptiveTerrainHiZCulledCountWordOffset = 29U;
inline constexpr std::uint32_t adaptiveTerrainFrustumCulledCountWordOffset = 30U;
inline constexpr std::uint32_t adaptiveTerrainIndirectDispatchParitySlotCount = (adaptiveTerrainMaximumLevel + 2U) / 2U;
inline constexpr std::uint32_t adaptiveTerrainIndirectDispatchSlotWordStride = 8U;
inline constexpr std::uint32_t adaptiveTerrainIndirectDispatchBufferWordCount =
    adaptiveTerrainIndirectDispatchParitySlotCount * adaptiveTerrainIndirectDispatchSlotWordStride;
inline constexpr std::uint32_t adaptiveTerrainIndirectDispatchSlotByteStride =
    adaptiveTerrainIndirectDispatchSlotWordStride * sizeof(std::uint32_t);
inline constexpr std::uint32_t adaptiveTerrainIndirectCompactCommandByteOffsetInSlot = 4U * sizeof(std::uint32_t);
inline constexpr std::uint32_t adaptiveTerrainQuadtreeNodeByteSize = 16U;

// Resolution-independent angular error reference height [pixels] so 720p, 1080p, 1440p, 4K, and Retina displays
// generate identical, deterministic quadtrees with sub-pixel silhouette fidelity (zero peak morphing or sawtooth!).
inline constexpr float adaptiveTerrainCanonicalReferenceHeightPixels = 1080.0f;
inline constexpr float adaptiveTerrainTargetPatchPixels = 48.0f;
inline constexpr float adaptiveTerrainMaximumGeometricErrorPixels = 1.20f;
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
