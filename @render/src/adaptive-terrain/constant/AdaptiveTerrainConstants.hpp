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

// Two-queue HW/SW rasterizer indirect command buffer layout (20 uint32 words = 80 bytes, 16-byte aligned):
// [0..4]   : Hardware SDL_GPUIndexedIndirectDrawCommand {576, hwLeafCount, 0, 0, 0} (byte offset 0)
// [6]      : Frustum-skipped shadow-only leaf count
// [7]      : Active leaf count snapshot
// [8..10]  : Software Rasterizer SDL_GPUIndirectDispatchCommand {swLeafCount, 1, 1} (byte offset 32)
// [12..14] : ClearSoftwareVisibilityBuffer SDL_GPUIndirectDispatchCommand {clearGroupsX, 1, 1} (byte offset 48)
// [16..19] : Tight screen-space bounding rect [minX, minY, maxX, maxY] of SW-routed leaves (byte offset 64)
inline constexpr std::uint32_t adaptiveTerrainRasterQueueCommandWordCount = 20U;
inline constexpr std::uint32_t adaptiveTerrainRasterQueueHardwareInstanceWordOffset = 1U;
inline constexpr std::uint32_t adaptiveTerrainRasterQueueSkippedShadowWordOffset = 6U;
inline constexpr std::uint32_t adaptiveTerrainRasterQueueSoftwareDispatchWordOffset = 8U;
inline constexpr std::uint32_t adaptiveTerrainRasterQueueClearDispatchWordOffset = 12U;
inline constexpr std::uint32_t adaptiveTerrainRasterQueueHardwareDrawByteOffset = 0U;
inline constexpr std::uint32_t adaptiveTerrainRasterQueueSoftwareDispatchByteOffset =
    adaptiveTerrainRasterQueueSoftwareDispatchWordOffset * sizeof(std::uint32_t);
inline constexpr std::uint32_t adaptiveTerrainRasterQueueClearDispatchByteOffset =
    adaptiveTerrainRasterQueueClearDispatchWordOffset * sizeof(std::uint32_t);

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
