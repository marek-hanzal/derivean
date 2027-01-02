#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::adaptiveTerrain {

inline constexpr std::uint32_t adaptiveTerrainFrameSlotCount = 2U;
inline constexpr std::uint32_t adaptiveTerrainRootGridSide = 8U;
inline constexpr std::uint32_t adaptiveTerrainRootNodeCount = adaptiveTerrainRootGridSide * adaptiveTerrainRootGridSide;
inline constexpr std::uint32_t adaptiveTerrainMaximumLevel = 15U;
inline constexpr std::uint32_t adaptiveTerrainMaximumQueueNodes = 8192U;
inline constexpr std::uint32_t adaptiveTerrainMaximumLeafPatches = 20480U;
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

// Clamped viewport reference height bounds [pixels] and tight SSE/geometric-error criteria (3.0 px/quad nominal,
// 0.50 px max geometric error) delivering 2x linear / 4x areal density everywhere without altitude caps.
inline constexpr float adaptiveTerrainMinimumReferenceHeightPixels = 720.0f;
inline constexpr float adaptiveTerrainCanonicalReferenceHeightPixels = 1080.0f;
inline constexpr float adaptiveTerrainMaximumReferenceHeightPixels = 2160.0f;
inline constexpr float adaptiveTerrainTargetPatchPixels = 24.0f;
inline constexpr float adaptiveTerrainMaximumGeometricErrorPixels = 0.50f;
inline constexpr float adaptiveTerrainShadowCasterKeepRadiusMeters = 800.0f;

// Generous 8192-child (2048-split) capacity across ALL mid/fine levels 3..14 matching 20,480 leaf budget cleanly.
inline constexpr std::array<std::uint32_t, adaptiveTerrainMaximumLevel> adaptiveTerrainChildCapacityPerLevel{{
    256U,
    1024U,
    4096U,
    8192U,
    8192U,
    8192U,
    8192U,
    8192U,
    8192U,
    8192U,
    8192U,
    8192U,
    8192U,
    8192U,
    8192U,
}};

} // namespace derivean::render::adaptiveTerrain
