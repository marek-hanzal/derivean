#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::render::gpuMeshlets {

// Uniform 8x8-quad GPU terrain meshlet geometry (128 surface triangles + 64 watertight perimeter skirt triangles =
// 192 triangles = 576 uint16 indices, 81 surface + 32 skirt = 113 vertices). Shared static 1,152-byte index table!
inline constexpr std::uint32_t gpuTerrainMeshletQuadsPerSide = 8U;
inline constexpr std::uint32_t gpuTerrainMeshletGridPointsPerSide = gpuTerrainMeshletQuadsPerSide + 1U;
inline constexpr std::uint32_t gpuTerrainMeshletSurfaceVertexCount =
    gpuTerrainMeshletGridPointsPerSide * gpuTerrainMeshletGridPointsPerSide;
inline constexpr std::uint32_t gpuTerrainMeshletSkirtVertexCount = 4U * gpuTerrainMeshletQuadsPerSide;
inline constexpr std::uint32_t gpuTerrainMeshletTotalVertexCount =
    gpuTerrainMeshletSurfaceVertexCount + gpuTerrainMeshletSkirtVertexCount;
inline constexpr std::uint32_t gpuTerrainMeshletSurfaceTriangleCount =
    gpuTerrainMeshletQuadsPerSide * gpuTerrainMeshletQuadsPerSide * 2U;
inline constexpr std::uint32_t gpuTerrainMeshletSkirtTriangleCount = 4U * gpuTerrainMeshletQuadsPerSide * 2U;
inline constexpr std::uint32_t gpuTerrainMeshletTotalTriangleCount =
    gpuTerrainMeshletSurfaceTriangleCount + gpuTerrainMeshletSkirtTriangleCount;
inline constexpr std::uint32_t gpuTerrainMeshletTotalIndexCount = gpuTerrainMeshletTotalTriangleCount * 3U;

// 14 concentric world-snapped nested meshlet rings (32x32 meshlets per ring with exact 16x16 inner hole aligned to
// Ring r-1): M_0 = 10 m (1.25 m vertex spacing, +-160 m) -> M_13 = 81,920 m (+-1,310 km planetary horizon).
inline constexpr std::uint32_t gpuTerrainMeshletRingGridSide = 32U;
inline constexpr std::uint32_t gpuTerrainMeshletInnerHoleSide = 16U;
inline constexpr std::uint32_t gpuTerrainMeshletRingZeroCount =
    gpuTerrainMeshletRingGridSide * gpuTerrainMeshletRingGridSide;
inline constexpr std::uint32_t gpuTerrainMeshletOuterRingCount =
    gpuTerrainMeshletRingZeroCount - gpuTerrainMeshletInnerHoleSide * gpuTerrainMeshletInnerHoleSide;
inline constexpr std::uint32_t gpuTerrainMeshletRingCount = 14U;
inline constexpr std::uint32_t gpuTerrainMeshletTotalCount =
    gpuTerrainMeshletRingZeroCount + (gpuTerrainMeshletRingCount - 1U) * gpuTerrainMeshletOuterRingCount;
inline constexpr float gpuTerrainMeshletBaseEdgeMeters = 10.0f;

// Indirect draw slots: Pass 1 (NoCutout Early-Z, Band A Cutout Rim) + Pass 2 disoccluded (NoCutout Early-Z, Cutout).
inline constexpr std::uint32_t gpuTerrainIndirectSlotCameraPassOneNoCutout = 0U;
inline constexpr std::uint32_t gpuTerrainIndirectSlotCameraPassOneCutout = 1U;
inline constexpr std::uint32_t gpuTerrainIndirectSlotCameraPassTwoNoCutout = 2U;
inline constexpr std::uint32_t gpuTerrainIndirectSlotCameraPassTwoCutout = 3U;
inline constexpr std::uint32_t gpuTerrainIndirectSlotCount = 4U;

// Cull counter buffer layout (20 uint32 words = 80 bytes, 16-byte aligned for indirect compute dispatches):
// [0..3]   : occludedCandidateCount + reserved counters
// [4..7]   : Pass 1 Software Rasterizer SDL_GPUIndirectDispatchCommand {swCount1, 1, 1, 0} (byte offset 16)
// [8..11]  : Pass 2 Software Rasterizer SDL_GPUIndirectDispatchCommand {swCount2, 1, 1, 0} (byte offset 32)
// [12..15] : ClearSoftwareVisibilityBuffer SDL_GPUIndirectDispatchCommand {clearGroupsX, 1, 1, 0} (byte offset 48)
// [16..19] : Tight screen-space bounding rect [minX, minY, maxX, maxY] of SW-routed meshlets (byte offset 64)
inline constexpr std::uint32_t gpuTerrainCullCounterWordCount = 20U;
inline constexpr std::uint32_t gpuTerrainSoftwarePassOneDispatchWordOffset = 4U;
inline constexpr std::uint32_t gpuTerrainSoftwarePassTwoDispatchWordOffset = 8U;
inline constexpr std::uint32_t gpuTerrainSoftwareClearDispatchWordOffset = 12U;
inline constexpr std::uint32_t gpuTerrainSoftwarePassOneDispatchByteOffset =
    gpuTerrainSoftwarePassOneDispatchWordOffset * sizeof(std::uint32_t);
inline constexpr std::uint32_t gpuTerrainSoftwarePassTwoDispatchByteOffset =
    gpuTerrainSoftwarePassTwoDispatchWordOffset * sizeof(std::uint32_t);
inline constexpr std::uint32_t gpuTerrainSoftwareClearDispatchByteOffset =
    gpuTerrainSoftwareClearDispatchWordOffset * sizeof(std::uint32_t);

// Default Nanite-style screen-space thresholds for routing micro-triangle meshlets to the compute software rasterizer
// (Karis, Stubbe & Wihlidal, SIGGRAPH 2021; docs/credits.md).
inline constexpr float gpuTerrainSoftwareRasterDefaultMaximumTriangleSpanPixels = 2.5f;
inline constexpr float gpuTerrainSoftwareRasterDefaultMaximumMeshletExtentPixels = 96.0f;
inline constexpr float gpuTerrainSoftwareRasterMaximumSafeExtentPixels = 112.0f;

inline constexpr std::uint32_t gpuTerrainCullModeFrustumOnly = 0U;
inline constexpr std::uint32_t gpuTerrainCullModeCameraPassOnePreviousHiZ = 1U;
inline constexpr std::uint32_t gpuTerrainCullModeCameraPassTwoCurrentHiZ = 2U;

inline constexpr std::uint32_t gpuTerrainDescriptorFlagActive = 1U;
inline constexpr std::uint32_t gpuTerrainDescriptorFlagOuterWest = 2U;
inline constexpr std::uint32_t gpuTerrainDescriptorFlagOuterEast = 4U;
inline constexpr std::uint32_t gpuTerrainDescriptorFlagOuterNorth = 8U;
inline constexpr std::uint32_t gpuTerrainDescriptorFlagOuterSouth = 16U;
inline constexpr std::uint32_t gpuTerrainDescriptorFlagHasMoltenPlate = 32U;

inline constexpr std::size_t gpuTerrainMeshletMaximumAllowedGpuBytes = 128ULL * 1024ULL * 1024ULL;

static_assert(gpuTerrainMeshletSurfaceVertexCount == 81U);
static_assert(gpuTerrainMeshletTotalVertexCount == 113U);
static_assert(gpuTerrainMeshletTotalTriangleCount == 192U);
static_assert(gpuTerrainMeshletTotalIndexCount == 576U);
static_assert(gpuTerrainMeshletRingZeroCount == 1024U);
static_assert(gpuTerrainMeshletOuterRingCount == 768U);
static_assert(gpuTerrainMeshletTotalCount == 11008U);

} // namespace derivean::render::gpuMeshlets
