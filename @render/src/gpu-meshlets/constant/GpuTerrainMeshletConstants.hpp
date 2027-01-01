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

// Indirect draw slots: 0 = camera Pass 1, 1 = camera Pass 2 (disoccluded), 2..5 = 4 shadow cascades.
inline constexpr std::uint32_t gpuTerrainIndirectSlotCameraPassOne = 0U;
inline constexpr std::uint32_t gpuTerrainIndirectSlotCameraPassTwo = 1U;
inline constexpr std::uint32_t gpuTerrainIndirectSlotShadowCascadeBase = 2U;
inline constexpr std::uint32_t gpuTerrainIndirectSlotCount = 6U;
inline constexpr std::uint32_t gpuTerrainShadowCascadeCount = 4U;

inline constexpr std::uint32_t gpuTerrainCullModeFrustumOnly = 0U;
inline constexpr std::uint32_t gpuTerrainCullModeCameraPassOnePreviousHiZ = 1U;
inline constexpr std::uint32_t gpuTerrainCullModeCameraPassTwoCurrentHiZ = 2U;
inline constexpr std::uint32_t gpuTerrainCullModeShadowCascade = 3U;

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
