#pragma once

#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"

#include <array>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuTerrainMeshletVertex (32 bytes, 2 x 16B std140).
struct alignas(16) GpuTerrainMeshletVertex {
    // x = chartEastMeters, y = elevationMeters, z = chartSouthMeters, w = skirtDropMeters (0 on surface).
    glm::vec4 chartPositionAndSkirt{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = chartUnitNormal, w = slopeGradient.
    glm::vec4 chartNormalAndSlope{0.0f, 1.0f, 0.0f, 0.0f};
};

// Matches Slang GpuTerrainMeshletDescriptor (64 bytes, 4 x 16B std140).
struct alignas(16) GpuTerrainMeshletDescriptor {
    // xyz = planet-anchor-projected bounding sphere center [m], w = conservative bounding radius [m].
    glm::vec4 projectedBoundingSphere{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = average world-curved normal cone axis, w = coneCutoffSinAngle (>= 1.0 disables backface cone cull).
    glm::vec4 backfaceNormalCone{0.0f, 1.0f, 0.0f, 2.0f};
    // x = westMeters, y = northMeters, z = edgeMeters, w = bit_cast<float>(ringIndex).
    glm::vec4 chartOriginEdgeAndRing{0.0f, 0.0f, 16.0f, 0.0f};
    // x = minElevationMeters, y = maxElevationMeters, z = outerRadiusHintMeters, w = bit_cast<float>(flags).
    glm::vec4 elevationBoundsAndFlags{0.0f, 0.0f, 0.0f, 0.0f};
};

// Matches Slang GpuTerrainMeshletRingConfig (32 bytes, 2 x 16B std140).
struct alignas(16) GpuTerrainMeshletRingConfig {
    // x = ringOriginWestMeters, y = ringOriginNorthMeters, z = meshletEdgeMeters, w =
    // bit_cast<float>(firstMeshletIndex).
    glm::vec4 originChartEdgeAndFirstMeshlet{0.0f, 0.0f, 16.0f, 0.0f};
    // x = holeMinX, y = holeMinZ, z = holeMaxX, w = holeMaxZ (all zero for Ring 0).
    glm::uvec4 holeBoundsMeshlets{0U, 0U, 0U, 0U};
};

// Matches Slang GpuTerrainMeshletBuildUniforms (448 bytes, 28 x 16B std140).
struct alignas(16) GpuTerrainMeshletBuildUniforms {
    std::array<GpuTerrainMeshletRingConfig, gpuTerrainMeshletRingCount> rings{};
    // x = dirtyRingBitmask, y = totalMeshletCount, z = ringCount, w = reservedFlags.
    glm::uvec4 dirtyRingMaskAndCounts{0U, gpuTerrainMeshletTotalCount, gpuTerrainMeshletRingCount, 0U};
    // x = planetRadiusMeters, y = reserved, z = reserved, w = reserved.
    glm::vec4 planetRadiusAndReserved{6'371'000.0f, 0.0f, 0.0f, 0.0f};
};

// Matches Slang GpuTerrainMeshletCullUniforms (336 bytes, 21 x 16B std140).
struct alignas(16) GpuTerrainMeshletCullUniforms {
    glm::mat4 cullViewProjection{1.0f};
    glm::mat4 hiZViewProjection{1.0f};
    std::array<glm::vec4, 6U> frustumPlanes{};
    glm::vec4 eyeProjectedMetersAndRadius{0.0f, 0.0f, 0.0f, 6'371'000.0f};
    // xyz = currentEyeProjectedMeters - hiZEyeProjectedMeters, w = bandACutoutRadiusMeters.
    glm::vec4 hiZEyeDeltaAndBandACutout{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = observerChartMeters, w = isShadowPass (> 0.5).
    glm::vec4 observerChartAndShadowFlag{0.0f, 0.0f, 0.0f, 0.0f};
    // x = hiZWidth, y = hiZHeight, z = hiZMipCount, w = cullPassMode (0..3).
    glm::uvec4 hiZDimensionsAndMode{1U, 1U, 1U, 0U};
    // x = totalMeshletCount, y = visibleListBaseOffset, z = indirectCommandSlot, w = indicesPerMeshlet.
    glm::uvec4 bufferOffsetsAndCounts{gpuTerrainMeshletTotalCount, 0U, 0U, gpuTerrainMeshletTotalIndexCount};
    // xy = viewportOriginUv, zw = viewportScaleUv.
    glm::vec4 hiZViewportOriginAndScaleUv{0.0f, 0.0f, 1.0f, 1.0f};
    // x = nearPlaneMeters, y = farPlaneMeters, z = enableBackfaceConeCull (> 0.5), w = reserved.
    glm::vec4 hiZNearFarAndOptions{0.06f, 1'000'000.0f, 1.0f, 0.0f};
};

// Matches Slang GpuTerrainMeshletDrawUniforms (32 bytes, 2 x 16B std140).
struct alignas(16) GpuTerrainMeshletDrawUniforms {
    // x = visibleListBaseOffset, y = reserved, z = reserved, w = reserved.
    glm::uvec4 drawOffsetsAndFlags{0U, 0U, 0U, 0U};
    // xyz = observerChartMeters, w = bandACutoutRadiusMeters.
    glm::vec4 observerChartAndBandACutout{0.0f, 0.0f, 0.0f, 0.0f};
};

// Matches Slang ResetGpuIndirectUniforms (16 bytes, std140).
struct alignas(16) ResetGpuIndirectUniforms {
    // x = commandSlotCount, y = indicesPerMeshlet, z = resetOccludedCounter (0 or 1), w = reserved.
    glm::uvec4 countsAndIndices{gpuTerrainIndirectSlotCount, gpuTerrainMeshletTotalIndexCount, 1U, 0U};
};

static_assert(sizeof(GpuTerrainMeshletVertex) == 32U && alignof(GpuTerrainMeshletVertex) == 16U);
static_assert(sizeof(GpuTerrainMeshletDescriptor) == 64U && alignof(GpuTerrainMeshletDescriptor) == 16U);
static_assert(sizeof(GpuTerrainMeshletRingConfig) == 32U && alignof(GpuTerrainMeshletRingConfig) == 16U);
static_assert(sizeof(GpuTerrainMeshletBuildUniforms) == 448U && alignof(GpuTerrainMeshletBuildUniforms) == 16U);
static_assert(sizeof(GpuTerrainMeshletCullUniforms) == 336U && alignof(GpuTerrainMeshletCullUniforms) == 16U);
static_assert(sizeof(GpuTerrainMeshletDrawUniforms) == 32U && alignof(GpuTerrainMeshletDrawUniforms) == 16U);
static_assert(sizeof(ResetGpuIndirectUniforms) == 16U && alignof(ResetGpuIndirectUniforms) == 16U);

} // namespace derivean::render::gpuMeshlets
