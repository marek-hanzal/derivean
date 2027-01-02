#pragma once

// Canonical C++23 Karis et al. (SIGGRAPH 2021, Nanite) uint16x3 cluster-local position quantization and
// Cigolle et al. (JCGT 2014) 16-bit snorm8x2 octahedral normal packing/unpacking matching
// @render/shader/gpu-meshlets/GpuTerrainMeshletShared.slang bit-for-bit (docs/credits.md).

#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletQuantizationBounds.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletVertex.hpp"
#include "world/fn/OctahedralNormalEncoding.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::gpuMeshlets {

inline constexpr float gpuTerrainMeshletMinimumElevationSpanMeters = 1.0e-3f;
inline constexpr float gpuTerrainMeshletQuantizationScale = 65535.0f;
inline constexpr float gpuTerrainMeshletInverseQuantizationScale = 1.0f / 65535.0f;

[[nodiscard]] inline std::uint32_t resolveTerrainMeshletSkirtTopVertex(std::uint32_t skirtOffset) noexcept {
    if (skirtOffset < gpuTerrainMeshletQuadsPerSide) {
        return skirtOffset;
    }
    if (skirtOffset < 2U * gpuTerrainMeshletQuadsPerSide) {
        return (skirtOffset - gpuTerrainMeshletQuadsPerSide) * gpuTerrainMeshletGridPointsPerSide +
               gpuTerrainMeshletQuadsPerSide;
    }
    if (skirtOffset < 3U * gpuTerrainMeshletQuadsPerSide) {
        return gpuTerrainMeshletQuadsPerSide * gpuTerrainMeshletGridPointsPerSide +
               (gpuTerrainMeshletQuadsPerSide - (skirtOffset - 2U * gpuTerrainMeshletQuadsPerSide));
    }
    return (gpuTerrainMeshletQuadsPerSide - (skirtOffset - 3U * gpuTerrainMeshletQuadsPerSide)) *
           gpuTerrainMeshletGridPointsPerSide;
}

[[nodiscard]] inline std::uint32_t resolveTerrainMeshletStorageVertexSlot(std::uint32_t localVertexIndex,
                                                                          bool& isSkirtVertexOut) noexcept {
    if (localVertexIndex >= gpuTerrainMeshletSurfaceVertexCount) {
        isSkirtVertexOut = true;
        return resolveTerrainMeshletSkirtTopVertex(localVertexIndex - gpuTerrainMeshletSurfaceVertexCount);
    }
    isSkirtVertexOut = false;
    return localVertexIndex;
}

[[nodiscard]] inline GpuTerrainMeshletQuantizationBounds buildGpuTerrainMeshletQuantizationBounds(
    float originWestMeters, float originNorthMeters, float horizontalEdgeMeters, float minimumSurfaceElevationMeters,
    float maximumSurfaceElevationMeters, float skirtDropMeters, std::uint32_t patchLevelOrRingIndex) noexcept {
    const float safeEdgeMeters = std::max(horizontalEdgeMeters, 1.0e-3f);
    const float safeElevationSpanMeters = std::max(maximumSurfaceElevationMeters - minimumSurfaceElevationMeters,
                                                   gpuTerrainMeshletMinimumElevationSpanMeters);
    return GpuTerrainMeshletQuantizationBounds{
        .originAndHorizontalEdgeMeters = {originWestMeters, minimumSurfaceElevationMeters, originNorthMeters,
                                          safeEdgeMeters},
        .elevationSpanSkirtAndMetadata = {safeElevationSpanMeters, std::max(skirtDropMeters, 0.0f),
                                          static_cast<float>(patchLevelOrRingIndex), 0.0f},
    };
}

[[nodiscard]] inline std::uint32_t quantizeNormalizedCoordinateToUint16(float normalizedCoordinate) noexcept {
    const float clampedNormalized =
        std::isfinite(normalizedCoordinate) ? std::clamp(normalizedCoordinate, 0.0f, 1.0f) : 0.0f;
    const auto rounded =
        static_cast<std::uint32_t>(std::lround(clampedNormalized * gpuTerrainMeshletQuantizationScale));
    return std::min(rounded, 65535U);
}

[[nodiscard]] inline GpuTerrainMeshletVertex packGpuTerrainMeshletVertexNormalized(
    float normalizedEast, float normalizedSouth, float elevationMeters, const glm::vec3& chartUnitNormal,
    const GpuTerrainMeshletQuantizationBounds& bounds) noexcept {
    const std::uint32_t quantizedEast = quantizeNormalizedCoordinateToUint16(normalizedEast);
    const std::uint32_t quantizedSouth = quantizeNormalizedCoordinateToUint16(normalizedSouth);
    const float safeElevationSpan =
        std::max(bounds.elevationSpanSkirtAndMetadata.x, gpuTerrainMeshletMinimumElevationSpanMeters);
    const float normalizedElevation = (elevationMeters - bounds.originAndHorizontalEdgeMeters.y) / safeElevationSpan;
    const std::uint32_t quantizedElevation = quantizeNormalizedCoordinateToUint16(normalizedElevation);
    const std::uint32_t packedNormalSnorm8x2 = world::packOctahedralNormalSnorm8x2(chartUnitNormal);
    return GpuTerrainMeshletVertex{
        .packedChartEastAndSouth = (quantizedEast & 0xFFFFU) | ((quantizedSouth & 0xFFFFU) << 16U),
        .packedElevationAndNormal = (quantizedElevation & 0xFFFFU) | ((packedNormalSnorm8x2 & 0xFFFFU) << 16U),
    };
}

[[nodiscard]] inline GpuTerrainMeshletVertex packGpuTerrainMeshletVertex(
    const glm::vec3& chartPositionMeters, const glm::vec3& chartUnitNormal,
    const GpuTerrainMeshletQuantizationBounds& bounds) noexcept {
    const float safeEdgeMeters = std::max(bounds.originAndHorizontalEdgeMeters.w, 1.0e-3f);
    const float normalizedEast = (chartPositionMeters.x - bounds.originAndHorizontalEdgeMeters.x) / safeEdgeMeters;
    const float normalizedSouth = (chartPositionMeters.z - bounds.originAndHorizontalEdgeMeters.z) / safeEdgeMeters;
    return packGpuTerrainMeshletVertexNormalized(normalizedEast, normalizedSouth, chartPositionMeters.y,
                                                 chartUnitNormal, bounds);
}

[[nodiscard]] inline glm::vec3 unpackGpuTerrainMeshletChartPosition(const GpuTerrainMeshletVertex& vertex,
                                                                    const GpuTerrainMeshletQuantizationBounds& bounds,
                                                                    bool isSkirtVertex = false) noexcept {
    const float normalizedEast =
        static_cast<float>(vertex.packedChartEastAndSouth & 0xFFFFU) * gpuTerrainMeshletInverseQuantizationScale;
    const float normalizedSouth = static_cast<float>((vertex.packedChartEastAndSouth >> 16U) & 0xFFFFU) *
                                  gpuTerrainMeshletInverseQuantizationScale;
    const float normalizedElevation =
        static_cast<float>(vertex.packedElevationAndNormal & 0xFFFFU) * gpuTerrainMeshletInverseQuantizationScale;
    const float eastMeters =
        bounds.originAndHorizontalEdgeMeters.x + normalizedEast * bounds.originAndHorizontalEdgeMeters.w;
    const float southMeters =
        bounds.originAndHorizontalEdgeMeters.z + normalizedSouth * bounds.originAndHorizontalEdgeMeters.w;
    const float surfaceElevationMeters =
        bounds.originAndHorizontalEdgeMeters.y + normalizedElevation * bounds.elevationSpanSkirtAndMetadata.x;
    const float elevationMeters =
        isSkirtVertex ? (surfaceElevationMeters - bounds.elevationSpanSkirtAndMetadata.y) : surfaceElevationMeters;
    return {eastMeters, elevationMeters, southMeters};
}

[[nodiscard]] inline glm::vec3 unpackGpuTerrainMeshletChartNormal(const GpuTerrainMeshletVertex& vertex) noexcept {
    return world::unpackOctahedralNormalSnorm8x2((vertex.packedElevationAndNormal >> 16U) & 0xFFFFU);
}

} // namespace derivean::render::gpuMeshlets
