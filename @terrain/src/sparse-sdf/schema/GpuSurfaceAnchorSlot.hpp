#pragma once

#include "surface-anchor-slot/schema/SurfaceAnchorSlot.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::terrain::sparseSdf {

// Matches Slang GpuSurfaceAnchorSlot (64 bytes, 4 x 16-byte std140 vectors) byte-for-byte.
// Reference: Paris, Galin, Peytavie, Guerin, & Gain (2019), ACM TOG 38(6) (docs/credits.md).
struct alignas(16) GpuSurfaceAnchorSlot {
    // xyz = centerMeters (chart-local meters), w = coreRadiusMeters.
    glm::vec4 centerMetersAndCoreRadius{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = surfaceNormalUnit, w = influenceRadiusMeters (strictly > coreRadiusMeters).
    glm::vec4 normalUnitAndInfluenceRadius{0.0f, 1.0f, 0.0f, 1.0f};
    // xyz = tangentAxisUnit, w = featureAmplitudeMeters.
    glm::vec4 tangentUnitAndAmplitude{1.0f, 0.0f, 0.0f, 0.0f};
    // Scalar physical attributes + packed availability mask (bits 0..23) and scaleBand (bits 24..31).
    float naturalRestWeight = 0.0f;
    float slopeTangent = 0.0f;
    float bedrockHardness = 0.5f;
    std::uint32_t packedAvailabilityMaskAndScaleBand = 0U;
};

static_assert(sizeof(GpuSurfaceAnchorSlot) == 64U && alignof(GpuSurfaceAnchorSlot) == 16U);
static_assert(offsetof(GpuSurfaceAnchorSlot, centerMetersAndCoreRadius) == 0U);
static_assert(offsetof(GpuSurfaceAnchorSlot, normalUnitAndInfluenceRadius) == 16U);
static_assert(offsetof(GpuSurfaceAnchorSlot, tangentUnitAndAmplitude) == 32U);
static_assert(offsetof(GpuSurfaceAnchorSlot, naturalRestWeight) == 48U);
static_assert(offsetof(GpuSurfaceAnchorSlot, slopeTangent) == 52U);
static_assert(offsetof(GpuSurfaceAnchorSlot, bedrockHardness) == 56U);
static_assert(offsetof(GpuSurfaceAnchorSlot, packedAvailabilityMaskAndScaleBand) == 60U);

[[nodiscard]] inline GpuSurfaceAnchorSlot packGpuSurfaceAnchorSlot(
    const engine::surfaceAnchorSlot::SurfaceAnchorSlot& slot) noexcept {
    const float safeCoreRadius = std::max(slot.coreRadiusMeters, 0.0f);
    const float safeInfluenceRadius = std::max(slot.influenceRadiusMeters, safeCoreRadius + 1.0e-3f);
    const std::uint32_t packedMaskAndBand =
        (slot.availabilityMask & 0x00FFFFFFU) | (static_cast<std::uint32_t>(slot.scaleBand) << 24U);
    return GpuSurfaceAnchorSlot{
        .centerMetersAndCoreRadius = {static_cast<float>(slot.centerMeters.coordinateX),
                                      static_cast<float>(slot.centerMeters.coordinateY),
                                      static_cast<float>(slot.centerMeters.coordinateZ), safeCoreRadius},
        .normalUnitAndInfluenceRadius = {static_cast<float>(slot.surfaceNormalUnit.coordinateX),
                                         static_cast<float>(slot.surfaceNormalUnit.coordinateY),
                                         static_cast<float>(slot.surfaceNormalUnit.coordinateZ), safeInfluenceRadius},
        .tangentUnitAndAmplitude = {static_cast<float>(slot.tangentAxisUnit.coordinateX),
                                    static_cast<float>(slot.tangentAxisUnit.coordinateY),
                                    static_cast<float>(slot.tangentAxisUnit.coordinateZ),
                                    std::max(slot.featureAmplitudeMeters, 0.0f)},
        .naturalRestWeight = std::clamp(slot.naturalRestWeight, 0.0f, 1.0f),
        .slopeTangent = std::max(slot.slopeTangent, 0.0f),
        .bedrockHardness = std::clamp(slot.bedrockHardness, 0.0f, 1.0f),
        .packedAvailabilityMaskAndScaleBand = packedMaskAndBand,
    };
}

} // namespace derivean::terrain::sparseSdf
