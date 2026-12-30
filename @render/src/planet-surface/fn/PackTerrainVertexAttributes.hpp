#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

inline constexpr std::uint32_t terrainMaterialSafeFloatExponentTagBits = 0x3F000000U;
inline constexpr std::uint32_t terrainMaterialOcclusionBitMask = 0xFFU;
inline constexpr std::uint32_t terrainMaterialFourBitChannelMask = 0xFU;
inline constexpr std::uint32_t terrainMaterialPrimaryMatterBitShift = 8U;
inline constexpr std::uint32_t terrainMaterialSecondaryMatterBitShift = 12U;
inline constexpr std::uint32_t terrainMaterialSecondaryBlendBitShift = 16U;
inline constexpr std::uint32_t terrainMaterialStratigraphicPhaseBitShift = 20U;
inline constexpr std::uint32_t terrainMaterialWaterContactProximityBitShift = 24U;

// Lossless float32 octahedral encoding and decoding of chart-space 3D unit normals onto [-1, 1]^2
// (Cigolle et al. 2014, JCGT 3(2), section 2.2, Listings 1-2; docs/credits.md).
[[nodiscard]] inline glm::vec2 encodeOctahedralChartUnitNormal(glm::vec3 unitNormal) noexcept {
    const float lengthSquared = glm::dot(unitNormal, unitNormal);
    const glm::vec3 normalized = (std::isfinite(lengthSquared) && lengthSquared > 1.0e-12f)
                                     ? (unitNormal / std::sqrt(lengthSquared))
                                     : glm::vec3{0.0f, 1.0f, 0.0f};
    const float absoluteSum = std::abs(normalized.x) + std::abs(normalized.y) + std::abs(normalized.z);
    const float inverseSum = absoluteSum > 1.0e-12f ? (1.0f / absoluteSum) : 1.0f;
    glm::vec2 projected{normalized.x * inverseSum, normalized.z * inverseSum};
    if (normalized.y < 0.0f) {
        const glm::vec2 quadrantSign{projected.x >= 0.0f ? 1.0f : -1.0f, projected.y >= 0.0f ? 1.0f : -1.0f};
        projected = glm::vec2{1.0f - std::abs(projected.y), 1.0f - std::abs(projected.x)} * quadrantSign;
    }
    return projected;
}

[[nodiscard]] inline glm::vec3 decodeOctahedralChartUnitNormal(glm::vec2 encodedNormal) noexcept {
    glm::vec3 normal{encodedNormal.x, 1.0f - std::abs(encodedNormal.x) - std::abs(encodedNormal.y), encodedNormal.y};
    if (normal.y < 0.0f) {
        const glm::vec2 quadrantSign{normal.x >= 0.0f ? 1.0f : -1.0f, normal.z >= 0.0f ? 1.0f : -1.0f};
        const glm::vec2 unfolded = glm::vec2{1.0f - std::abs(normal.z), 1.0f - std::abs(normal.x)} * quadrantSign;
        normal.x = unfolded.x;
        normal.z = unfolded.y;
    }
    const float lengthSquared = glm::dot(normal, normal);
    return lengthSquared > 1.0e-12f ? (normal / std::sqrt(lengthSquared)) : glm::vec3{0.0f, 1.0f, 0.0f};
}

[[nodiscard]] inline float packTerrainMaterialWord(float bakedVolumetricOcclusion, std::uint8_t primaryMatterClass,
                                                   std::uint8_t secondaryMatterClass, float secondaryMatterBlend,
                                                   float stratigraphicBandPhase,
                                                   float waterContactProximity = 0.0f) noexcept {
    const auto quantize = [](float value, float maximumCode, std::uint32_t mask) noexcept {
        const float clamped = std::isfinite(value) ? std::clamp(value, 0.0f, 1.0f) : 0.0f;
        return static_cast<std::uint32_t>(std::lround(clamped * maximumCode)) & mask;
    };
    const std::uint32_t occlusionCode = quantize(bakedVolumetricOcclusion, 255.0f, terrainMaterialOcclusionBitMask);
    const std::uint32_t primaryCode =
        static_cast<std::uint32_t>(std::min<std::uint8_t>(primaryMatterClass, 15U)) & terrainMaterialFourBitChannelMask;
    const std::uint32_t secondaryCode = static_cast<std::uint32_t>(std::min<std::uint8_t>(secondaryMatterClass, 15U)) &
                                        terrainMaterialFourBitChannelMask;
    const std::uint32_t blendCode = quantize(secondaryMatterBlend, 15.0f, terrainMaterialFourBitChannelMask);
    const std::uint32_t strataPhaseCode = quantize(stratigraphicBandPhase, 15.0f, terrainMaterialFourBitChannelMask);
    const std::uint32_t waterContactCode = quantize(waterContactProximity, 15.0f, terrainMaterialFourBitChannelMask);

    const std::uint32_t packedBits = terrainMaterialSafeFloatExponentTagBits |
                                     (waterContactCode << terrainMaterialWaterContactProximityBitShift) |
                                     (strataPhaseCode << terrainMaterialStratigraphicPhaseBitShift) |
                                     (blendCode << terrainMaterialSecondaryBlendBitShift) |
                                     (secondaryCode << terrainMaterialSecondaryMatterBitShift) |
                                     (primaryCode << terrainMaterialPrimaryMatterBitShift) | occlusionCode;
    return std::bit_cast<float>(packedBits);
}

} // namespace derivean::render::world
