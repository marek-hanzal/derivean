#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceExplorer {

inline constexpr float minimumSurfaceOpticalRoughness = 0.08f;
inline constexpr float maximumSurfaceOpticalRoughness = 0.98f;
inline constexpr float incandescentDrySurfaceTemperatureThresholdKelvin = 1100.0f;

[[nodiscard]] inline float sanitizeOpticalUnitFraction(float value) noexcept {
    return std::isfinite(value) ? std::clamp(value, 0.0f, 1.0f) : 0.0f;
}

[[nodiscard]] inline SurfaceOpticalProperties sanitizeSurfaceOpticalProperties(
    SurfaceOpticalProperties properties, float surfaceTemperatureKelvin = 0.0f) noexcept {
    properties.roughness =
        std::isfinite(properties.roughness)
            ? std::clamp(properties.roughness, minimumSurfaceOpticalRoughness, maximumSurfaceOpticalRoughness)
            : 0.88f;
    properties.wetness = sanitizeOpticalUnitFraction(properties.wetness);
    properties.exposedBedrockStrata = sanitizeOpticalUnitFraction(properties.exposedBedrockStrata);
    properties.snowIceCover = sanitizeOpticalUnitFraction(properties.snowIceCover);
    properties.mineralGrainScale = sanitizeOpticalUnitFraction(properties.mineralGrainScale);
    if (std::isfinite(surfaceTemperatureKelvin) &&
        surfaceTemperatureKelvin > incandescentDrySurfaceTemperatureThresholdKelvin) {
        properties.wetness = 0.0f;
        properties.snowIceCover = 0.0f;
    }
    return properties;
}

[[nodiscard]] inline SurfaceOpticalProperties blendSurfaceOpticalProperties(const SurfaceOpticalProperties& first,
                                                                            const SurfaceOpticalProperties& second,
                                                                            float blendWeight) noexcept {
    const float weight = sanitizeOpticalUnitFraction(blendWeight);
    const auto mixScalar = [weight](float firstValue, float secondValue) noexcept -> float {
        return firstValue + weight * (secondValue - firstValue);
    };
    return SurfaceOpticalProperties{
        .roughness = mixScalar(first.roughness, second.roughness),
        .wetness = mixScalar(first.wetness, second.wetness),
        .exposedBedrockStrata = mixScalar(first.exposedBedrockStrata, second.exposedBedrockStrata),
        .snowIceCover = mixScalar(first.snowIceCover, second.snowIceCover),
        .mineralGrainScale = mixScalar(first.mineralGrainScale, second.mineralGrainScale),
    };
}

[[nodiscard]] inline SurfaceOpticalProperties interpolateTriangleSurfaceOpticalProperties(
    const std::vector<SurfaceOpticalProperties>& cellProperties, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const std::array<double, 3U>& barycentricWeights) noexcept {
    const std::size_t cellCount = cellProperties.size();
    if (cellCount == 0U || vertexCellIndices[0U] >= cellCount || vertexCellIndices[1U] >= cellCount ||
        vertexCellIndices[2U] >= cellCount) {
        return SurfaceOpticalProperties{};
    }
    const float weight0 = static_cast<float>(barycentricWeights[0U]);
    const float weight1 = static_cast<float>(barycentricWeights[1U]);
    const float weight2 = static_cast<float>(barycentricWeights[2U]);
    const auto& property0 = cellProperties[vertexCellIndices[0U]];
    const auto& property1 = cellProperties[vertexCellIndices[1U]];
    const auto& property2 = cellProperties[vertexCellIndices[2U]];
    return SurfaceOpticalProperties{
        .roughness = weight0 * property0.roughness + weight1 * property1.roughness + weight2 * property2.roughness,
        .wetness = weight0 * property0.wetness + weight1 * property1.wetness + weight2 * property2.wetness,
        .exposedBedrockStrata = weight0 * property0.exposedBedrockStrata + weight1 * property1.exposedBedrockStrata +
                                weight2 * property2.exposedBedrockStrata,
        .snowIceCover =
            weight0 * property0.snowIceCover + weight1 * property1.snowIceCover + weight2 * property2.snowIceCover,
        .mineralGrainScale = weight0 * property0.mineralGrainScale + weight1 * property1.mineralGrainScale +
                             weight2 * property2.mineralGrainScale,
    };
}

inline void applyCoastalSwashSurfaceOpticalProperties(SurfaceOpticalProperties& opticalPropertiesInOut,
                                                      double swashWetness) noexcept {
    if (!std::isfinite(swashWetness) || !(swashWetness > 0.0)) {
        return;
    }
    const float clampedWetness = static_cast<float>(std::clamp(swashWetness, 0.0, 1.0));
    opticalPropertiesInOut.wetness = std::max(opticalPropertiesInOut.wetness, clampedWetness);
    const float targetWetRoughness =
        opticalPropertiesInOut.roughness + clampedWetness * (0.20f - opticalPropertiesInOut.roughness);
    opticalPropertiesInOut.roughness = std::clamp(std::min(opticalPropertiesInOut.roughness, targetWetRoughness),
                                                  minimumSurfaceOpticalRoughness, maximumSurfaceOpticalRoughness);
}

inline void applySeaIceSurfaceOpticalProperties(SurfaceOpticalProperties& opticalPropertiesInOut,
                                                float seaIceBlendWeight, double surfaceTemperatureKelvin) noexcept {
    if (!std::isfinite(seaIceBlendWeight) || !(seaIceBlendWeight > 0.0f)) {
        return;
    }
    const float clampedIce = std::clamp(seaIceBlendWeight, 0.0f, 1.0f);
    const double coldRange = std::max(1.0, simulation::columnHydrosphere::seaIceSeawaterFreezingPointKelvin -
                                               simulation::columnHydrosphere::seaIceColdSnowAlbedoTemperatureKelvin);
    const float coldSnowFactor = static_cast<float>(std::clamp(
        (simulation::columnHydrosphere::seaIceSeawaterFreezingPointKelvin - surfaceTemperatureKelvin) / coldRange, 0.0,
        1.0));
    const float targetIceRoughness = 0.28f + 0.18f * coldSnowFactor;
    opticalPropertiesInOut.snowIceCover = std::max(opticalPropertiesInOut.snowIceCover, clampedIce);
    opticalPropertiesInOut.roughness =
        opticalPropertiesInOut.roughness + clampedIce * (targetIceRoughness - opticalPropertiesInOut.roughness);
    opticalPropertiesInOut.wetness *= (1.0f - clampedIce);
    opticalPropertiesInOut.mineralGrainScale =
        opticalPropertiesInOut.mineralGrainScale + clampedIce * (0.06f - opticalPropertiesInOut.mineralGrainScale);
}

[[nodiscard]] inline bool surfaceOpticalPropertiesEqual(const SurfaceOpticalProperties& first,
                                                        const SurfaceOpticalProperties& second) noexcept {
    return first.roughness == second.roughness && first.wetness == second.wetness &&
           first.exposedBedrockStrata == second.exposedBedrockStrata && first.snowIceCover == second.snowIceCover &&
           first.mineralGrainScale == second.mineralGrainScale;
}

} // namespace derivean::engine::surfaceExplorer
