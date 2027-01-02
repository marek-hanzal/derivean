#pragma once

#include "branchless-math/fn/BranchlessSelection.hpp"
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
inline constexpr float volcanicOverlayRoughness = 0.78f;
inline constexpr float volcanicOverlayMineralGrainScale = 0.67f;
inline constexpr float hotVolcanicDrySurfaceThresholdKelvin = 450.0f;

[[nodiscard]] inline float sanitizeOpticalUnitFraction(float value) noexcept {
    return branchlessMath::clampFiniteBranchless(value, 0.0f, 1.0f, 0.0f);
}

[[nodiscard]] inline SurfaceOpticalProperties sanitizeSurfaceOpticalProperties(
    SurfaceOpticalProperties properties, float surfaceTemperatureKelvin = 0.0f) noexcept {
    properties.roughness = branchlessMath::clampFiniteBranchless(properties.roughness, minimumSurfaceOpticalRoughness,
                                                                 maximumSurfaceOpticalRoughness, 0.88f);
    properties.wetness = sanitizeOpticalUnitFraction(properties.wetness);
    properties.exposedBedrockStrata = sanitizeOpticalUnitFraction(properties.exposedBedrockStrata);
    properties.snowIceCover = sanitizeOpticalUnitFraction(properties.snowIceCover);
    properties.mineralGrainScale = sanitizeOpticalUnitFraction(properties.mineralGrainScale);
    const bool incandescentDry = branchlessMath::isFiniteFloatBranchless(surfaceTemperatureKelvin) &
                                 (surfaceTemperatureKelvin > incandescentDrySurfaceTemperatureThresholdKelvin);
    properties.wetness = branchlessMath::selectBranchlessFloat(incandescentDry, 0.0f, properties.wetness);
    properties.snowIceCover = branchlessMath::selectBranchlessFloat(incandescentDry, 0.0f, properties.snowIceCover);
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
    if (std::isfinite(surfaceTemperatureKelvin) &&
        surfaceTemperatureKelvin >= static_cast<double>(hotVolcanicDrySurfaceThresholdKelvin)) {
        opticalPropertiesInOut.snowIceCover = 0.0f;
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

// Clears stale snow/ice and moisture proportionally to overlay coverage (and unconditionally at >= 450 K or full
// coverage) while blending roughness and grain scale toward molten/quenched volcanic rock.
[[nodiscard]] inline SurfaceOpticalProperties applyVolcanicOverlaySurfaceOpticalProperties(
    SurfaceOpticalProperties baseProperties, float overlayCoverageWeight, float surfaceTemperatureKelvin) noexcept {
    const float coverage = sanitizeOpticalUnitFraction(overlayCoverageWeight);
    const bool thermallyDry = branchlessMath::isFiniteFloatBranchless(surfaceTemperatureKelvin) &
                              (surfaceTemperatureKelvin >= hotVolcanicDrySurfaceThresholdKelvin);
    const float retainBase = 1.0f - coverage;
    baseProperties.roughness =
        baseProperties.roughness + coverage * (volcanicOverlayRoughness - baseProperties.roughness);
    baseProperties.mineralGrainScale = baseProperties.mineralGrainScale +
                                       coverage * (volcanicOverlayMineralGrainScale - baseProperties.mineralGrainScale);
    baseProperties.exposedBedrockStrata *= retainBase;
    baseProperties.wetness =
        branchlessMath::selectBranchlessFloat(thermallyDry, 0.0f, baseProperties.wetness * retainBase);
    baseProperties.snowIceCover =
        branchlessMath::selectBranchlessFloat(thermallyDry, 0.0f, baseProperties.snowIceCover * retainBase);
    return sanitizeSurfaceOpticalProperties(baseProperties, surfaceTemperatureKelvin);
}

// Computes the 0.35 m calm capillary coastal swash wetness above a nearby liquid waterline, gated smoothly by
// freezing temperature (268..272.5 K) and flow blend weight for C^0 continuity across dry-beach shoreline edges.
[[nodiscard]] inline float computeDryCoastalCapillarySwashWetness(double heightAboveWaterlineMeters,
                                                                  float waterTemperatureKelvin,
                                                                  double blendWeight) noexcept {
    if (!std::isfinite(heightAboveWaterlineMeters) || heightAboveWaterlineMeters < 0.0 ||
        heightAboveWaterlineMeters >= 0.35 || !std::isfinite(waterTemperatureKelvin) || !std::isfinite(blendWeight) ||
        !(blendWeight > 0.0)) {
        return 0.0f;
    }
    const double temperatureFraction =
        std::clamp((static_cast<double>(waterTemperatureKelvin) - 268.0) / (272.5 - 268.0), 0.0, 1.0);
    const double temperatureWeight = temperatureFraction * temperatureFraction * (3.0 - 2.0 * temperatureFraction);
    const double heightFraction = std::clamp(heightAboveWaterlineMeters / 0.35, 0.0, 1.0);
    const double verticalFade = 1.0 - heightFraction * heightFraction * (3.0 - 2.0 * heightFraction);
    return static_cast<float>(std::clamp(verticalFade * temperatureWeight * blendWeight, 0.0, 1.0));
}

// Computes C^0-continuous submerged seabed wetness across depth = 0 on dynamic Water flow run-up, matching
// computeDryCoastalCapillarySwashWetness at height = 0 for open liquid water while remaining 0 at depth -> 0 on
// frozen water and ramping smoothly with depth, blend weight, and sea-ice cover.
[[nodiscard]] inline float computeSubmergedWaterFlowWetnessFraction(float baseWetness, double dynamicWaterDepthMeters,
                                                                    float waterTemperatureKelvin,
                                                                    double flowBlendWeight,
                                                                    float effectiveSeaIceBlend = 0.0f) noexcept {
    const float clampedBaseWetness = sanitizeOpticalUnitFraction(baseWetness);
    const float clampedSeaIceBlend = sanitizeOpticalUnitFraction(effectiveSeaIceBlend);
    const float depthWetnessRamp = std::isfinite(dynamicWaterDepthMeters)
                                       ? static_cast<float>(std::clamp(dynamicWaterDepthMeters / 0.08, 0.0, 1.0))
                                       : 0.0f;
    const float waterlineSwashWetness =
        computeDryCoastalCapillarySwashWetness(0.0, waterTemperatureKelvin, flowBlendWeight) *
        (1.0f - clampedSeaIceBlend);
    return std::max({clampedBaseWetness, waterlineSwashWetness, depthWetnessRamp});
}

// Updates solid-surface optical channels for a dynamic Water flow overlay: clears dry-land snow/ice under water,
// preserves C^0 coastal swash wetness on submerged liquid cells across depth = 0, and attenuates wetness smoothly on
// sea ice.
[[nodiscard]] inline SurfaceOpticalProperties applyWaterFlowOverlaySurfaceOpticalProperties(
    SurfaceOpticalProperties baseProperties, float flowCoverageWeight, double dynamicWaterDepthMeters,
    float effectiveSeaIceBlend, float surfaceTemperatureKelvin) noexcept {
    const float coverage = sanitizeOpticalUnitFraction(flowCoverageWeight);
    const float clampedSeaIceBlend = sanitizeOpticalUnitFraction(effectiveSeaIceBlend);
    const bool hasWaterDepth = std::isfinite(dynamicWaterDepthMeters) && dynamicWaterDepthMeters > 0.0;
    if (hasWaterDepth) {
        baseProperties.snowIceCover = 0.0f;
        baseProperties.exposedBedrockStrata *= (1.0f - coverage);
        const float wetWeight = computeSubmergedWaterFlowWetnessFraction(
            0.0f, dynamicWaterDepthMeters, surfaceTemperatureKelvin, static_cast<double>(coverage), clampedSeaIceBlend);
        if (wetWeight > baseProperties.wetness + 1.0e-4f) {
            applyCoastalSwashSurfaceOpticalProperties(baseProperties, static_cast<double>(wetWeight));
        }
        if (clampedSeaIceBlend > 0.0f) {
            applySeaIceSurfaceOpticalProperties(baseProperties, clampedSeaIceBlend,
                                                static_cast<double>(surfaceTemperatureKelvin));
        }
    } else if (clampedSeaIceBlend > 0.0f) {
        applySeaIceSurfaceOpticalProperties(baseProperties, clampedSeaIceBlend,
                                            static_cast<double>(surfaceTemperatureKelvin));
    }
    return sanitizeSurfaceOpticalProperties(baseProperties, surfaceTemperatureKelvin);
}

[[nodiscard]] inline bool surfaceOpticalPropertiesEqual(const SurfaceOpticalProperties& first,
                                                        const SurfaceOpticalProperties& second) noexcept {
    return first.roughness == second.roughness && first.wetness == second.wetness &&
           first.exposedBedrockStrata == second.exposedBedrockStrata && first.snowIceCover == second.snowIceCover &&
           first.mineralGrainScale == second.mineralGrainScale;
}

} // namespace derivean::engine::surfaceExplorer
