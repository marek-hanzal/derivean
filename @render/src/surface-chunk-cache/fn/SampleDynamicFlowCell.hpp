#pragma once

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterSample.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <algorithm>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct PackedAlbedoCache {
    glm::vec3 lastAlbedo{-1.0f, -1.0f, -1.0f};
    std::uint32_t lastLiquidWaterTag = 4U;
    std::uint32_t lastSnowIceTag = 8U;
    float lastPacked = 0.0f;

    [[nodiscard]] inline float pack(glm::vec3 albedo, float liquidWaterFraction = 0.0f,
                                    float snowIceCover = 0.0f) noexcept {
        const std::uint32_t waterTag = quantizeSurfaceLiquidWaterFraction(liquidWaterFraction);
        const std::uint32_t snowIceTag = quantizeSurfaceSnowIceCover(snowIceCover);
        if (albedo == lastAlbedo && waterTag == lastLiquidWaterTag && snowIceTag == lastSnowIceTag) {
            return lastPacked;
        }
        lastAlbedo = albedo;
        lastLiquidWaterTag = waterTag;
        lastSnowIceTag = snowIceTag;
        lastPacked = packSurfaceMatteAlbedoToSafeFloat(albedo, liquidWaterFraction, snowIceCover);
        return lastPacked;
    }
};

[[nodiscard]] inline double resolveDynamicWaterDepthMeters(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& oceanDecomposition, double effectiveBlendWeight,
    float blendedMobileDepthMeters) noexcept {
    if (localFlow.fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water) {
        return 0.0;
    }
    const double outerWaterDepthMeters =
        oceanDecomposition.hasWater ? oceanDecomposition.effectiveWaterDepthMeters : 0.0;
    return outerWaterDepthMeters +
           effectiveBlendWeight * (static_cast<double>(blendedMobileDepthMeters) - outerWaterDepthMeters);
}

// Preserves the full ocean column depth above solid bedrock across the 16 m SWE free-surface layer cap.
[[nodiscard]] inline double resolveTotalDynamicWaterColumnDepthMeters(
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& oceanDecomposition,
    double resolvedDynamicWaterDepthMeters, double solidBedElevationMeters,
    double pureLiquidWaterElevationMeters) noexcept {
    if (!(resolvedDynamicWaterDepthMeters > 1.0e-4)) {
        return 0.0;
    }
    return oceanDecomposition.hasWater
               ? std::max(resolvedDynamicWaterDepthMeters,
                          std::max(0.0, pureLiquidWaterElevationMeters - solidBedElevationMeters))
               : resolvedDynamicWaterDepthMeters;
}

[[nodiscard]] inline float packDynamicWaterCellAlbedo(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& oceanDecomposition, double effectiveBlendWeight,
    float blendedMobileDepthMeters, float effectiveSeaIceBlend, float breakingFoamFraction, glm::vec3 matteAlbedoRgb,
    PackedAlbedoCache& albedoCache, float snowIceCover = 0.0f) noexcept {
    const double dynamicWaterDepthMeters =
        resolveDynamicWaterDepthMeters(localFlow, oceanDecomposition, effectiveBlendWeight, blendedMobileDepthMeters);
    const float liquidWaterFraction = computeLiquidWaterSurfaceFraction(
        dynamicWaterDepthMeters > 0.0, dynamicWaterDepthMeters, effectiveSeaIceBlend, breakingFoamFraction);
    return albedoCache.pack(matteAlbedoRgb, liquidWaterFraction, snowIceCover);
}

void projectDynamicFlowCellTemplateOntoLocalFlow(const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                                 DynamicFlowCellTemplate& templateInOut,
                                                 bool& hasAnyBlendedCell) noexcept;

[[nodiscard]] DynamicFlowCellTemplate buildDynamicFlowCellTemplate(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, glm::dvec3 surfaceDirection,
    double baseElevationMeters, float baseTemperatureKelvin, glm::vec3 baseMatteAlbedoRgb, bool& hasAnyBlendedCell,
    engine::surfaceExplorer::SurfaceOpticalProperties baseOpticalProperties = {}) noexcept;

[[nodiscard]] SampledSurfaceCell evaluateDynamicFlowCell(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& cellTemplate,
    const SampledSurfaceCell& baseCell, PackedAlbedoCache& albedoCache, double* continuousElevationMetersOut = nullptr,
    TranslucentWaterSample* waterSampleOut = nullptr, bool skipOpenWaterSurfaceWaves = false,
    glm::vec4 patchToChartVelocityBasis = {1.0f, 0.0f, 0.0f, 1.0f}) noexcept;

[[nodiscard]] float evaluateDynamicFlowCornerElevationMeters(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& cornerTemplate,
    TranslucentWaterSample* waterSampleOut = nullptr, bool evaluateBreakingFoam = true,
    glm::vec4 patchToChartVelocityBasis = {1.0f, 0.0f, 0.0f, 1.0f}) noexcept;

} // namespace derivean::render::world
