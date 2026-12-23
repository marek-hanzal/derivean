#pragma once

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

struct PackedAlbedoCache {
    glm::vec3 lastAlbedo{-1.0f, -1.0f, -1.0f};
    std::uint32_t lastLiquidWaterTag = 4U;
    float lastPacked = 0.0f;

    [[nodiscard]] inline float pack(glm::vec3 albedo, float liquidWaterFraction = 0.0f) noexcept {
        const std::uint32_t waterTag = quantizeSurfaceLiquidWaterFraction(liquidWaterFraction);
        if (albedo == lastAlbedo && waterTag == lastLiquidWaterTag) {
            return lastPacked;
        }
        lastAlbedo = albedo;
        lastLiquidWaterTag = waterTag;
        lastPacked = packSurfaceMatteAlbedoToSafeFloat(albedo, liquidWaterFraction);
        return lastPacked;
    }
};

[[nodiscard]] inline float resolveDynamicWaterCellLiquidFraction(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& oceanDecomposition, double effectiveBlendWeight,
    float blendedMobileDepthMeters, float effectiveSeaIceBlend, float breakingFoamFraction) noexcept {
    if (localFlow.fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water) {
        return 0.0f;
    }
    const double outerWaterDepthMeters =
        oceanDecomposition.hasWater ? oceanDecomposition.effectiveWaterDepthMeters : 0.0;
    const double dynamicWaterDepthMeters =
        outerWaterDepthMeters +
        effectiveBlendWeight * (static_cast<double>(blendedMobileDepthMeters) - outerWaterDepthMeters);
    return computeLiquidWaterSurfaceFraction(dynamicWaterDepthMeters > 0.0, dynamicWaterDepthMeters,
                                             effectiveSeaIceBlend, breakingFoamFraction);
}

void projectDynamicFlowCellTemplateOntoLocalFlow(const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                                 DynamicFlowCellTemplate& templateInOut,
                                                 bool& hasAnyBlendedCell) noexcept;

[[nodiscard]] DynamicFlowCellTemplate buildDynamicFlowCellTemplate(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, glm::dvec3 surfaceDirection,
    double baseElevationMeters, float baseTemperatureKelvin, glm::vec3 baseMatteAlbedoRgb,
    bool& hasAnyBlendedCell) noexcept;

[[nodiscard]] SampledSurfaceCell evaluateDynamicFlowCell(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& cellTemplate,
    const SampledSurfaceCell& baseCell, PackedAlbedoCache& albedoCache,
    double* continuousElevationMetersOut = nullptr) noexcept;

[[nodiscard]] float evaluateDynamicFlowCornerElevationMeters(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const DynamicFlowCellTemplate& cornerTemplate) noexcept;

} // namespace derivean::render::world
