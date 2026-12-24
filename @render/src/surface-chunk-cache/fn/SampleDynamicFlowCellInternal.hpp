#pragma once

#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::render::world::detail {

[[nodiscard]] inline double resolveTemplateOuterBulkTemperatureKelvin(const DynamicFlowCellTemplate& cellTemplate,
                                                                      float fallbackTemperatureKelvin) noexcept {
    return cellTemplate.baseMoltenBulkTemperatureKelvin > 0.0f
               ? static_cast<double>(cellTemplate.baseMoltenBulkTemperatureKelvin)
               : static_cast<double>(fallbackTemperatureKelvin);
}

[[nodiscard]] inline TranslucentWaterSample makeOuterDynamicWaterSample(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& cellTemplate,
    float resolvedTemperatureKelvin) noexcept {
    if (localFlow.fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water) {
        return {};
    }
    return makeTranslucentWaterSampleFromDecomposition(cellTemplate.oceanSurfaceDecomposition,
                                                       cellTemplate.baseElevationMeters, resolvedTemperatureKelvin,
                                                       cellTemplate.baseMatteAlbedoRgb, 0.0f);
}

[[nodiscard]] inline double resolveDynamicFlowOuterBaseElevationMeters(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& cellTemplate,
    bool hasFloatingSeaIce, bool hasBlendedMobileWater) noexcept {
    if (hasFloatingSeaIce) {
        return cellTemplate.baseElevationMeters - cellTemplate.oceanSurfaceDecomposition.seaIceFreeboardDeltaMeters;
    }
    if (localFlow.fluidKind == engine::surfaceExplorer::SurfaceFlowFluidKind::Water && hasBlendedMobileWater &&
        !cellTemplate.oceanSurfaceDecomposition.hasWater &&
        cellTemplate.oceanSurfaceDecomposition.hasNearbyWaterSurface) {
        return cellTemplate.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters;
    }
    return cellTemplate.baseElevationMeters;
}

[[nodiscard]] inline float resolveBlendedDynamicWaveExposureFraction(double effectiveBlendDouble,
                                                                     float patchWaveExposureFraction) noexcept {
    const float clampedPatchExposure = std::clamp(patchWaveExposureFraction, 0.0f, 1.0f);
    return std::clamp(1.0f + static_cast<float>(effectiveBlendDouble) * (clampedPatchExposure - 1.0f), 0.0f, 1.0f);
}

[[nodiscard]] inline TranslucentWaterSample makeBlendedDynamicWaterSample(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& cellTemplate,
    double effectiveBlendDouble, float blendedMobileDepthMeters, double pureLiquidWaterElevationMeters,
    float waterTemperatureKelvin, double appliedFreeboardMeters, double appliedDraftMeters, float effectiveSeaIceBlend,
    float breakingFoamFraction, float waveExposureFraction = 1.0f) noexcept {
    if (localFlow.fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water) {
        return {};
    }
    const auto& ocean = cellTemplate.oceanSurfaceDecomposition;
    const double dynamicWaterDepthMeters =
        resolveDynamicWaterDepthMeters(localFlow, ocean, effectiveBlendDouble, blendedMobileDepthMeters);
    const bool hasWater = dynamicWaterDepthMeters > 0.0;
    const double solidBedElevationMeters =
        ocean.hasWater ? ocean.solidBedElevationMeters : cellTemplate.baseElevationMeters;
    const glm::vec3 dryBedAlbedoRgb = ocean.hasWater ? ocean.dryBedAlbedoRgb : cellTemplate.baseMatteAlbedoRgb;
    const double resolvedLiquidElevation =
        hasWater ? pureLiquidWaterElevationMeters
                 : (ocean.hasNearbyWaterSurface ? ocean.waterSurfaceReferenceElevationMeters
                                                : pureLiquidWaterElevationMeters);
    const double stillWaterReferenceElevationMeters =
        ocean.hasWater ? ocean.waterSurfaceReferenceElevationMeters : resolvedLiquidElevation;
    return TranslucentWaterSample{
        .solidBedElevationMeters = solidBedElevationMeters,
        .stillWaterReferenceElevationMeters = stillWaterReferenceElevationMeters,
        .liquidWaterElevationMeters = resolvedLiquidElevation,
        .waterDepthMeters = hasWater ? dynamicWaterDepthMeters : 0.0,
        .seaIceFreeboardDeltaMeters = hasWater ? std::max(0.0, appliedFreeboardMeters) : 0.0,
        .seaIceDraftMeters = hasWater ? std::max(0.0, appliedDraftMeters) : 0.0,
        .effectiveSeaIceBlend = hasWater ? std::clamp(effectiveSeaIceBlend, 0.0f, 1.0f) : 0.0f,
        .breakingFoamFraction = hasWater ? std::clamp(breakingFoamFraction, 0.0f, 1.0f) : 0.0f,
        .waveExposureFraction = hasWater ? std::clamp(waveExposureFraction, 0.0f, 1.0f) : 0.0f,
        .waterTemperatureKelvin = waterTemperatureKelvin,
        .seabedWetnessFraction = ocean.hasWater ? ocean.seabedWetnessFraction : 1.0f,
        .dryBedAlbedoRgb = dryBedAlbedoRgb,
        .seaIceSurfaceAlbedoRgb = ocean.seaIceSurfaceAlbedoRgb,
        .hasWater = hasWater,
        .hasNearbyWaterSurface = hasWater || ocean.hasNearbyWaterSurface,
        .inSeaIceZone = hasWater && (ocean.seaIceConcentrationFraction > 1.0e-4f || ocean.seaIceBlendWeight > 1.0e-4f ||
                                     effectiveSeaIceBlend > 1.0e-4f),
        .hasSolidBedElevation = true,
    };
}

[[nodiscard]] inline engine::surfaceExplorer::BlendedShorelineOverlayAttributes sampleFlowTemplateAttributes(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& cellTemplate,
    double& patchElevationOut) noexcept {
    const std::size_t stride = localFlow.gridSideCells;
    const std::size_t southWestIndex = cellTemplate.southWestIndex;
    return engine::surfaceExplorer::sampleLocalFlowGridAttributes(
        localFlow, southWestIndex, southWestIndex + 1U, southWestIndex + stride, southWestIndex + stride + 1U,
        static_cast<double>(cellTemplate.weightEast), static_cast<double>(cellTemplate.weightSouth), patchElevationOut);
}

// Shared exact finalizers ensuring Word A (temperature + optical attributes) and Word B (albedo + snow/water tags)
// stay bit-for-bit identical between evaluateDynamicFlowCell and evaluateFastDynamicMagmaCell.
inline void finalizeOuterMagmaCrustCell(SampledSurfaceCell& outerCellInOut, double outerElevationMeters,
                                        float outerCrustActivityWeight, PackedAlbedoCache& albedoCache) noexcept {
    outerCellInOut.column = engine::surfaceExplorer::makeSurfaceVoxelColumn(outerElevationMeters);
    outerCellInOut.opticalProperties = engine::surfaceExplorer::applyVolcanicOverlaySurfaceOpticalProperties(
        outerCellInOut.opticalProperties, outerCrustActivityWeight, outerCellInOut.surfaceTemperatureKelvin);
    outerCellInOut.packedMatteAlbedo =
        albedoCache.pack(outerCellInOut.matteAlbedoRgb, 0.0f, false, outerCellInOut.opticalProperties.snowIceCover);
    outerCellInOut.stratigraphy = StratigraphicWallProfile{};
}

[[nodiscard]] inline SampledSurfaceCell finalizeDryFlowFallbackCell(const SampledSurfaceCell& baseCell,
                                                                    const DynamicFlowCellTemplate& cellTemplate,
                                                                    PackedAlbedoCache& albedoCache) noexcept {
    SampledSurfaceCell dryCell = baseCell;
    if (dryCell.packedMatteAlbedo == 0.0f) {
        dryCell.packedMatteAlbedo =
            albedoCache.pack(dryCell.matteAlbedoRgb,
                             computeOceanDecompositionLiquidWaterFraction(cellTemplate.oceanSurfaceDecomposition),
                             computeOceanDecompositionContinuousWaterMeshFlag(cellTemplate.oceanSurfaceDecomposition),
                             dryCell.opticalProperties.snowIceCover);
    }
    return dryCell;
}

[[nodiscard]] inline SampledSurfaceCell makeBlendedMagmaFlowCell(const DynamicFlowCellTemplate& cellTemplate,
                                                                 double finalElevationMeters,
                                                                 float finalTemperatureKelvin, glm::vec3 finalAlbedoRgb,
                                                                 float flowBlendFloat, float outerCrustActivityWeight,
                                                                 PackedAlbedoCache& albedoCache) noexcept {
    const float volcanicCoverage =
        flowBlendFloat + (1.0f - flowBlendFloat) * std::clamp(outerCrustActivityWeight, 0.0f, 1.0f);
    const engine::surfaceExplorer::SurfaceOpticalProperties finalOpticalProperties =
        engine::surfaceExplorer::applyVolcanicOverlaySurfaceOpticalProperties(cellTemplate.baseOpticalProperties,
                                                                              volcanicCoverage, finalTemperatureKelvin);
    return SampledSurfaceCell{
        .column = engine::surfaceExplorer::makeSurfaceVoxelColumn(finalElevationMeters),
        .surfaceTemperatureKelvin = finalTemperatureKelvin,
        .matteAlbedoRgb = finalAlbedoRgb,
        .packedMatteAlbedo = albedoCache.pack(finalAlbedoRgb, 0.0f, false, finalOpticalProperties.snowIceCover),
        .opticalProperties = finalOpticalProperties,
    };
}

} // namespace derivean::render::world::detail
