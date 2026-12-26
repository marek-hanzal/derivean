#pragma once

#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world::detail {

[[nodiscard]] inline glm::vec4 computePatchToChartVelocityBasis(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const engine::surfaceExplorer::SurfaceExplorer& explorer) noexcept {
    if (glm::dot(localFlow.eastAxisUnit, localFlow.eastAxisUnit) <= 1.0e-12 ||
        glm::dot(localFlow.southAxisUnit, localFlow.southAxisUnit) <= 1.0e-12) {
        return glm::vec4{1.0f, 0.0f, 0.0f, 1.0f};
    }
    return glm::vec4{
        static_cast<float>(glm::dot(localFlow.eastAxisUnit, explorer.east)),
        static_cast<float>(glm::dot(localFlow.southAxisUnit, explorer.east)),
        static_cast<float>(glm::dot(localFlow.eastAxisUnit, explorer.south)),
        static_cast<float>(glm::dot(localFlow.southAxisUnit, explorer.south)),
    };
}

inline void rotatePatchVelocityToChartMetersPerSecond(float patchVelocityEastMetersPerSecond,
                                                      float patchVelocitySouthMetersPerSecond,
                                                      glm::vec4 patchToChartVelocityBasis, float blendFloat,
                                                      float& velocityEastChartOut,
                                                      float& velocitySouthChartOut) noexcept {
    if (!std::isfinite(patchVelocityEastMetersPerSecond) || !std::isfinite(patchVelocitySouthMetersPerSecond) ||
        !(blendFloat > 0.0f)) {
        velocityEastChartOut = 0.0f;
        velocitySouthChartOut = 0.0f;
        return;
    }
    velocityEastChartOut = blendFloat * (patchToChartVelocityBasis.x * patchVelocityEastMetersPerSecond +
                                         patchToChartVelocityBasis.y * patchVelocitySouthMetersPerSecond);
    velocitySouthChartOut = blendFloat * (patchToChartVelocityBasis.z * patchVelocityEastMetersPerSecond +
                                          patchToChartVelocityBasis.w * patchVelocitySouthMetersPerSecond);
}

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
                                                                     float patchWaveExposureFraction,
                                                                     float oceanSignificantWaveHeightMeters) noexcept {
    const float farFieldExposure = evaluateFarFieldWaveExposureBaseline(oceanSignificantWaveHeightMeters);
    const float clampedPatchExposure = std::clamp(patchWaveExposureFraction, 0.0f, 1.0f);
    return std::clamp(farFieldExposure +
                          static_cast<float>(effectiveBlendDouble) * (clampedPatchExposure - farFieldExposure),
                      0.0f, 1.0f);
}

[[nodiscard]] inline double resolveClampedDynamicWaterDepthMeters(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& oceanDecomposition, double effectiveBlendDouble,
    float blendedMobileDepthMeters, double solidBedElevationMeters, double pureLiquidWaterElevationMeters) noexcept {
    const double rawDepthMeters =
        resolveDynamicWaterDepthMeters(localFlow, oceanDecomposition, effectiveBlendDouble, blendedMobileDepthMeters);
    return engine::surfaceExplorer::clampDynamicWaterDepthOverDryBedMeters(localFlow.fluidKind, oceanDecomposition,
                                                                           rawDepthMeters, solidBedElevationMeters,
                                                                           pureLiquidWaterElevationMeters);
}

[[nodiscard]] inline glm::vec3 resolveTemplateDryBedAlbedoRgb(const DynamicFlowCellTemplate& cellTemplate) noexcept {
    const auto& ocean = cellTemplate.oceanSurfaceDecomposition;
    return glm::dot(ocean.dryBedAlbedoRgb, ocean.dryBedAlbedoRgb) > 1.0e-12f ? ocean.dryBedAlbedoRgb
                                                                             : cellTemplate.baseMatteAlbedoRgb;
}

[[nodiscard]] inline TranslucentWaterSample makeBlendedDynamicWaterSample(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& cellTemplate,
    double effectiveBlendDouble, float blendedMobileDepthMeters, double pureLiquidWaterElevationMeters,
    float waterTemperatureKelvin, double appliedFreeboardMeters, double appliedDraftMeters, float effectiveSeaIceBlend,
    float breakingFoamFraction, float waveExposureFraction = 1.0f, float velocityEastChartMetersPerSecond = 0.0f,
    float velocitySouthChartMetersPerSecond = 0.0f) noexcept {
    if (localFlow.fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water) {
        return {};
    }
    const auto& ocean = cellTemplate.oceanSurfaceDecomposition;
    const double solidBedElevationMeters =
        ocean.hasWater ? ocean.solidBedElevationMeters : cellTemplate.baseElevationMeters;
    const double resolvedDynamicWaterDepthMeters =
        resolveClampedDynamicWaterDepthMeters(localFlow, ocean, effectiveBlendDouble, blendedMobileDepthMeters,
                                              solidBedElevationMeters, pureLiquidWaterElevationMeters);
    const bool hasWater = resolvedDynamicWaterDepthMeters > 1.0e-4;
    const glm::vec3 dryBedAlbedoRgb = resolveTemplateDryBedAlbedoRgb(cellTemplate);
    const double resolvedLiquidElevation =
        hasWater
            ? pureLiquidWaterElevationMeters
            : (ocean.hasWater ? std::min(pureLiquidWaterElevationMeters, ocean.waterSurfaceReferenceElevationMeters)
                              : (ocean.hasNearbyWaterSurface ? ocean.waterSurfaceReferenceElevationMeters
                                                             : pureLiquidWaterElevationMeters));
    const double stillWaterReferenceElevationMeters =
        ocean.hasWater ? ocean.waterSurfaceReferenceElevationMeters : resolvedLiquidElevation;
    const float seabedWetnessFraction =
        ocean.hasWater ? ocean.seabedWetnessFraction
                       : (hasWater ? engine::surfaceExplorer::computeSubmergedWaterFlowWetnessFraction(
                                         cellTemplate.baseOpticalProperties.wetness, resolvedDynamicWaterDepthMeters,
                                         waterTemperatureKelvin, effectiveBlendDouble, effectiveSeaIceBlend)
                                   : cellTemplate.baseOpticalProperties.wetness);
    return TranslucentWaterSample{
        .solidBedElevationMeters = solidBedElevationMeters,
        .stillWaterReferenceElevationMeters = stillWaterReferenceElevationMeters,
        .liquidWaterElevationMeters = resolvedLiquidElevation,
        .waterDepthMeters = hasWater ? resolvedDynamicWaterDepthMeters : 0.0,
        .seaIceFreeboardDeltaMeters = hasWater ? std::max(0.0, appliedFreeboardMeters) : 0.0,
        .seaIceDraftMeters = hasWater ? std::max(0.0, appliedDraftMeters) : 0.0,
        .effectiveSeaIceBlend = hasWater ? std::clamp(effectiveSeaIceBlend, 0.0f, 1.0f) : 0.0f,
        .breakingFoamFraction = hasWater ? std::clamp(breakingFoamFraction, 0.0f, 1.0f) : 0.0f,
        .waveExposureFraction = hasWater ? std::clamp(waveExposureFraction, 0.0f, 1.0f) : 0.0f,
        .velocityEastChartMetersPerSecond =
            (hasWater && std::isfinite(velocityEastChartMetersPerSecond)) ? velocityEastChartMetersPerSecond : 0.0f,
        .velocitySouthChartMetersPerSecond =
            (hasWater && std::isfinite(velocitySouthChartMetersPerSecond)) ? velocitySouthChartMetersPerSecond : 0.0f,
        .waterTemperatureKelvin = waterTemperatureKelvin,
        .seabedWetnessFraction = seabedWetnessFraction,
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
    const auto blended = engine::surfaceExplorer::sampleLocalFlowGridAttributes(
        localFlow, southWestIndex, southWestIndex + 1U, southWestIndex + stride, southWestIndex + stride + 1U,
        static_cast<double>(cellTemplate.weightEast), static_cast<double>(cellTemplate.weightSouth), patchElevationOut);
    if (localFlow.fluidKind == engine::surfaceExplorer::SurfaceFlowFluidKind::Water &&
        localFlow.mobileDepthMeters.size() >= stride * stride && !(blended.mobileDepthMeters > 0.0f)) {
        const auto& ocean = cellTemplate.oceanSurfaceDecomposition;
        patchElevationOut = ocean.hasWater ? ocean.solidBedElevationMeters : cellTemplate.baseElevationMeters;
    }
    return blended;
}

// Shared exact finalizers keeping Word A and Word B bit-exact across dynamic flow evaluation paths.
inline void finalizeOuterMagmaCrustCell(SampledSurfaceCell& outerCellInOut, double outerElevationMeters,
                                        float outerCrustActivityWeight, PackedAlbedoCache& albedoCache,
                                        bool authoritativeMoltenPlate = false) noexcept {
    outerCellInOut.column = engine::surfaceExplorer::makeSurfaceVoxelColumn(outerElevationMeters);
    outerCellInOut.opticalProperties = engine::surfaceExplorer::applyVolcanicOverlaySurfaceOpticalProperties(
        outerCellInOut.opticalProperties, outerCrustActivityWeight, outerCellInOut.surfaceTemperatureKelvin);
    outerCellInOut.packedMatteAlbedo =
        albedoCache.pack(outerCellInOut.matteAlbedoRgb, 0.0f, outerCellInOut.opticalProperties.snowIceCover);
    outerCellInOut.authoritativeMoltenPlate = authoritativeMoltenPlate;
}

[[nodiscard]] inline SampledSurfaceCell finalizeDryFlowFallbackCell(const SampledSurfaceCell& baseCell,
                                                                    const DynamicFlowCellTemplate& cellTemplate,
                                                                    PackedAlbedoCache& albedoCache) noexcept {
    SampledSurfaceCell dryCell = baseCell;
    if (dryCell.packedMatteAlbedo == 0.0f) {
        dryCell.packedMatteAlbedo =
            albedoCache.pack(dryCell.matteAlbedoRgb,
                             computeOceanDecompositionLiquidWaterFraction(cellTemplate.oceanSurfaceDecomposition),
                             dryCell.opticalProperties.snowIceCover);
    }
    return dryCell;
}

[[nodiscard]] inline SampledSurfaceCell makeBlendedMagmaFlowCell(const DynamicFlowCellTemplate& cellTemplate,
                                                                 double finalElevationMeters,
                                                                 float finalTemperatureKelvin, glm::vec3 finalAlbedoRgb,
                                                                 float flowBlendFloat, float outerCrustActivityWeight,
                                                                 PackedAlbedoCache& albedoCache,
                                                                 bool authoritativeMoltenPlate = false) noexcept {
    const float volcanicCoverage =
        flowBlendFloat + (1.0f - flowBlendFloat) * std::clamp(outerCrustActivityWeight, 0.0f, 1.0f);
    const engine::surfaceExplorer::SurfaceOpticalProperties finalOpticalProperties =
        engine::surfaceExplorer::applyVolcanicOverlaySurfaceOpticalProperties(cellTemplate.baseOpticalProperties,
                                                                              volcanicCoverage, finalTemperatureKelvin);
    return SampledSurfaceCell{
        .column = engine::surfaceExplorer::makeSurfaceVoxelColumn(finalElevationMeters),
        .surfaceTemperatureKelvin = finalTemperatureKelvin,
        .matteAlbedoRgb = finalAlbedoRgb,
        .packedMatteAlbedo = albedoCache.pack(finalAlbedoRgb, 0.0f, finalOpticalProperties.snowIceCover),
        .opticalProperties = finalOpticalProperties,
        .authoritativeMoltenPlate = authoritativeMoltenPlate,
    };
}

[[nodiscard]] inline SampledSurfaceCell makeDryAboveWaterlineBeachCell(
    const DynamicFlowCellTemplate& cellTemplate, double solidBedElevationMeters, double pureLiquidWaterElevationMeters,
    bool isDryCoastalWaterCell, float flowTemperatureKelvin, double effectiveBlendDouble,
    PackedAlbedoCache& albedoCache) noexcept {
    glm::vec3 dryAlbedoRgb = cellTemplate.baseMatteAlbedoRgb;
    engine::surfaceExplorer::SurfaceOpticalProperties dryOpticalProperties = cellTemplate.baseOpticalProperties;
    engine::surfaceExplorer::applyDryAboveWaterlineCapillarySwashToSurface(
        cellTemplate.oceanSurfaceDecomposition, solidBedElevationMeters, pureLiquidWaterElevationMeters,
        isDryCoastalWaterCell, flowTemperatureKelvin, effectiveBlendDouble, dryAlbedoRgb, dryOpticalProperties);
    const float dryTemperatureKelvin = cellTemplate.baseTemperatureKelvin;
    dryOpticalProperties =
        engine::surfaceExplorer::sanitizeSurfaceOpticalProperties(dryOpticalProperties, dryTemperatureKelvin);
    return SampledSurfaceCell{
        .column = engine::surfaceExplorer::makeSurfaceVoxelColumn(cellTemplate.baseElevationMeters),
        .surfaceTemperatureKelvin = dryTemperatureKelvin,
        .matteAlbedoRgb = dryAlbedoRgb,
        .packedMatteAlbedo = albedoCache.pack(dryAlbedoRgb, 0.0f, dryOpticalProperties.snowIceCover),
        .opticalProperties = dryOpticalProperties,
    };
}

} // namespace derivean::render::world::detail
