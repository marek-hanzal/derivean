#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"

#include "regional-surface-geometry/constant/SurfaceChunkMagmaCrustConstants.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCellInternal.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
using namespace engine::surfaceExplorer;

void projectDynamicFlowCellTemplateOntoLocalFlow(const LocalSurfaceFlowSnapshot& localFlow,
                                                 DynamicFlowCellTemplate& templateInOut,
                                                 bool& hasAnyBlendedCell) noexcept {
    templateInOut.southWestIndex = invalidLocalFlowCellIndex;
    templateInOut.weightEast = 0.0f;
    templateInOut.weightSouth = 0.0f;
    templateInOut.blendWeight = 0.0f;

    glm::dvec2 localMeters{};
    if (!projectDirectionOntoLocalFlowPatch(localFlow, templateInOut.surfaceDirectionUnit, localMeters)) {
        return;
    }
    const double radialDistance = std::hypot(localMeters.x, localMeters.y);
    if (radialDistance >= localFlow.halfExtentMeters) {
        return;
    }

    const double side = static_cast<double>(localFlow.gridSideCells);
    const double continuousEast = std::clamp(
        (localMeters.x + localFlow.halfExtentMeters) / localFlow.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const double continuousSouth = std::clamp(
        (localMeters.y + localFlow.halfExtentMeters) / localFlow.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const std::size_t maximumBaseIndex = static_cast<std::size_t>(localFlow.gridSideCells - 2U);
    const std::size_t firstColumnIndex = std::min(static_cast<std::size_t>(continuousEast), maximumBaseIndex);
    const std::size_t firstRowIndex = std::min(static_cast<std::size_t>(continuousSouth), maximumBaseIndex);

    const double radialClearance = localFlow.halfExtentMeters - radialDistance;
    double blendWeight = 1.0;
    if (localFlow.edgeBlendMarginMeters > 0.0 && radialClearance < localFlow.edgeBlendMarginMeters) {
        const double normalized = std::clamp(radialClearance / localFlow.edgeBlendMarginMeters, 0.0, 1.0);
        blendWeight = normalized * normalized * normalized * (10.0 - 15.0 * normalized + 6.0 * normalized * normalized);
    }

    templateInOut.southWestIndex =
        static_cast<std::uint32_t>(firstRowIndex * localFlow.gridSideCells + firstColumnIndex);
    templateInOut.weightEast = static_cast<float>(continuousEast - static_cast<double>(firstColumnIndex));
    templateInOut.weightSouth = static_cast<float>(continuousSouth - static_cast<double>(firstRowIndex));
    templateInOut.blendWeight = static_cast<float>(blendWeight);
    hasAnyBlendedCell = true;
}

DynamicFlowCellTemplate buildDynamicFlowCellTemplate(const LocalSurfaceFlowSnapshot& localFlow,
                                                     glm::dvec3 surfaceDirection, double baseElevationMeters,
                                                     float baseTemperatureKelvin, glm::vec3 baseMatteAlbedoRgb,
                                                     bool& hasAnyBlendedCell,
                                                     SurfaceOpticalProperties baseOpticalProperties) noexcept {
    DynamicFlowCellTemplate result{
        .baseElevationMeters = baseElevationMeters,
        .baseTemperatureKelvin = baseTemperatureKelvin,
        .baseMoltenBulkTemperatureKelvin = baseTemperatureKelvin,
        .baseMatteAlbedoRgb = baseMatteAlbedoRgb,
        .surfaceDirectionUnit = surfaceDirection,
        .baseOpticalProperties = baseOpticalProperties,
    };
    projectDynamicFlowCellTemplateOntoLocalFlow(localFlow, result, hasAnyBlendedCell);
    return result;
}

SampledSurfaceCell evaluateDynamicFlowCell(const LocalSurfaceFlowSnapshot& localFlow,
                                           const DynamicFlowCellTemplate& cellTemplate,
                                           const SampledSurfaceCell& baseCell, PackedAlbedoCache& albedoCache,
                                           double* continuousElevationMetersOut, TranslucentWaterSample* waterSampleOut,
                                           bool skipOpenWaterSurfaceWaves,
                                           glm::vec4 patchToChartVelocityBasis) noexcept {
    if (cellTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        SampledSurfaceCell outerCell = baseCell;
        double outerElevation = cellTemplate.baseElevationMeters;
        const double outerBulkTemperatureKelvin =
            detail::resolveTemplateOuterBulkTemperatureKelvin(cellTemplate, outerCell.surfaceTemperatureKelvin);
        float outerCrustActivityWeight = 0.0f;
        float outerMoltenPlateWeight = 0.0f;
        if (applyMagmaOceanCrustToFlowOverlay(
                localFlow, cellTemplate.surfaceDirectionUnit, 0.25, outerBulkTemperatureKelvin, 1.0, 1.0,
                outerElevation, outerCell.surfaceTemperatureKelvin, outerCell.matteAlbedoRgb, true, false, 0.0, 0.0,
                0.0, &outerCrustActivityWeight, nullptr, &outerMoltenPlateWeight)) {
            detail::finalizeOuterMagmaCrustCell(outerCell, outerElevation, outerCrustActivityWeight, albedoCache,
                                                outerMoltenPlateWeight >=
                                                    surfaceChunkMagmaCrustAuthoritativeWeightThreshold);
        } else if (localFlow.useUniformAmbientShaderCooling) {
            outerCell.surfaceTemperatureKelvin =
                evaluateAmbientQuiescentSkinTemperatureKelvin(localFlow, baseCell.surfaceTemperatureKelvin);
        }
        if (continuousElevationMetersOut != nullptr) {
            *continuousElevationMetersOut = outerElevation;
        }
        if (waterSampleOut != nullptr) {
            *waterSampleOut =
                detail::makeOuterDynamicWaterSample(localFlow, cellTemplate, outerCell.surfaceTemperatureKelvin);
        }
        return outerCell;
    }

    double patchElevation = 0.0;
    const BlendedShorelineOverlayAttributes blended =
        detail::sampleFlowTemplateAttributes(localFlow, cellTemplate, patchElevation);
    float patchTemperature = blended.temperatureKelvin;
    glm::vec3 patchAlbedo = blended.matteAlbedoRgb;

    const bool isMagmaPatch = localFlow.fluidKind == SurfaceFlowFluidKind::Magma;
    float patchMoltenPlateWeight = 0.0f;
    if (isMagmaPatch) {
        static_cast<void>(applyMagmaOceanCrustToFlowOverlay(
            localFlow, cellTemplate.surfaceDirectionUnit, 0.25, static_cast<double>(blended.bulkTemperatureKelvin),
            static_cast<double>(blended.mobileDepthMeters), static_cast<double>(blended.liquidMassFraction),
            patchElevation, patchTemperature, patchAlbedo, false, false, 0.0, 0.0, 0.0, nullptr, nullptr,
            &patchMoltenPlateWeight));
    }

    const double effectiveBlendDouble =
        resolveLocalFlowOverlayBlendWeight(localFlow, blended, static_cast<double>(cellTemplate.blendWeight));
    if (!(effectiveBlendDouble > 0.0)) {
        if (continuousElevationMetersOut != nullptr) {
            *continuousElevationMetersOut = cellTemplate.baseElevationMeters;
        }
        if (waterSampleOut != nullptr) {
            *waterSampleOut =
                detail::makeOuterDynamicWaterSample(localFlow, cellTemplate, baseCell.surfaceTemperatureKelvin);
        }
        return detail::finalizeDryFlowFallbackCell(baseCell, cellTemplate, albedoCache);
    }
    const bool hasFloatingSeaIce = localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
                                   hasFloatingSeaIceDecomposition(cellTemplate.oceanSurfaceDecomposition);
    const bool isDryCoastalWaterCell = localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
                                       !(blended.mobileDepthMeters > 0.0f) &&
                                       !cellTemplate.oceanSurfaceDecomposition.hasWater;
    const float blendFloat = static_cast<float>(effectiveBlendDouble);
    double finalElevation = isDryCoastalWaterCell ? cellTemplate.baseElevationMeters : patchElevation;
    float finalTemperature = patchTemperature;
    glm::vec3 finalAlbedo = patchAlbedo;
    float outerCrustActivityWeight = 0.0f;
    float outerMoltenPlateWeight = 0.0f;
    if (blendFloat < 1.0f) {
        double outerBaseElevation = detail::resolveDynamicFlowOuterBaseElevationMeters(
            localFlow, cellTemplate, hasFloatingSeaIce, blended.mobileDepthMeters > 0.0f);
        float outerBaseTemperature = cellTemplate.baseTemperatureKelvin;
        glm::vec3 outerBaseAlbedo =
            hasFloatingSeaIce ? evaluatePopeFryWaterAlbedoRgb(
                                    cellTemplate.oceanSurfaceDecomposition.dryBedAlbedoRgb,
                                    cellTemplate.oceanSurfaceDecomposition.effectiveWaterDepthMeters,
                                    static_cast<double>(cellTemplate.oceanSurfaceDecomposition.seabedWetnessFraction))
                              : cellTemplate.baseMatteAlbedoRgb;
        const double outerBulkTemperatureKelvin =
            detail::resolveTemplateOuterBulkTemperatureKelvin(cellTemplate, outerBaseTemperature);
        if ((!isMagmaPatch || !applyMagmaOceanCrustToFlowOverlay(
                                  localFlow, cellTemplate.surfaceDirectionUnit, 0.25, outerBulkTemperatureKelvin, 1.0,
                                  1.0, outerBaseElevation, outerBaseTemperature, outerBaseAlbedo, true, false, 0.0, 0.0,
                                  0.0, &outerCrustActivityWeight, nullptr, &outerMoltenPlateWeight)) &&
            localFlow.useUniformAmbientShaderCooling) {
            outerBaseTemperature =
                evaluateAmbientQuiescentSkinTemperatureKelvin(localFlow, cellTemplate.baseTemperatureKelvin);
        }
        if (!isDryCoastalWaterCell) {
            finalElevation = outerBaseElevation + effectiveBlendDouble * (patchElevation - outerBaseElevation);
        }
        finalTemperature = outerBaseTemperature + blendFloat * (patchTemperature - outerBaseTemperature);
        finalAlbedo = outerBaseAlbedo + blendFloat * (patchAlbedo - outerBaseAlbedo);
    }
    float breakingFoamFraction = 0.0f, effectiveSeaIceBlend = 0.0f;
    double appliedFreeboardMeters = 0.0, appliedDraftMeters = 0.0;
    if (!skipOpenWaterSurfaceWaves || hasFloatingSeaIce) {
        applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
            localFlow, cellTemplate.oceanSurfaceDecomposition, cellTemplate.surfaceDirectionUnit, effectiveBlendDouble,
            hasFloatingSeaIce, finalElevation, &finalAlbedo, nullptr, &breakingFoamFraction, &effectiveSeaIceBlend,
            &appliedFreeboardMeters, &appliedDraftMeters, &blended.waveExposureFraction,
            &blended.shallowWaterBreakingFoamFraction);
    }
    const double pureLiquidWaterElevationMeters = finalElevation - appliedFreeboardMeters;
    const double solidBedElevationMeters = cellTemplate.oceanSurfaceDecomposition.hasWater
                                               ? cellTemplate.oceanSurfaceDecomposition.solidBedElevationMeters
                                               : cellTemplate.baseElevationMeters;
    const double resolvedDynamicWaterDepthMeters = detail::resolveClampedDynamicWaterDepthMeters(
        localFlow, cellTemplate.oceanSurfaceDecomposition, effectiveBlendDouble, blended.mobileDepthMeters,
        solidBedElevationMeters, pureLiquidWaterElevationMeters);
    const bool isDryAboveWaterlineBeachCell = localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
                                              !cellTemplate.oceanSurfaceDecomposition.hasWater &&
                                              !(resolvedDynamicWaterDepthMeters > 1.0e-4);
    if (localFlow.fluidKind == SurfaceFlowFluidKind::Water && !(resolvedDynamicWaterDepthMeters > 1.0e-4)) {
        breakingFoamFraction = 0.0f;
    }
    if (isDryAboveWaterlineBeachCell) {
        finalElevation = cellTemplate.baseElevationMeters;
        finalAlbedo = cellTemplate.baseMatteAlbedoRgb;
    }
    if (continuousElevationMetersOut != nullptr) {
        *continuousElevationMetersOut = finalElevation;
    }
    if (waterSampleOut != nullptr) {
        const float effectiveWaveExposure = detail::resolveBlendedDynamicWaveExposureFraction(
            effectiveBlendDouble, blended.waveExposureFraction,
            cellTemplate.oceanSurfaceDecomposition.oceanSignificantWaveHeightMeters);
        float velocityEastChart = 0.0f, velocitySouthChart = 0.0f;
        detail::rotatePatchVelocityToChartMetersPerSecond(
            blended.surfaceVelocityEastMetersPerSecond, blended.surfaceVelocitySouthMetersPerSecond,
            patchToChartVelocityBasis, blendFloat, velocityEastChart, velocitySouthChart);
        *waterSampleOut = detail::makeBlendedDynamicWaterSample(
            localFlow, cellTemplate, effectiveBlendDouble, blended.mobileDepthMeters, pureLiquidWaterElevationMeters,
            isDryAboveWaterlineBeachCell ? cellTemplate.baseTemperatureKelvin : finalTemperature,
            appliedFreeboardMeters, appliedDraftMeters, effectiveSeaIceBlend, breakingFoamFraction,
            effectiveWaveExposure, velocityEastChart, velocitySouthChart);
    }
    if (isMagmaPatch) {
        const float combinedMoltenPlateWeight =
            blendFloat * patchMoltenPlateWeight + (1.0f - blendFloat) * outerMoltenPlateWeight;
        return detail::makeBlendedMagmaFlowCell(
            cellTemplate, finalElevation, finalTemperature, finalAlbedo, blendFloat, outerCrustActivityWeight,
            albedoCache, combinedMoltenPlateWeight >= surfaceChunkMagmaCrustAuthoritativeWeightThreshold);
    }
    if (isDryAboveWaterlineBeachCell) {
        return detail::makeDryAboveWaterlineBeachCell(cellTemplate, solidBedElevationMeters,
                                                      pureLiquidWaterElevationMeters, isDryCoastalWaterCell,
                                                      finalTemperature, effectiveBlendDouble, albedoCache);
    }
    const SurfaceOpticalProperties finalOpticalProperties = applyWaterFlowOverlaySurfaceOpticalProperties(
        cellTemplate.baseOpticalProperties, blendFloat, resolvedDynamicWaterDepthMeters, effectiveSeaIceBlend,
        finalTemperature);
    const bool hasLiquidWater = resolvedDynamicWaterDepthMeters > 1.0e-4;
    const float liquidWaterFraction = computeLiquidWaterSurfaceFraction(hasLiquidWater, resolvedDynamicWaterDepthMeters,
                                                                        effectiveSeaIceBlend, breakingFoamFraction);
    return SampledSurfaceCell{
        .column = makeSurfaceVoxelColumn(finalElevation),
        .surfaceTemperatureKelvin = finalTemperature,
        .matteAlbedoRgb = finalAlbedo,
        .packedMatteAlbedo = albedoCache.pack(finalAlbedo, liquidWaterFraction, finalOpticalProperties.snowIceCover),
        .opticalProperties = finalOpticalProperties,
    };
}

} // namespace derivean::render::world
