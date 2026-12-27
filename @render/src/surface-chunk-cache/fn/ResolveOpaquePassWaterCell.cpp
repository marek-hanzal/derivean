#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;

[[nodiscard]] glm::vec3 evaluateSubmergedSeabedAlbedoRgb(const TranslucentWaterSample& waterSample,
                                                         glm::vec3 fallbackAlbedoRgb,
                                                         float* abyssalBlendWeightOut = nullptr) noexcept {
    const glm::vec3 dryBedAlbedoRgb = glm::dot(waterSample.dryBedAlbedoRgb, waterSample.dryBedAlbedoRgb) > 1.0e-12f
                                          ? waterSample.dryBedAlbedoRgb
                                          : fallbackAlbedoRgb;
    const glm::vec3 wettedRockAlbedoRgb =
        evaluateLeknerDorfWetRockAlbedoRgb(dryBedAlbedoRgb, static_cast<double>(waterSample.seabedWetnessFraction));
    const double trueWaterDepthMeters = std::max(waterSample.waterDepthMeters, waterSample.liquidWaterElevationMeters -
                                                                                   waterSample.solidBedElevationMeters);
    const float abyssalBlendWeight = static_cast<float>(magmaCrustSmoothRamp(
        trueWaterDepthMeters, abyssalSeabedAlbedoBlendStartDepthMeters, maximumOpaqueSeabedDepthBelowWaterMeters));
    if (abyssalBlendWeightOut != nullptr) {
        *abyssalBlendWeightOut = abyssalBlendWeight;
    }
    return glm::mix(wettedRockAlbedoRgb, deepOceanAbyssalScatterRgb, abyssalBlendWeight);
}

} // namespace

TranslucentWaterSample makeTranslucentWaterSampleFromDecomposition(
    const OceanAndSeaIceSurfaceDecomposition& decomposition, double fallbackElevationMeters,
    float surfaceTemperatureKelvin, glm::vec3 fallbackAlbedoRgb, float breakingFoamFraction) noexcept {
    const double stillWaterReferenceElevationMeters = (decomposition.hasWater || decomposition.hasNearbyWaterSurface)
                                                          ? decomposition.waterSurfaceReferenceElevationMeters
                                                          : fallbackElevationMeters;
    const double liquidWaterElevationMeters =
        decomposition.hasWater ? (stillWaterReferenceElevationMeters + decomposition.liquidWaveDisplacementMeters)
                               : stillWaterReferenceElevationMeters;
    const double solidBedElevationMeters =
        decomposition.hasWater ? decomposition.solidBedElevationMeters : fallbackElevationMeters;
    const glm::vec3 dryBedAlbedoRgb = glm::dot(decomposition.dryBedAlbedoRgb, decomposition.dryBedAlbedoRgb) > 1.0e-12f
                                          ? decomposition.dryBedAlbedoRgb
                                          : fallbackAlbedoRgb;
    return TranslucentWaterSample{
        .solidBedElevationMeters = solidBedElevationMeters,
        .stillWaterReferenceElevationMeters = stillWaterReferenceElevationMeters,
        .liquidWaterElevationMeters = liquidWaterElevationMeters,
        .waterDepthMeters = decomposition.hasWater
                                ? std::max(std::max(0.0, decomposition.effectiveWaterDepthMeters),
                                           std::max(0.0, liquidWaterElevationMeters - solidBedElevationMeters))
                                : 0.0,
        .seaIceFreeboardDeltaMeters =
            decomposition.hasWater ? std::max(0.0, decomposition.seaIceFreeboardDeltaMeters) : 0.0,
        .seaIceDraftMeters = decomposition.hasWater ? std::max(0.0, decomposition.seaIceDraftMeters) : 0.0,
        .effectiveSeaIceBlend = decomposition.hasWater ? std::clamp(decomposition.seaIceBlendWeight, 0.0f, 1.0f) : 0.0f,
        .breakingFoamFraction = decomposition.hasWater ? std::clamp(breakingFoamFraction, 0.0f, 1.0f) : 0.0f,
        .waveExposureFraction = decomposition.hasWater ? evaluateFarFieldWaveExposureBaseline(
                                                             decomposition.oceanSignificantWaveHeightMeters)
                                                       : 0.0f,
        .waterTemperatureKelvin = surfaceTemperatureKelvin,
        .seabedWetnessFraction = decomposition.seabedWetnessFraction,
        .dryBedAlbedoRgb = dryBedAlbedoRgb,
        .seaIceSurfaceAlbedoRgb = decomposition.seaIceSurfaceAlbedoRgb,
        .hasWater = decomposition.hasWater,
        .hasNearbyWaterSurface = decomposition.hasNearbyWaterSurface || decomposition.hasWater,
        .inSeaIceZone = decomposition.hasWater && (decomposition.seaIceConcentrationFraction > 1.0e-4f ||
                                                   decomposition.seaIceBlendWeight > 1.0e-4f),
        .hasSolidBedElevation = true,
    };
}

double computeClampedOpaqueSeabedElevationMeters(double solidBedElevationMeters,
                                                 double stillWaterReferenceElevationMeters,
                                                 double liquidWaterElevationMeters) noexcept {
    // Quantize the deep-ocean abyssal proxy floor to an 8 m step anchored to wave-free still-water elevation so
    // live JONSWAP waves and sub-meter geoid drift never generate phantom stair-step voxel walls at -64 m depth,
    // while shallow/shelf and sloping coastal beach terrain preserves exact continuous solid seabed geometry.
    const double rawAbyssalFloorMeters = stillWaterReferenceElevationMeters - maximumOpaqueSeabedDepthBelowWaterMeters;
    const double quantizedAbyssalFloorMeters = std::round(rawAbyssalFloorMeters / 8.0) * 8.0;
    const double clampedFloor = std::min(quantizedAbyssalFloorMeters, liquidWaterElevationMeters);
    return std::max(solidBedElevationMeters, clampedFloor);
}

double resolveOpaquePassElevationForTranslucentWater(double originalElevationMeters,
                                                     const TranslucentWaterSample& waterSample) noexcept {
    if (!waterSample.hasWater) {
        return waterSample.hasSolidBedElevation ? waterSample.solidBedElevationMeters : originalElevationMeters;
    }
    if (waterSample.effectiveSeaIceBlend >= floatingSeaIceOpaquePassThreshold) {
        return waterSample.liquidWaterElevationMeters + std::max(0.0, waterSample.seaIceFreeboardDeltaMeters);
    }
    return computeClampedOpaqueSeabedElevationMeters(waterSample.solidBedElevationMeters,
                                                     waterSample.stillWaterReferenceElevationMeters,
                                                     waterSample.liquidWaterElevationMeters);
}

SampledSurfaceCell resolveOpaquePassSolidCellForTranslucentWater(const SampledSurfaceCell& originalCell,
                                                                 double originalElevationMeters,
                                                                 const TranslucentWaterSample& waterSample,
                                                                 double* opaqueElevationMetersOut) noexcept {
    if (!waterSample.hasWater) {
        const double dryElevationMeters =
            waterSample.hasSolidBedElevation ? waterSample.solidBedElevationMeters : originalElevationMeters;
        if (opaqueElevationMetersOut != nullptr) {
            *opaqueElevationMetersOut = dryElevationMeters;
        }
        SampledSurfaceCell dryCell = originalCell;
        if (waterSample.hasSolidBedElevation) {
            SurfaceVoxelColumn dryColumn = makeSurfaceVoxelColumn(dryElevationMeters);
            if (hasSurfaceGap(originalCell.column) && originalCell.column.ceilingLayer < dryColumn.topLayer) {
                dryColumn.floorLayer = originalCell.column.floorLayer;
                dryColumn.ceilingLayer = originalCell.column.ceilingLayer;
            }
            dryCell.column = dryColumn;
        }
        if (dryCell.packedMatteAlbedo == 0.0f) {
            dryCell.packedMatteAlbedo =
                packSurfaceMatteAlbedoToSafeFloat(dryCell.matteAlbedoRgb, 0.0f, dryCell.opticalProperties.snowIceCover);
        }
        return dryCell;
    }

    float abyssalBlendWeight = 0.0f;
    const glm::vec3 seabedAlbedoRgb =
        evaluateSubmergedSeabedAlbedoRgb(waterSample, originalCell.matteAlbedoRgb, &abyssalBlendWeight);
    const double clampedSeabedElevationMeters = computeClampedOpaqueSeabedElevationMeters(
        waterSample.solidBedElevationMeters, waterSample.stillWaterReferenceElevationMeters,
        waterSample.liquidWaterElevationMeters);
    if (waterSample.effectiveSeaIceBlend >= floatingSeaIceOpaquePassThreshold) {
        const double iceTopElevationMeters =
            waterSample.liquidWaterElevationMeters + std::max(0.0, waterSample.seaIceFreeboardDeltaMeters);
        const SurfaceVoxelColumn iceColumn = makeSurfaceVoxelColumn(iceTopElevationMeters);
        const glm::vec3 seaIceAlbedoRgb =
            glm::dot(waterSample.seaIceSurfaceAlbedoRgb, waterSample.seaIceSurfaceAlbedoRgb) > 1.0e-12f
                ? waterSample.seaIceSurfaceAlbedoRgb
                : originalCell.matteAlbedoRgb;
        if (opaqueElevationMetersOut != nullptr) {
            *opaqueElevationMetersOut = iceTopElevationMeters;
        }
        SurfaceOpticalProperties iceOpticalProperties = originalCell.opticalProperties;
        applySeaIceSurfaceOpticalProperties(iceOpticalProperties, waterSample.effectiveSeaIceBlend,
                                            static_cast<double>(originalCell.surfaceTemperatureKelvin));
        iceOpticalProperties =
            sanitizeSurfaceOpticalProperties(iceOpticalProperties, originalCell.surfaceTemperatureKelvin);
        return SampledSurfaceCell{
            .column = iceColumn,
            .surfaceTemperatureKelvin = originalCell.surfaceTemperatureKelvin,
            .matteAlbedoRgb = seaIceAlbedoRgb,
            .packedMatteAlbedo =
                packSurfaceMatteAlbedoToSafeFloat(seaIceAlbedoRgb, 0.0f, iceOpticalProperties.snowIceCover),
            .packedGapFloorAlbedo = packSurfaceMatteAlbedoToSafeFloat(seabedAlbedoRgb, 0.0f),
            .opticalProperties = iceOpticalProperties,
        };
    }

    SurfaceVoxelColumn seabedColumn = makeSurfaceVoxelColumn(clampedSeabedElevationMeters);
    if (hasSurfaceGap(originalCell.column) && originalCell.column.ceilingLayer < seabedColumn.topLayer) {
        seabedColumn.floorLayer = originalCell.column.floorLayer;
        seabedColumn.ceilingLayer = originalCell.column.ceilingLayer;
    }
    if (opaqueElevationMetersOut != nullptr) {
        *opaqueElevationMetersOut = clampedSeabedElevationMeters;
    }
    SurfaceOpticalProperties seabedOpticalProperties =
        sanitizeSurfaceOpticalProperties(originalCell.opticalProperties, originalCell.surfaceTemperatureKelvin);
    seabedOpticalProperties.wetness = 1.0f;
    seabedOpticalProperties.snowIceCover = 0.0f;
    const float solidSeabedVisibility = 1.0f - abyssalBlendWeight;
    seabedOpticalProperties.exposedBedrockStrata *= solidSeabedVisibility;
    seabedOpticalProperties.mineralGrainScale *= solidSeabedVisibility;
    return SampledSurfaceCell{
        .column = seabedColumn,
        .surfaceTemperatureKelvin = originalCell.surfaceTemperatureKelvin,
        .matteAlbedoRgb = seabedAlbedoRgb,
        .packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(seabedAlbedoRgb, 0.0f),
        .opticalProperties = seabedOpticalProperties,
    };
}

SampledSurfaceCell resolveOpaquePassCellFromMaterialSample(const SurfaceMaterialSample& materialSample,
                                                           double originalElevationMeters,
                                                           TranslucentWaterSample* waterSampleOut,
                                                           double* opaqueElevationMetersOut) noexcept {
    const TranslucentWaterSample waterSample = makeTranslucentWaterSampleFromDecomposition(
        materialSample.oceanSurfaceDecomposition, originalElevationMeters, materialSample.surfaceTemperatureKelvin,
        materialSample.matteAlbedoRgb, materialSample.breakingWaveFoamFraction);
    if (waterSampleOut != nullptr) {
        *waterSampleOut = waterSample;
    }
    const SampledSurfaceCell rawCell{
        .column = materialSample.column,
        .surfaceTemperatureKelvin = materialSample.surfaceTemperatureKelvin,
        .matteAlbedoRgb = materialSample.matteAlbedoRgb,
        .packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(materialSample.matteAlbedoRgb, 0.0f,
                                                               materialSample.opticalProperties.snowIceCover),
        .opticalProperties = materialSample.opticalProperties,
    };
    return resolveOpaquePassSolidCellForTranslucentWater(rawCell, originalElevationMeters, waterSample,
                                                         opaqueElevationMetersOut);
}

} // namespace derivean::render::world
