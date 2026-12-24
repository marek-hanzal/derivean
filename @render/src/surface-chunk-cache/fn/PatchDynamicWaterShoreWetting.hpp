#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCellInternal.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

namespace derivean::render::world {

struct EvaluatedDynamicIceFreeWaterSample {
    TranslucentWaterSample waterSample{};
    double pureLiquidWaterElevationMeters = 0.0;
    double effectiveBlendWeight = 0.0;
    float flowTemperatureKelvin = 0.0f;
    bool isDryCoastalWaterCell = false;
};

// Fast Pass-2-only translucent water evaluator for ice-free Water dynamic chunks whose Pass 1 solid seabed is cached.
[[nodiscard]] inline EvaluatedDynamicIceFreeWaterSample evaluateDynamicIceFreeWaterSampleOnly(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& flowTemplate,
    bool evaluateOpenWaterWaves, bool evaluateBreakingFoam,
    glm::vec4 patchToChartVelocityBasis = {1.0f, 0.0f, 0.0f, 1.0f}) noexcept {
    const auto makeOuterSample = [&]() noexcept {
        return EvaluatedDynamicIceFreeWaterSample{
            .waterSample =
                detail::makeOuterDynamicWaterSample(localFlow, flowTemplate, flowTemplate.baseTemperatureKelvin),
            .pureLiquidWaterElevationMeters = flowTemplate.baseElevationMeters,
            .flowTemperatureKelvin = flowTemplate.baseTemperatureKelvin,
        };
    };
    if (flowTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        return makeOuterSample();
    }
    double patchElevation = 0.0;
    const auto blended = detail::sampleFlowTemplateAttributes(localFlow, flowTemplate, patchElevation);
    const double effectiveBlend = engine::surfaceExplorer::resolveLocalFlowOverlayBlendWeight(
        localFlow, blended, static_cast<double>(flowTemplate.blendWeight));
    if (!(effectiveBlend > 0.0)) {
        return makeOuterSample();
    }
    const bool isDryCoastalWaterCell =
        !(blended.mobileDepthMeters > 0.0f) && !flowTemplate.oceanSurfaceDecomposition.hasWater;
    const float blendFloat = static_cast<float>(effectiveBlend);
    double finalElevation = isDryCoastalWaterCell ? flowTemplate.baseElevationMeters : patchElevation;
    float finalTemperature = blended.temperatureKelvin;
    if (blendFloat < 1.0f) {
        const double outerBaseElevation = detail::resolveDynamicFlowOuterBaseElevationMeters(
            localFlow, flowTemplate, false, blended.mobileDepthMeters > 0.0f);
        if (!isDryCoastalWaterCell) {
            finalElevation = outerBaseElevation + effectiveBlend * (patchElevation - outerBaseElevation);
        }
        finalTemperature = flowTemplate.baseTemperatureKelvin +
                           blendFloat * (blended.temperatureKelvin - flowTemplate.baseTemperatureKelvin);
    }
    float breakingFoamFraction = 0.0f;
    if (localFlow.carriesObstacleAwareWaves) {
        if (evaluateBreakingFoam) {
            breakingFoamFraction = std::clamp(blendFloat * blended.shallowWaterBreakingFoamFraction, 0.0f, 1.0f);
        }
    } else if (evaluateOpenWaterWaves) {
        engine::surfaceExplorer::applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
            localFlow, flowTemplate.oceanSurfaceDecomposition, flowTemplate.surfaceDirectionUnit, effectiveBlend, false,
            finalElevation, nullptr, nullptr, evaluateBreakingFoam ? &breakingFoamFraction : nullptr, nullptr, nullptr,
            nullptr, &blended.waveExposureFraction, &blended.shallowWaterBreakingFoamFraction);
    }
    const float effectiveWaveExposure = detail::resolveBlendedDynamicWaveExposureFraction(
        effectiveBlend, blended.waveExposureFraction,
        flowTemplate.oceanSurfaceDecomposition.oceanSignificantWaveHeightMeters);
    float velocityEastChart = 0.0f;
    float velocitySouthChart = 0.0f;
    detail::rotatePatchVelocityToChartMetersPerSecond(
        blended.surfaceVelocityEastMetersPerSecond, blended.surfaceVelocitySouthMetersPerSecond,
        patchToChartVelocityBasis, blendFloat, velocityEastChart, velocitySouthChart);
    return EvaluatedDynamicIceFreeWaterSample{
        .waterSample = detail::makeBlendedDynamicWaterSample(
            localFlow, flowTemplate, effectiveBlend, blended.mobileDepthMeters, finalElevation, finalTemperature, 0.0,
            0.0, 0.0f, breakingFoamFraction, effectiveWaveExposure, velocityEastChart, velocitySouthChart),
        .pureLiquidWaterElevationMeters = finalElevation,
        .effectiveBlendWeight = effectiveBlend,
        .flowTemperatureKelvin = finalTemperature,
        .isDryCoastalWaterCell = isDryCoastalWaterCell,
    };
}

// Evaluates Pass 1 solid roof temperature/optical and albedo words for a statically-dry shoreline sample that is
// dynamically flooded or capillary-swashed by live water flow, without touching static geometry, walls, or skirts.
[[nodiscard]] inline bool evaluateDynamicShoreWettedOpaqueCell(const DynamicFlowCellTemplate& flowTemplate,
                                                               const SampledSurfaceCell& staticOpaqueCell,
                                                               const EvaluatedDynamicIceFreeWaterSample& evaluatedWater,
                                                               SampledSurfaceCell& wettedCellOut) noexcept {
    if (flowTemplate.oceanSurfaceDecomposition.hasWater) {
        return false;
    }
    if (evaluatedWater.waterSample.hasWater) {
        SampledSurfaceCell submergedBaseCell = staticOpaqueCell;
        submergedBaseCell.surfaceTemperatureKelvin = evaluatedWater.flowTemperatureKelvin;
        submergedBaseCell.opticalProperties = engine::surfaceExplorer::applyWaterFlowOverlaySurfaceOpticalProperties(
            flowTemplate.baseOpticalProperties, static_cast<float>(evaluatedWater.effectiveBlendWeight),
            evaluatedWater.waterSample.waterDepthMeters, 0.0f, evaluatedWater.flowTemperatureKelvin);
        wettedCellOut = resolveOpaquePassSolidCellForTranslucentWater(
            submergedBaseCell, flowTemplate.baseElevationMeters, evaluatedWater.waterSample);
        return true;
    }
    if (!(evaluatedWater.effectiveBlendWeight > 0.0)) {
        return false;
    }
    const double referenceWaterElevationMeters =
        engine::surfaceExplorer::resolveDryAboveWaterlineReferenceElevationMeters(
            flowTemplate.oceanSurfaceDecomposition, flowTemplate.baseElevationMeters,
            evaluatedWater.pureLiquidWaterElevationMeters, evaluatedWater.isDryCoastalWaterCell);
    const double rawHeightAboveWaterlineMeters = flowTemplate.baseElevationMeters - referenceWaterElevationMeters;
    const double heightAboveWaterlineMeters = evaluatedWater.isDryCoastalWaterCell
                                                  ? rawHeightAboveWaterlineMeters
                                                  : std::max(0.0, rawHeightAboveWaterlineMeters);
    if (!(heightAboveWaterlineMeters >= 0.0 && heightAboveWaterlineMeters < 0.35)) {
        return false;
    }
    PackedAlbedoCache albedoCache{};
    wettedCellOut = detail::makeDryAboveWaterlineBeachCell(
        flowTemplate, flowTemplate.baseElevationMeters, evaluatedWater.pureLiquidWaterElevationMeters,
        evaluatedWater.isDryCoastalWaterCell, evaluatedWater.flowTemperatureKelvin, evaluatedWater.effectiveBlendWeight,
        albedoCache);
    return wettedCellOut.packedMatteAlbedo != staticOpaqueCell.packedMatteAlbedo ||
           packSampledCellTemperatureWord(wettedCellOut) != packSampledCellTemperatureWord(staticOpaqueCell);
}

} // namespace derivean::render::world
