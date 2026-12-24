#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"

#include "surface-chunk-cache/fn/SampleDynamicFlowCellInternal.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;

} // namespace

float evaluateDynamicFlowCornerElevationMeters(const LocalSurfaceFlowSnapshot& localFlow,
                                               const DynamicFlowCellTemplate& cornerTemplate,
                                               TranslucentWaterSample* waterSampleOut, bool evaluateBreakingFoam,
                                               glm::vec4 patchToChartVelocityBasis) noexcept {
    if (cornerTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        double outerElevation = cornerTemplate.baseElevationMeters;
        float outerTemperature = cornerTemplate.baseTemperatureKelvin;
        glm::vec3 outerAlbedo = cornerTemplate.baseMatteAlbedoRgb;
        const double outerBulkTemperatureKelvin =
            detail::resolveTemplateOuterBulkTemperatureKelvin(cornerTemplate, outerTemperature);
        if (!applyMagmaOceanCrustToFlowOverlay(localFlow, cornerTemplate.surfaceDirectionUnit, 0.25,
                                               outerBulkTemperatureKelvin, 1.0, 1.0, outerElevation, outerTemperature,
                                               outerAlbedo, true) &&
            localFlow.useUniformAmbientShaderCooling) {
            outerTemperature =
                evaluateAmbientQuiescentSkinTemperatureKelvin(localFlow, cornerTemplate.baseTemperatureKelvin);
        }
        if (waterSampleOut != nullptr) {
            *waterSampleOut = detail::makeOuterDynamicWaterSample(localFlow, cornerTemplate, outerTemperature);
        }
        return static_cast<float>(outerElevation);
    }

    double patchElevation = 0.0;
    const BlendedShorelineOverlayAttributes blended =
        detail::sampleFlowTemplateAttributes(localFlow, cornerTemplate, patchElevation);
    const bool isMagmaPatch = localFlow.fluidKind == SurfaceFlowFluidKind::Magma;
    if (isMagmaPatch) {
        float unusedTemperature = blended.temperatureKelvin;
        glm::vec3 unusedAlbedo = blended.matteAlbedoRgb;
        static_cast<void>(applyMagmaOceanCrustToFlowOverlay(
            localFlow, cornerTemplate.surfaceDirectionUnit, 0.25, static_cast<double>(blended.bulkTemperatureKelvin),
            static_cast<double>(blended.mobileDepthMeters), static_cast<double>(blended.liquidMassFraction),
            patchElevation, unusedTemperature, unusedAlbedo, false));
    }

    const double blendDouble =
        resolveLocalFlowOverlayBlendWeight(localFlow, blended, static_cast<double>(cornerTemplate.blendWeight));
    if (!(blendDouble > 0.0)) {
        if (waterSampleOut != nullptr) {
            *waterSampleOut =
                detail::makeOuterDynamicWaterSample(localFlow, cornerTemplate, cornerTemplate.baseTemperatureKelvin);
        }
        return static_cast<float>(cornerTemplate.baseElevationMeters);
    }
    const bool hasFloatingSeaIce = localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
                                   hasFloatingSeaIceDecomposition(cornerTemplate.oceanSurfaceDecomposition);
    const bool isDryCoastalWaterCorner = localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
                                         !(blended.mobileDepthMeters > 0.0f) &&
                                         !cornerTemplate.oceanSurfaceDecomposition.hasWater;
    double outerBaseElevation = detail::resolveDynamicFlowOuterBaseElevationMeters(
        localFlow, cornerTemplate, hasFloatingSeaIce, blended.mobileDepthMeters > 0.0f);
    float outerBaseTemperature = cornerTemplate.baseTemperatureKelvin;
    if (blendDouble < 1.0) {
        glm::vec3 outerAlbedo = cornerTemplate.baseMatteAlbedoRgb;
        const double outerBulkTemperatureKelvin =
            detail::resolveTemplateOuterBulkTemperatureKelvin(cornerTemplate, outerBaseTemperature);
        if ((!isMagmaPatch || !applyMagmaOceanCrustToFlowOverlay(
                                  localFlow, cornerTemplate.surfaceDirectionUnit, 0.25, outerBulkTemperatureKelvin, 1.0,
                                  1.0, outerBaseElevation, outerBaseTemperature, outerAlbedo, true)) &&
            localFlow.useUniformAmbientShaderCooling) {
            outerBaseTemperature =
                evaluateAmbientQuiescentSkinTemperatureKelvin(localFlow, cornerTemplate.baseTemperatureKelvin);
        }
    }
    double finalElevation = isDryCoastalWaterCorner
                                ? cornerTemplate.baseElevationMeters
                                : (outerBaseElevation + blendDouble * (patchElevation - outerBaseElevation));
    float breakingFoamFraction = 0.0f, effectiveSeaIceBlend = 0.0f;
    double appliedFreeboardMeters = 0.0, appliedDraftMeters = 0.0;
    applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
        localFlow, cornerTemplate.oceanSurfaceDecomposition, cornerTemplate.surfaceDirectionUnit, blendDouble,
        hasFloatingSeaIce, finalElevation, nullptr, nullptr,
        (waterSampleOut != nullptr && evaluateBreakingFoam) ? &breakingFoamFraction : nullptr,
        waterSampleOut != nullptr ? &effectiveSeaIceBlend : nullptr,
        waterSampleOut != nullptr ? &appliedFreeboardMeters : nullptr,
        waterSampleOut != nullptr ? &appliedDraftMeters : nullptr, &blended.waveExposureFraction,
        &blended.shallowWaterBreakingFoamFraction);
    const double pureLiquidWaterElevationMeters = finalElevation - appliedFreeboardMeters;
    const double solidBedElevationMeters = cornerTemplate.oceanSurfaceDecomposition.hasWater
                                               ? cornerTemplate.oceanSurfaceDecomposition.solidBedElevationMeters
                                               : cornerTemplate.baseElevationMeters;
    const double resolvedDynamicWaterDepthMeters = detail::resolveClampedDynamicWaterDepthMeters(
        localFlow, cornerTemplate.oceanSurfaceDecomposition, blendDouble, blended.mobileDepthMeters,
        solidBedElevationMeters, pureLiquidWaterElevationMeters);
    const bool isDryAboveWaterlineCorner = localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
                                           !cornerTemplate.oceanSurfaceDecomposition.hasWater &&
                                           !(resolvedDynamicWaterDepthMeters > 1.0e-4);
    if (localFlow.fluidKind == SurfaceFlowFluidKind::Water && !(resolvedDynamicWaterDepthMeters > 1.0e-4)) {
        breakingFoamFraction = 0.0f;
    }
    if (isDryAboveWaterlineCorner) {
        finalElevation = cornerTemplate.baseElevationMeters;
    }
    if (waterSampleOut != nullptr) {
        const float finalTemperature =
            isDryAboveWaterlineCorner ? cornerTemplate.baseTemperatureKelvin
                                      : (outerBaseTemperature + static_cast<float>(blendDouble) *
                                                                    (blended.temperatureKelvin - outerBaseTemperature));
        const float effectiveWaveExposure = detail::resolveBlendedDynamicWaveExposureFraction(
            blendDouble, blended.waveExposureFraction,
            cornerTemplate.oceanSurfaceDecomposition.oceanSignificantWaveHeightMeters);
        float velocityEastChart = 0.0f;
        float velocitySouthChart = 0.0f;
        detail::rotatePatchVelocityToChartMetersPerSecond(
            blended.surfaceVelocityEastMetersPerSecond, blended.surfaceVelocitySouthMetersPerSecond,
            patchToChartVelocityBasis, static_cast<float>(blendDouble), velocityEastChart, velocitySouthChart);
        *waterSampleOut = detail::makeBlendedDynamicWaterSample(
            localFlow, cornerTemplate, blendDouble, blended.mobileDepthMeters, pureLiquidWaterElevationMeters,
            finalTemperature, appliedFreeboardMeters, appliedDraftMeters, effectiveSeaIceBlend, breakingFoamFraction,
            effectiveWaveExposure, velocityEastChart, velocitySouthChart);
    }
    return static_cast<float>(finalElevation);
}

} // namespace derivean::render::world
