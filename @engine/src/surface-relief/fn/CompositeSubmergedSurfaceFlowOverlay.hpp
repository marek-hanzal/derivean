#pragma once

#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateSolidifiedBasaltCrust.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

inline void finalizeEmergentNonWaterFlowSurfaceSample(double blendedElevationMeters, float blendedTemperatureKelvin,
                                                      glm::vec3 blendedAlbedoRgb, glm::vec3 flowPatchAlbedoRgb,
                                                      double flowBlendWeight, double patchOverlayBlendWeight,
                                                      float blendedLiquidMassFraction,
                                                      bool hasAuthoritativeLiquidFraction,
                                                      SurfaceMaterialSample& sampleInOut,
                                                      double& elevationMetersInOut) noexcept {
    elevationMetersInOut = blendedElevationMeters;
    sampleInOut.column = makeSurfaceVoxelColumn(elevationMetersInOut);
    sampleInOut.surfaceTemperatureKelvin = blendedTemperatureKelvin;
    sampleInOut.matteAlbedoRgb = blendedAlbedoRgb;
    if (hasAuthoritativeLiquidFraction) {
        const double baseLiquidFraction =
            std::isfinite(sampleInOut.liquidMassFraction)
                ? std::clamp(static_cast<double>(sampleInOut.liquidMassFraction), 0.0, 1.0)
                : 0.0;
        const double clampedPatchWeight = std::clamp(patchOverlayBlendWeight, 0.0, 1.0);
        const double mergedLiquidFraction =
            baseLiquidFraction +
            clampedPatchWeight * (static_cast<double>(blendedLiquidMassFraction) - baseLiquidFraction);
        sampleInOut.liquidMassFraction = static_cast<float>(std::clamp(mergedLiquidFraction, 0.0, 1.0));
    }
    sampleInOut.opticalProperties = applyVolcanicOverlaySurfaceOpticalProperties(
        sampleInOut.opticalProperties, static_cast<float>(flowBlendWeight), blendedTemperatureKelvin);
    sampleInOut.opticalProperties.snowIceCover = 0.0f;
    sampleInOut.opticalProperties.wetness = 0.0f;
    sampleInOut.opticalProperties =
        sanitizeSurfaceOpticalProperties(sampleInOut.opticalProperties, blendedTemperatureKelvin);
    sampleInOut.layerStack = applyVolcanicOverlayToSurfaceMaterialLayerStack(
        sampleInOut.layerStack, flowPatchAlbedoRgb, static_cast<float>(flowBlendWeight), blendedTemperatureKelvin);
    sampleInOut.layerStack.snowBlanketFraction = 0.0f;
    sampleInOut.layerStack.glacialBlueIceFraction = 0.0f;
    clearSurfaceSampleOceanWaterState(sampleInOut);
    if (sampleInOut.impactCraterOptical.active) {
        sampleInOut.impactCraterOptical.overlayBlendWeight =
            std::clamp(static_cast<float>(flowBlendWeight), 0.0f, 1.0f);
        sampleInOut.impactCraterOptical.overlayAlbedoRgb = flowPatchAlbedoRgb;
    }
}

// Applies a non-water local surface flow over a submerged surface sample:
// 1. Gates strictly on shoreline-occupancy-filtered flow thickness so untouched liquid surfaces and floating ice
//    inside the 128 m patch radius stay bit-identical.
// 2. Blends solid bed elevation from the quantized submerged bed using radial * shorelineOccupancyBlend so emergent
//    fronts never expose cold water-colored dry shelves and submerged outer-ring tails (98..128 m) retain liquid
//    surface coverage across 2.5D, Pass-2 translucent water, 3D volumetric bricks, Jolt collision, and clipmaps.
[[nodiscard]] inline bool applyNonWaterFlowOverlayOverSubmergedSurface(
    const LocalSurfaceFlowSnapshot& localFlow, glm::dvec3 surfaceDirectionUnit, double filterWidthMeters,
    bool photometricAreaAverageOnly, SurfaceMaterialSample& sampleInOut, double& elevationMetersInOut,
    float* moltenPlateWeightOut = nullptr, float* moltenBulkTemperatureKelvinOut = nullptr) noexcept {
    if (!(sampleLocalSurfaceFlowNonWaterThicknessMeters(localFlow, surfaceDirectionUnit) >
          localSurfaceFlowMagmaPresenceThresholdMeters)) {
        return false;
    }

    const auto& previousOcean = sampleInOut.oceanSurfaceDecomposition;
    const double preservedWaterReferenceMeters = previousOcean.waterSurfaceReferenceElevationMeters;
    const double preservedLiquidWaveDisplacementMeters =
        std::isfinite(previousOcean.liquidWaveDisplacementMeters) ? previousOcean.liquidWaveDisplacementMeters : 0.0;
    const double liquidWaterElevationMeters = preservedWaterReferenceMeters + preservedLiquidWaveDisplacementMeters;
    const double preOverlayTrueBedMeters =
        (std::isfinite(previousOcean.solidBedElevationMeters) &&
         previousOcean.solidBedElevationMeters < liquidWaterElevationMeters)
            ? previousOcean.solidBedElevationMeters
            : (liquidWaterElevationMeters - std::max(0.0, previousOcean.effectiveWaterDepthMeters));
    const double clampedOuterSolidBedMeters = clampQuantizedSubmergedBedElevationMeters(
        preOverlayTrueBedMeters, preservedWaterReferenceMeters, liquidWaterElevationMeters);
    const bool hasDryBedAlbedo = glm::dot(previousOcean.dryBedAlbedoRgb, previousOcean.dryBedAlbedoRgb) > 1.0e-12f;
    const glm::vec3 preOverlayDryBedAlbedoRgb =
        hasDryBedAlbedo ? previousOcean.dryBedAlbedoRgb : sampleInOut.matteAlbedoRgb;
    const float preOverlaySurfaceTemperatureKelvin = sampleInOut.surfaceTemperatureKelvin;
    const float previousSeabedWetnessFraction = previousOcean.seabedWetnessFraction;
    const float preservedSeaIceConcentrationFraction = previousOcean.seaIceConcentrationFraction;

    double blendedSolidBedMeters = clampedOuterSolidBedMeters;
    double flowBlendWeight = 0.0;
    double patchOverlayBlendWeight = 0.0;
    float blendedTemperatureKelvin = preOverlaySurfaceTemperatureKelvin;
    float blendedLiquidMassFraction = 0.0f;
    bool hasAuthoritativeLiquidFraction = false;
    glm::vec3 blendedAlbedoRgb = preOverlayDryBedAlbedoRgb;
    glm::vec3 flowPatchAlbedoRgb{0.0f};
    if (!sampleLocalSurfaceFlowOverlay(
            localFlow, surfaceDirectionUnit, clampedOuterSolidBedMeters, preOverlaySurfaceTemperatureKelvin,
            preOverlayDryBedAlbedoRgb, blendedSolidBedMeters, blendedTemperatureKelvin, blendedAlbedoRgb,
            filterWidthMeters, photometricAreaAverageOnly, &flowBlendWeight, &flowPatchAlbedoRgb, nullptr, nullptr,
            nullptr, nullptr, nullptr, moltenPlateWeightOut, moltenBulkTemperatureKelvinOut, &blendedLiquidMassFraction,
            &hasAuthoritativeLiquidFraction, &patchOverlayBlendWeight, true)) {
        return false;
    }

    if (std::isfinite(liquidWaterElevationMeters) && blendedSolidBedMeters < liquidWaterElevationMeters) {
        if (moltenPlateWeightOut != nullptr) {
            *moltenPlateWeightOut = 0.0f;
        }
        if (moltenBulkTemperatureKelvinOut != nullptr) {
            *moltenBulkTemperatureKelvinOut = 0.0f;
        }
        const double clampedPatchWeight = std::clamp(patchOverlayBlendWeight, 0.0, 1.0);
        const double blendedTrueBedMeters =
            blendedSolidBedMeters + (1.0 - clampedPatchWeight) * (preOverlayTrueBedMeters - clampedOuterSolidBedMeters);
        auto& ocean = sampleInOut.oceanSurfaceDecomposition;
        ocean.hasWater = true;
        ocean.hasNearbyWaterSurface = true;
        ocean.solidBedElevationMeters = blendedSolidBedMeters;
        ocean.waterSurfaceReferenceElevationMeters = preservedWaterReferenceMeters;
        ocean.liquidWaveDisplacementMeters = preservedLiquidWaveDisplacementMeters;
        ocean.effectiveWaterDepthMeters = std::max(0.0, liquidWaterElevationMeters - blendedTrueBedMeters);
        ocean.planetaryWaterDepthMeters = std::max(0.0, preservedWaterReferenceMeters - blendedTrueBedMeters);
        ocean.seaIceFreeboardDeltaMeters = 0.0;
        ocean.seaIceDraftMeters = 0.0;
        ocean.seaIceBlendWeight = 0.0f;
        ocean.seaIceConcentrationFraction = preservedSeaIceConcentrationFraction;
        ocean.seaIceThicknessMeters = 0.0f;
        ocean.marginalIcePenetrationMeters = 0.0f;
        ocean.effectiveFloeDiameterMeters = 0.0f;
        ocean.seaIceSurfaceAlbedoRgb = glm::vec3{0.0f};
        ocean.dryBedAlbedoRgb = blendedAlbedoRgb;
        const float depthWetnessFraction =
            static_cast<float>(smoothSurfaceRamp(ocean.effectiveWaterDepthMeters, 0.0, 0.05));
        ocean.seabedWetnessFraction =
            std::clamp(std::max(previousSeabedWetnessFraction, depthWetnessFraction), 0.0f, 1.0f);

        elevationMetersInOut = liquidWaterElevationMeters;
        sampleInOut.column = makeSurfaceVoxelColumn(elevationMetersInOut);
        sampleInOut.surfaceTemperatureKelvin = preOverlaySurfaceTemperatureKelvin;
        sampleInOut.matteAlbedoRgb = evaluatePopeFryWaterAlbedoRgb(
            ocean.dryBedAlbedoRgb, ocean.effectiveWaterDepthMeters, static_cast<double>(ocean.seabedWetnessFraction));
        sampleInOut.opticalProperties = applyVolcanicOverlaySurfaceOpticalProperties(
            sampleInOut.opticalProperties, static_cast<float>(flowBlendWeight), preOverlaySurfaceTemperatureKelvin);
        applyCoastalSwashSurfaceOpticalProperties(sampleInOut.opticalProperties,
                                                  static_cast<double>(ocean.seabedWetnessFraction));
        sampleInOut.opticalProperties.snowIceCover = 0.0f;
        sampleInOut.opticalProperties =
            sanitizeSurfaceOpticalProperties(sampleInOut.opticalProperties, preOverlaySurfaceTemperatureKelvin);
        sampleInOut.layerStack = applyVolcanicOverlayToSurfaceMaterialLayerStack(
            sampleInOut.layerStack, blendedAlbedoRgb, static_cast<float>(flowBlendWeight),
            preOverlaySurfaceTemperatureKelvin);
        sampleInOut.layerStack.snowBlanketFraction = 0.0f;
        sampleInOut.layerStack.glacialBlueIceFraction = 0.0f;
        return true;
    }

    finalizeEmergentNonWaterFlowSurfaceSample(blendedSolidBedMeters, blendedTemperatureKelvin, blendedAlbedoRgb,
                                              flowPatchAlbedoRgb, flowBlendWeight, patchOverlayBlendWeight,
                                              blendedLiquidMassFraction, hasAuthoritativeLiquidFraction, sampleInOut,
                                              elevationMetersInOut);
    return true;
}

} // namespace derivean::engine::surfaceExplorer
