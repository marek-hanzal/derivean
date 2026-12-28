#pragma once

#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/CompositeSubmergedSurfaceFlowOverlay.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"

#include <algorithm>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Clamps dynamic Water flow depth on statically dry terrain to the geometric water column above the 0.25 m bed so a
// coarse 2.0 m SWE wet cell protruding onto dry beach sand never fabricates water below ground.
[[nodiscard]] inline double clampDynamicWaterDepthOverDryBedMeters(SurfaceFlowFluidKind fluidKind,
                                                                   const OceanAndSeaIceSurfaceDecomposition& ocean,
                                                                   double rawDynamicWaterDepthMeters,
                                                                   double solidBedElevationMeters,
                                                                   double pureLiquidWaterElevationMeters) noexcept {
    if (fluidKind != SurfaceFlowFluidKind::Water || ocean.hasWater || !(rawDynamicWaterDepthMeters > 0.0)) {
        return rawDynamicWaterDepthMeters;
    }
    return std::min(rawDynamicWaterDepthMeters,
                    std::max(0.0, pureLiquidWaterElevationMeters - solidBedElevationMeters));
}

// Resolves the reference liquid waterline for dry above-waterline cells: keeps dry upland rock strictly dry when no
// nearby water surface exists, and anchors dynamic run-up fronts to the active pure liquid water elevation.
[[nodiscard]] inline double resolveDryAboveWaterlineReferenceElevationMeters(
    const OceanAndSeaIceSurfaceDecomposition& ocean, double solidBedElevationMeters,
    double pureLiquidWaterElevationMeters, bool isDryCoastalWaterCell) noexcept {
    if (!isDryCoastalWaterCell) {
        return pureLiquidWaterElevationMeters;
    }
    return ocean.hasNearbyWaterSurface ? ocean.waterSurfaceReferenceElevationMeters : (solidBedElevationMeters + 1.0);
}

// Evaluates capillary swash wetness on a statically dry cell whose clamped dynamic water depth is <= 1e-4 m,
// clamping negative hairline heights on genuine run-up fronts to 0.0 m so wetness stays C^0 continuous across depth = 0
// while dry upland rock without nearby water remains strictly at 0.0.
[[nodiscard]] inline float evaluateDryAboveWaterlineCapillarySwashWetness(
    const OceanAndSeaIceSurfaceDecomposition& ocean, double solidBedElevationMeters,
    double pureLiquidWaterElevationMeters, bool isDryCoastalWaterCell, float flowTemperatureKelvin,
    double flowBlendWeight, double* referenceWaterElevationMetersOut = nullptr) noexcept {
    const double referenceWaterElevationMeters = resolveDryAboveWaterlineReferenceElevationMeters(
        ocean, solidBedElevationMeters, pureLiquidWaterElevationMeters, isDryCoastalWaterCell);
    if (referenceWaterElevationMetersOut != nullptr) {
        *referenceWaterElevationMetersOut = referenceWaterElevationMeters;
    }
    const double rawHeightAboveWaterlineMeters = solidBedElevationMeters - referenceWaterElevationMeters;
    const double heightAboveWaterlineMeters =
        isDryCoastalWaterCell ? rawHeightAboveWaterlineMeters : std::max(0.0, rawHeightAboveWaterlineMeters);
    return computeDryCoastalCapillarySwashWetness(heightAboveWaterlineMeters, flowTemperatureKelvin, flowBlendWeight);
}

inline void applyDryAboveWaterlineCapillarySwashToSurface(const OceanAndSeaIceSurfaceDecomposition& ocean,
                                                          double solidBedElevationMeters,
                                                          double pureLiquidWaterElevationMeters,
                                                          bool isDryCoastalWaterCell, float flowTemperatureKelvin,
                                                          double flowBlendWeight, glm::vec3& matteAlbedoRgbInOut,
                                                          SurfaceOpticalProperties& opticalPropertiesInOut,
                                                          double* referenceWaterElevationMetersOut = nullptr) noexcept {
    const float dynamicSwashWetness = evaluateDryAboveWaterlineCapillarySwashWetness(
        ocean, solidBedElevationMeters, pureLiquidWaterElevationMeters, isDryCoastalWaterCell, flowTemperatureKelvin,
        flowBlendWeight, referenceWaterElevationMetersOut);
    if (dynamicSwashWetness > opticalPropertiesInOut.wetness + 1.0e-4f) {
        const bool hasDryBedAlbedo = glm::dot(ocean.dryBedAlbedoRgb, ocean.dryBedAlbedoRgb) > 1.0e-12f;
        matteAlbedoRgbInOut = evaluateLeknerDorfWetRockAlbedoRgb(
            hasDryBedAlbedo ? ocean.dryBedAlbedoRgb : matteAlbedoRgbInOut, static_cast<double>(dynamicSwashWetness));
        applyCoastalSwashSurfaceOpticalProperties(opticalPropertiesInOut, static_cast<double>(dynamicSwashWetness));
    }
}

// Single-owner local surface-flow compositor shared across SurfaceRelief (explorer/Jolt/HUD) and uncached/seam chunk
// baking (EvaluateChunkMagmaCrust): enforces shoreline SWE clamping, C^0 swash wetting, seabed wetness parity, optical
// channels, ocean decomposition updates, and impact-crater overlay blending.
[[nodiscard]] inline bool applyLocalSurfaceFlowOverlayToSurfaceSample(
    const LocalSurfaceFlowSnapshot& localFlow, glm::dvec3 surfaceDirectionUnit, double filterWidthMeters,
    bool photometricAreaAverageOnly, SurfaceMaterialSample& sampleInOut, double& elevationMetersInOut,
    float* moltenPlateWeightOut = nullptr, float* moltenBulkTemperatureKelvinOut = nullptr) noexcept {
    if (moltenPlateWeightOut != nullptr) {
        *moltenPlateWeightOut = 0.0f;
    }
    if (moltenBulkTemperatureKelvinOut != nullptr) {
        *moltenBulkTemperatureKelvinOut = 0.0f;
    }
    if (localFlow.fluidKind != SurfaceFlowFluidKind::Water && sampleInOut.oceanSurfaceDecomposition.hasWater) {
        return applyNonWaterFlowOverlayOverSubmergedSurface(
            localFlow, surfaceDirectionUnit, filterWidthMeters, photometricAreaAverageOnly, sampleInOut,
            elevationMetersInOut, moltenPlateWeightOut, moltenBulkTemperatureKelvinOut);
    }
    double blendedElevation = elevationMetersInOut;
    double flowBlendWeight = 0.0;
    double patchOverlayBlendWeight = 0.0;
    double dynamicWaterDepthMeters = 0.0;
    double appliedFreeboardMeters = 0.0;
    double appliedDraftMeters = 0.0;
    float blendedTemperature = sampleInOut.surfaceTemperatureKelvin;
    float blendedMagmaLiquidMassFraction = 0.0f;
    bool hasAuthoritativeMagmaLiquidFraction = false;
    float breakingFoamFraction = 0.0f;
    float effectiveSeaIceBlend = 0.0f;
    glm::vec3 blendedAlbedo = sampleInOut.matteAlbedoRgb;
    glm::vec3 flowPatchAlbedo{0.0f};
    if (!sampleLocalSurfaceFlowOverlayWithSeaIce(
            localFlow, sampleInOut.oceanSurfaceDecomposition, surfaceDirectionUnit, elevationMetersInOut,
            sampleInOut.surfaceTemperatureKelvin, sampleInOut.matteAlbedoRgb, blendedElevation, blendedTemperature,
            blendedAlbedo, filterWidthMeters, photometricAreaAverageOnly, &flowBlendWeight, &flowPatchAlbedo,
            &breakingFoamFraction, &effectiveSeaIceBlend, &dynamicWaterDepthMeters, &appliedFreeboardMeters,
            &appliedDraftMeters, moltenPlateWeightOut, moltenBulkTemperatureKelvinOut, &blendedMagmaLiquidMassFraction,
            &hasAuthoritativeMagmaLiquidFraction, &patchOverlayBlendWeight)) {
        return false;
    }

    auto& ocean = sampleInOut.oceanSurfaceDecomposition;
    auto& opticalProperties = sampleInOut.opticalProperties;
    const bool isWaterFlow = localFlow.fluidKind == SurfaceFlowFluidKind::Water;
    const double pureLiquidWaterElevationMeters = blendedElevation - appliedFreeboardMeters;
    const double rawDynamicWaterDepthMeters = dynamicWaterDepthMeters;
    dynamicWaterDepthMeters = clampDynamicWaterDepthOverDryBedMeters(
        localFlow.fluidKind, ocean, rawDynamicWaterDepthMeters, elevationMetersInOut, pureLiquidWaterElevationMeters);
    if (isWaterFlow && !ocean.hasWater && !(dynamicWaterDepthMeters > 1.0e-4)) {
        const bool isDryCoastalWaterCell = !(rawDynamicWaterDepthMeters > 0.0);
        double referenceWaterElevationMeters = pureLiquidWaterElevationMeters;
        applyDryAboveWaterlineCapillarySwashToSurface(
            ocean, elevationMetersInOut, pureLiquidWaterElevationMeters, isDryCoastalWaterCell, blendedTemperature,
            flowBlendWeight, sampleInOut.matteAlbedoRgb, opticalProperties, &referenceWaterElevationMeters);
        opticalProperties = sanitizeSurfaceOpticalProperties(opticalProperties, sampleInOut.surfaceTemperatureKelvin);
        updateSurfaceSampleOceanStateFromFlowOverlay(localFlow.fluidKind, 0.0, 0.0f, 0.0f, sampleInOut,
                                                     referenceWaterElevationMeters, 0.0, 0.0, true);
        return true;
    }

    if (isWaterFlow && !ocean.hasWater && dynamicWaterDepthMeters > 1.0e-4) {
        ocean.solidBedElevationMeters = elevationMetersInOut;
        if (glm::dot(ocean.dryBedAlbedoRgb, ocean.dryBedAlbedoRgb) <= 1.0e-12f) {
            ocean.dryBedAlbedoRgb = sampleInOut.matteAlbedoRgb;
        }
        ocean.seabedWetnessFraction =
            computeSubmergedWaterFlowWetnessFraction(opticalProperties.wetness, dynamicWaterDepthMeters,
                                                     blendedTemperature, flowBlendWeight, effectiveSeaIceBlend);
    }
    if (!isWaterFlow) {
        finalizeEmergentNonWaterFlowSurfaceSample(blendedElevation, blendedTemperature, blendedAlbedo, flowPatchAlbedo,
                                                  flowBlendWeight, patchOverlayBlendWeight,
                                                  blendedMagmaLiquidMassFraction, hasAuthoritativeMagmaLiquidFraction,
                                                  sampleInOut, elevationMetersInOut);
        return true;
    }
    elevationMetersInOut = blendedElevation;
    sampleInOut.column = makeSurfaceVoxelColumn(elevationMetersInOut);
    sampleInOut.surfaceTemperatureKelvin = blendedTemperature;
    sampleInOut.matteAlbedoRgb = blendedAlbedo;
    opticalProperties = applyWaterFlowOverlaySurfaceOpticalProperties(
        opticalProperties, static_cast<float>(flowBlendWeight), dynamicWaterDepthMeters, effectiveSeaIceBlend,
        blendedTemperature);
    if (dynamicWaterDepthMeters > 0.0) {
        sampleInOut.layerStack.soilCoverFraction = 0.0f;
        sampleInOut.layerStack.vegetationCoverFraction = 0.0f;
        sampleInOut.layerStack.soilRegime = surfaceSoilRegimeNone;
        sampleInOut.layerStack.vegetationRegime = surfaceVegetationRegimeNone;
        sampleInOut.layerStack.snowBlanketFraction = opticalProperties.snowIceCover;
        sampleInOut.layerStack.glacialBlueIceFraction = 0.0f;
    }
    updateSurfaceSampleOceanStateFromFlowOverlay(localFlow.fluidKind, dynamicWaterDepthMeters, effectiveSeaIceBlend,
                                                 breakingFoamFraction, sampleInOut, pureLiquidWaterElevationMeters,
                                                 appliedFreeboardMeters, appliedDraftMeters, true);
    if (sampleInOut.impactCraterOptical.active) {
        sampleInOut.impactCraterOptical.overlayBlendWeight =
            std::clamp(static_cast<float>(flowBlendWeight), 0.0f, 1.0f);
        sampleInOut.impactCraterOptical.overlayAlbedoRgb = flowPatchAlbedo;
    }
    return true;
}

// Evaluates live surface-flow datum override (elevation + skin temperature) for authoritative position probes.
inline void applyLocalSurfaceFlowToAuthoritativeDatum(const LocalSurfaceFlowSnapshot& localFlow,
                                                      glm::dvec3 surfaceDirectionUnit,
                                                      const OceanAndSeaIceSurfaceDecomposition& oceanDecomposition,
                                                      double& elevationMetersInOut,
                                                      double& skinTemperatureKelvinInOut) noexcept {
    SurfaceMaterialSample liveSample{
        .column = makeSurfaceVoxelColumn(elevationMetersInOut),
        .surfaceTemperatureKelvin = static_cast<float>(skinTemperatureKelvinInOut),
        .matteAlbedoRgb = defaultMatteSurfaceAlbedoRgb,
        .oceanSurfaceDecomposition = oceanDecomposition,
    };
    liveSample.surfaceTemperatureKelvin =
        evaluateAmbientQuiescentSkinTemperatureKelvin(localFlow, liveSample.surfaceTemperatureKelvin);
    const bool hadWaterBeforeFlow = liveSample.oceanSurfaceDecomposition.hasWater;
    const double preFlowSolidBedMeters = liveSample.oceanSurfaceDecomposition.solidBedElevationMeters;
    if (!localFlow.ambientOnly && applyLocalSurfaceFlowOverlayToSurfaceSample(
                                      localFlow, surfaceDirectionUnit, 0.25, false, liveSample, elevationMetersInOut)) {
        if (localFlow.fluidKind == SurfaceFlowFluidKind::Water && hadWaterBeforeFlow &&
            !liveSample.oceanSurfaceDecomposition.hasWater && std::isfinite(preFlowSolidBedMeters)) {
            elevationMetersInOut = preFlowSolidBedMeters;
        }
    }
    if (std::isfinite(liveSample.surfaceTemperatureKelvin) && liveSample.surfaceTemperatureKelvin > 0.0f) {
        skinTemperatureKelvinInOut = static_cast<double>(liveSample.surfaceTemperatureKelvin);
    }
}

} // namespace derivean::engine::surfaceExplorer
