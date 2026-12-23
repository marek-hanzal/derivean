#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateDispersiveOceanWaveSurface.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"

#include <algorithm>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline bool hasFloatingSeaIceDecomposition(
    const OceanAndSeaIceSurfaceDecomposition& decomposition) noexcept {
    return decomposition.hasWater &&
           (decomposition.seaIceFreeboardDeltaMeters > 0.0 || decomposition.seaIceBlendWeight > 0.0f);
}

// Re-applies crisp 0.25 m polygonal floating sea-ice relief and albedo on top of a dynamic liquid-water elevation.
// Preserves exact rest parity (including pressure-ridge enhancement up to 1.45x) whenever dynamicWaterDepthMeters >=
// equilibriumWaterDepthMeters, and smoothly grounds both freeboard and ice albedo to 0 when water draws down to dry
// seabed.
inline void applyFloatingSeaIceOverlayOnDynamicWater(const OceanAndSeaIceSurfaceDecomposition& seaIce,
                                                     double& elevationMetersInOut, glm::vec3* albedoRgbInOut,
                                                     glm::vec3* patchAlbedoRgbInOut = nullptr,
                                                     float* effectiveSeaIceBlendOut = nullptr,
                                                     double* appliedFreeboardMetersOut = nullptr,
                                                     double* appliedDraftMetersOut = nullptr) noexcept {
    const double equilibriumWaterDepthMeters = std::max(0.0, seaIce.effectiveWaterDepthMeters);
    const double rawFreeboardMeters = std::max(0.0, seaIce.seaIceFreeboardDeltaMeters);
    const double dynamicWaterDepthMeters = std::max(0.0, elevationMetersInOut - seaIce.solidBedElevationMeters);
    constexpr double freeboardToDraftRatio = simulation::columnHydrosphere::archimedesSeaIceFreeboardRatio /
                                             simulation::columnHydrosphere::archimedesSeaIceDraftRatio;
    const double equilibriumFreeboardToDepthRatio = equilibriumWaterDepthMeters > 1.0e-9
                                                        ? (rawFreeboardMeters / equilibriumWaterDepthMeters)
                                                        : freeboardToDraftRatio;
    const double maximumFreeboardToDepthRatio = std::max(freeboardToDraftRatio, equilibriumFreeboardToDepthRatio);
    const double clampedFreeboardMeters =
        std::min(rawFreeboardMeters, maximumFreeboardToDepthRatio * dynamicWaterDepthMeters);
    const double groundingRetention = rawFreeboardMeters > 1.0e-9
                                          ? std::clamp(clampedFreeboardMeters / rawFreeboardMeters, 0.0, 1.0)
                                          : magmaCrustSmoothRamp(dynamicWaterDepthMeters, 0.05, 0.60);
    const float effectiveIceBlend =
        static_cast<float>(std::clamp(static_cast<double>(seaIce.seaIceBlendWeight) * groundingRetention, 0.0, 1.0));
    elevationMetersInOut += clampedFreeboardMeters;
    if (albedoRgbInOut != nullptr) {
        *albedoRgbInOut = glm::mix(*albedoRgbInOut, seaIce.seaIceSurfaceAlbedoRgb, effectiveIceBlend);
    }
    if (patchAlbedoRgbInOut != nullptr) {
        *patchAlbedoRgbInOut = glm::mix(*patchAlbedoRgbInOut, seaIce.seaIceSurfaceAlbedoRgb, effectiveIceBlend);
    }
    if (effectiveSeaIceBlendOut != nullptr) {
        *effectiveSeaIceBlendOut = effectiveIceBlend;
    }
    if (appliedFreeboardMetersOut != nullptr) {
        *appliedFreeboardMetersOut = clampedFreeboardMeters;
    }
    if (appliedDraftMetersOut != nullptr) {
        *appliedDraftMetersOut =
            std::min(std::max(0.0, seaIce.seaIceDraftMeters) * groundingRetention, dynamicWaterDepthMeters);
    }
}

// Evaluates and composites authoritative CPU wind-driven dispersive gravity waves (JONSWAP + Fenton & McKee + Airy
// shoaling + Stokes 2nd-order + McCowan/Miche breaking) onto dynamic liquid ocean water, smoothly tapered by the
// local flow patch blendWeight so the 192 m disk perimeter has an exact 0.000 m seam.
inline void applyDispersiveWindWavesOnDynamicWater(const LocalSurfaceFlowSnapshot& localFlow,
                                                   const OceanAndSeaIceSurfaceDecomposition& oceanState,
                                                   glm::dvec3 surfaceDirectionUnit, double flowBlendWeight,
                                                   double filterWidthMeters, double& elevationMetersInOut,
                                                   float* breakingFractionOut = nullptr) noexcept {
    if (breakingFractionOut != nullptr) {
        *breakingFractionOut = 0.0f;
    }
    if (localFlow.fluidKind != SurfaceFlowFluidKind::Water || !(flowBlendWeight > 1.0e-5) || !oceanState.hasWater ||
        !(oceanState.oceanSignificantWaveHeightMeters > 1.0e-4f) || !(oceanState.oceanPeakWavePeriodSeconds > 0.1f)) {
        return;
    }
    const double dynamicWaterDepthMeters = std::max(0.0, elevationMetersInOut - oceanState.solidBedElevationMeters);
    if (!(dynamicWaterDepthMeters > 0.05)) {
        return;
    }
    const simulation::columnHydrosphere::DispersiveOceanWaveSample waveSample =
        simulation::columnHydrosphere::evaluateDispersiveOceanWaveSurface(
            simulation::columnHydrosphere::DispersiveOceanWaveQuery{
                .surfaceDirectionUnit = {surfaceDirectionUnit.x, surfaceDirectionUnit.y, surfaceDirectionUnit.z},
                .planetRadiusMeters = localFlow.planetRadiusMeters,
                .surfaceGravityMetersPerSecondSquared =
                    static_cast<double>(oceanState.oceanSurfaceGravityMetersPerSecondSquared),
                .localWaterDepthMeters = dynamicWaterDepthMeters,
                .significantWaveHeightMeters = static_cast<double>(oceanState.oceanSignificantWaveHeightMeters),
                .peakWavePeriodSeconds = static_cast<double>(oceanState.oceanPeakWavePeriodSeconds),
                .dominantWaveDirectionUnit = {oceanState.oceanDominantWaveDirectionUnit.x,
                                              oceanState.oceanDominantWaveDirectionUnit.y,
                                              oceanState.oceanDominantWaveDirectionUnit.z},
                .elapsedSeconds = localFlow.sessionElapsedSeconds,
                .planetSeed = localFlow.worldCrustSeed,
                .filterWidthMeters = filterWidthMeters,
                .seaIceConcentrationFraction = static_cast<double>(oceanState.seaIceConcentrationFraction),
                .seaIceThicknessMeters = static_cast<double>(oceanState.seaIceThicknessMeters),
                .marginalIcePenetrationMeters = static_cast<double>(oceanState.marginalIcePenetrationMeters),
                .floatingFloeDiameterMeters = static_cast<double>(oceanState.effectiveFloeDiameterMeters),
            });
    elevationMetersInOut = std::max(oceanState.solidBedElevationMeters,
                                    elevationMetersInOut + flowBlendWeight * waveSample.elevationDeltaMeters);
    if (breakingFractionOut != nullptr) {
        *breakingFractionOut = static_cast<float>(std::clamp(flowBlendWeight * waveSample.breakingFraction, 0.0, 1.0));
    }
}

// Single-owner dynamic Water wave, Koepke (1984) breaking-crest whitecap foam, and Archimedes floating sea-ice
// compositor shared across SurfaceRelief, static chunks, dynamic voxel/heightfield chunks, and clipmaps so all five
// render and collision pipelines remain bit-consistent.
inline void applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
    const LocalSurfaceFlowSnapshot& localFlow, const OceanAndSeaIceSurfaceDecomposition& seaIce,
    glm::dvec3 surfaceDirection, double flowBlendWeight, bool hasFloatingSeaIce, double& elevationMetersInOut,
    glm::vec3* albedoRgbInOut, glm::vec3* patchAlbedoRgbInOut = nullptr, float* breakingFractionOut = nullptr,
    float* effectiveSeaIceBlendOut = nullptr, double* appliedFreeboardMetersOut = nullptr,
    double* appliedDraftMetersOut = nullptr) noexcept {
    float breakingFraction = 0.0f;
    // Canonical 0.25 m elevation filter width preserves exact elevation parity across LODs, clipmaps, and collision.
    const bool evaluateBreaking =
        (albedoRgbInOut != nullptr || patchAlbedoRgbInOut != nullptr || breakingFractionOut != nullptr);
    applyDispersiveWindWavesOnDynamicWater(localFlow, seaIce, surfaceDirection, flowBlendWeight, 0.25,
                                           elevationMetersInOut, evaluateBreaking ? &breakingFraction : nullptr);
    if (breakingFractionOut != nullptr) {
        *breakingFractionOut = breakingFraction;
    }
    if (breakingFraction > 0.0f) {
        if (albedoRgbInOut != nullptr) {
            *albedoRgbInOut =
                evaluateKoepkeWhitecapFoamAlbedoRgb(*albedoRgbInOut, static_cast<double>(breakingFraction));
        }
        if (patchAlbedoRgbInOut != nullptr) {
            *patchAlbedoRgbInOut =
                evaluateKoepkeWhitecapFoamAlbedoRgb(*patchAlbedoRgbInOut, static_cast<double>(breakingFraction));
        }
    }
    if (effectiveSeaIceBlendOut != nullptr) {
        *effectiveSeaIceBlendOut = 0.0f;
    }
    if (appliedFreeboardMetersOut != nullptr) {
        *appliedFreeboardMetersOut = 0.0;
    }
    if (appliedDraftMetersOut != nullptr) {
        *appliedDraftMetersOut = 0.0;
    }
    if (hasFloatingSeaIce) {
        applyFloatingSeaIceOverlayOnDynamicWater(seaIce, elevationMetersInOut, albedoRgbInOut, patchAlbedoRgbInOut,
                                                 effectiveSeaIceBlendOut, appliedFreeboardMetersOut,
                                                 appliedDraftMetersOut);
    }
}

// Single-owner local surface-flow overlay sampler shared across relief samplers, Jolt collision, 3D voxel/heightfield
// chunk bakers, and clipmap bakers. Strips crisp 0.25 m floating sea ice before liquid-water margin blending, applies
// authoritative CPU wind-driven dispersive waves and Koepke (1984) whitecap foam on Water patches, and re-applies
// Archimedes-grounded floes on top so rendering and collision remain bit-consistent everywhere.
[[nodiscard]] inline bool sampleLocalSurfaceFlowOverlayWithSeaIce(
    const LocalSurfaceFlowSnapshot& localFlow, const OceanAndSeaIceSurfaceDecomposition& seaIce,
    glm::dvec3 surfaceDirection, double baseElevationMeters, float baseTemperatureKelvin, glm::vec3 baseAlbedoRgb,
    double& outElevationMeters, float& outTemperatureKelvin, glm::vec3& outAlbedoRgb, double filterWidthMeters = 0.25,
    bool photometricAreaAverageOnly = false, double* flowOverlayBlendWeightOut = nullptr,
    glm::vec3* flowOverlayPatchAlbedoOut = nullptr, float* breakingFractionOut = nullptr,
    float* effectiveSeaIceBlendOut = nullptr, double* dynamicWaterDepthMetersOut = nullptr,
    double* appliedFreeboardMetersOut = nullptr, double* appliedDraftMetersOut = nullptr) noexcept {
    const bool hasFloatingSeaIce =
        localFlow.fluidKind == SurfaceFlowFluidKind::Water && hasFloatingSeaIceDecomposition(seaIce);
    const double baseLiquidElevationMeters =
        hasFloatingSeaIce ? (baseElevationMeters - seaIce.seaIceFreeboardDeltaMeters) : baseElevationMeters;
    const glm::vec3 baseLiquidAlbedoRgb =
        hasFloatingSeaIce ? evaluatePopeFryWaterAlbedoRgb(seaIce.dryBedAlbedoRgb, seaIce.effectiveWaterDepthMeters,
                                                          static_cast<double>(seaIce.seabedWetnessFraction))
                          : baseAlbedoRgb;
    double localBlendWeight = 0.0;
    float patchMobileDepthMeters = 0.0f;
    if (!sampleLocalSurfaceFlowOverlay(localFlow, surfaceDirection, baseLiquidElevationMeters, baseTemperatureKelvin,
                                       baseLiquidAlbedoRgb, outElevationMeters, outTemperatureKelvin, outAlbedoRgb,
                                       filterWidthMeters, photometricAreaAverageOnly, &localBlendWeight,
                                       flowOverlayPatchAlbedoOut, &patchMobileDepthMeters)) {
        return false;
    }
    if (flowOverlayBlendWeightOut != nullptr) {
        *flowOverlayBlendWeightOut = localBlendWeight;
    }
    if (dynamicWaterDepthMetersOut != nullptr) {
        if (localFlow.fluidKind == SurfaceFlowFluidKind::Water) {
            const double outerWaterDepth = seaIce.hasWater ? seaIce.effectiveWaterDepthMeters : 0.0;
            *dynamicWaterDepthMetersOut =
                outerWaterDepth + localBlendWeight * (static_cast<double>(patchMobileDepthMeters) - outerWaterDepth);
        } else {
            *dynamicWaterDepthMetersOut = 0.0;
        }
    }
    applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
        localFlow, seaIce, surfaceDirection, localBlendWeight, hasFloatingSeaIce, outElevationMeters, &outAlbedoRgb,
        flowOverlayPatchAlbedoOut, breakingFractionOut, effectiveSeaIceBlendOut, appliedFreeboardMetersOut,
        appliedDraftMetersOut);
    return true;
}

inline void clearSurfaceSampleOceanWaterState(SurfaceMaterialSample& sampleInOut) noexcept {
    sampleInOut.oceanSurfaceDecomposition = {};
    sampleInOut.breakingWaveFoamFraction = 0.0f;
}

inline void updateSurfaceSampleOceanStateFromFlowOverlay(SurfaceFlowFluidKind fluidKind, double dynamicWaterDepthMeters,
                                                         float effectiveSeaIceBlend, float breakingFoamFraction,
                                                         SurfaceMaterialSample& sampleInOut,
                                                         double pureLiquidWaterElevationMeters = 0.0,
                                                         double appliedFreeboardMeters = 0.0,
                                                         double appliedDraftMeters = 0.0,
                                                         bool updateWaterElevationAndKeel = false) noexcept {
    if (fluidKind == SurfaceFlowFluidKind::Water) {
        sampleInOut.oceanSurfaceDecomposition.hasWater = dynamicWaterDepthMeters > 0.0;
        sampleInOut.oceanSurfaceDecomposition.effectiveWaterDepthMeters = dynamicWaterDepthMeters;
        sampleInOut.oceanSurfaceDecomposition.seaIceBlendWeight = effectiveSeaIceBlend;
        sampleInOut.breakingWaveFoamFraction = breakingFoamFraction;
        if (updateWaterElevationAndKeel) {
            if (dynamicWaterDepthMeters > 0.0) {
                if (!sampleInOut.oceanSurfaceDecomposition.hasNearbyWaterSurface) {
                    sampleInOut.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters =
                        pureLiquidWaterElevationMeters;
                    sampleInOut.oceanSurfaceDecomposition.liquidWaveDisplacementMeters = 0.0;
                    sampleInOut.oceanSurfaceDecomposition.hasNearbyWaterSurface = true;
                } else {
                    sampleInOut.oceanSurfaceDecomposition.liquidWaveDisplacementMeters =
                        pureLiquidWaterElevationMeters -
                        sampleInOut.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters;
                }
            } else {
                sampleInOut.oceanSurfaceDecomposition.liquidWaveDisplacementMeters = 0.0;
            }
            sampleInOut.oceanSurfaceDecomposition.seaIceFreeboardDeltaMeters = appliedFreeboardMeters;
            sampleInOut.oceanSurfaceDecomposition.seaIceDraftMeters = appliedDraftMeters;
        }
    } else {
        clearSurfaceSampleOceanWaterState(sampleInOut);
    }
}

} // namespace derivean::engine::surfaceExplorer
