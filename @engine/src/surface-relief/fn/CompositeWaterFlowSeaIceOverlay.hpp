#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "surface-relief/fn/EvaluateObstacleAwareWaterWaveOverlay.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateSolidifiedBasaltCrust.hpp"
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
                                          : smoothSurfaceRamp(dynamicWaterDepthMeters, 0.05, 0.60);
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

// Evaluates and composites authoritative SWE breaking foam (or legacy analytic dispersive waves strictly for synthetic
// snapshots where carriesObstacleAwareWaves == false) onto dynamic liquid ocean water, smoothly tapered by the local
// flow patch blendWeight so the perimeter has an exact 0.000 m seam.
inline void applyDispersiveWindWavesOnDynamicWater(const LocalSurfaceFlowSnapshot& localFlow,
                                                   const OceanAndSeaIceSurfaceDecomposition& oceanState,
                                                   glm::dvec3 surfaceDirectionUnit, double flowBlendWeight,
                                                   double filterWidthMeters, double& elevationMetersInOut,
                                                   float* breakingFractionOut = nullptr,
                                                   const float* preSampledWaveExposureFraction = nullptr,
                                                   const float* preSampledBreakingFoamFraction = nullptr) noexcept {
    evaluateObstacleAwareDynamicWaterWaveAndFoam(localFlow, oceanState, surfaceDirectionUnit, flowBlendWeight,
                                                 filterWidthMeters, elevationMetersInOut, breakingFractionOut,
                                                 preSampledWaveExposureFraction, preSampledBreakingFoamFraction);
}

// Single-owner dynamic Water wave, Koepke (1984) breaking-crest whitecap foam, and Archimedes floating sea-ice
// compositor shared across SurfaceRelief, static chunks, dynamic voxel/heightfield chunks, and clipmaps so all five
// render and collision pipelines remain bit-consistent.
inline void applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
    const LocalSurfaceFlowSnapshot& localFlow, const OceanAndSeaIceSurfaceDecomposition& seaIce,
    glm::dvec3 surfaceDirection, double flowBlendWeight, bool hasFloatingSeaIce, double& elevationMetersInOut,
    glm::vec3* albedoRgbInOut, glm::vec3* patchAlbedoRgbInOut = nullptr, float* breakingFractionOut = nullptr,
    float* effectiveSeaIceBlendOut = nullptr, double* appliedFreeboardMetersOut = nullptr,
    double* appliedDraftMetersOut = nullptr, const float* preSampledWaveExposureFraction = nullptr,
    const float* preSampledBreakingFoamFraction = nullptr) noexcept {
    float breakingFraction = 0.0f;
    // Canonical 0.25 m elevation filter width preserves exact elevation parity across LODs, clipmaps, and collision.
    const bool evaluateBreaking =
        (albedoRgbInOut != nullptr || patchAlbedoRgbInOut != nullptr || breakingFractionOut != nullptr);
    applyDispersiveWindWavesOnDynamicWater(localFlow, seaIce, surfaceDirection, flowBlendWeight, 0.25,
                                           elevationMetersInOut, evaluateBreaking ? &breakingFraction : nullptr,
                                           preSampledWaveExposureFraction, preSampledBreakingFoamFraction);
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
// authoritative SWE breaking foam (Koepke 1984 whitecaps) on Water patches, and re-applies Archimedes-grounded floes
// on top so rendering and collision remain bit-consistent everywhere.
[[nodiscard]] inline bool sampleLocalSurfaceFlowOverlayWithSeaIce(
    const LocalSurfaceFlowSnapshot& localFlow, const OceanAndSeaIceSurfaceDecomposition& seaIce,
    glm::dvec3 surfaceDirection, double baseElevationMeters, float baseTemperatureKelvin, glm::vec3 baseAlbedoRgb,
    double& outElevationMeters, float& outTemperatureKelvin, glm::vec3& outAlbedoRgb, double filterWidthMeters = 0.25,
    bool photometricAreaAverageOnly = false, double* flowOverlayBlendWeightOut = nullptr,
    glm::vec3* flowOverlayPatchAlbedoOut = nullptr, float* breakingFractionOut = nullptr,
    float* effectiveSeaIceBlendOut = nullptr, double* dynamicWaterDepthMetersOut = nullptr,
    double* appliedFreeboardMetersOut = nullptr, double* appliedDraftMetersOut = nullptr,
    float* moltenPlateWeightOut = nullptr, float* moltenBulkTemperatureKelvinOut = nullptr,
    float* blendedMagmaLiquidMassFractionOut = nullptr, bool* hasAuthoritativeMagmaLiquidFractionOut = nullptr,
    double* patchOverlayBlendWeightOut = nullptr) noexcept {
    const bool hasFloatingSeaIce =
        localFlow.fluidKind == SurfaceFlowFluidKind::Water && hasFloatingSeaIceDecomposition(seaIce);
    const bool hasDryCoastalReferenceWaterSurface = localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
                                                    !hasFloatingSeaIce && !seaIce.hasWater &&
                                                    seaIce.hasNearbyWaterSurface;
    const double baseLiquidElevationMeters =
        hasFloatingSeaIce
            ? (baseElevationMeters - seaIce.seaIceFreeboardDeltaMeters)
            : (hasDryCoastalReferenceWaterSurface ? seaIce.waterSurfaceReferenceElevationMeters : baseElevationMeters);
    const glm::vec3 baseLiquidAlbedoRgb =
        hasFloatingSeaIce ? evaluatePopeFryWaterAlbedoRgb(seaIce.dryBedAlbedoRgb, seaIce.effectiveWaterDepthMeters,
                                                          static_cast<double>(seaIce.seabedWetnessFraction))
                          : baseAlbedoRgb;
    double localBlendWeight = 0.0;
    float patchMobileDepthMeters = 0.0f;
    float patchWaveExposureFraction = 1.0f;
    float patchBreakingFoamFraction = 0.0f;
    if (!sampleLocalSurfaceFlowOverlay(
            localFlow, surfaceDirection, baseLiquidElevationMeters, baseTemperatureKelvin, baseLiquidAlbedoRgb,
            outElevationMeters, outTemperatureKelvin, outAlbedoRgb, filterWidthMeters, photometricAreaAverageOnly,
            &localBlendWeight, flowOverlayPatchAlbedoOut, &patchMobileDepthMeters, &patchWaveExposureFraction,
            &patchBreakingFoamFraction, nullptr, nullptr, moltenPlateWeightOut, moltenBulkTemperatureKelvinOut,
            blendedMagmaLiquidMassFractionOut, hasAuthoritativeMagmaLiquidFractionOut, patchOverlayBlendWeightOut)) {
        return false;
    }
    if (localFlow.fluidKind == SurfaceFlowFluidKind::Water && !(patchMobileDepthMeters > 0.0f) && !seaIce.hasWater) {
        outElevationMeters = baseElevationMeters;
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
        appliedDraftMetersOut, &patchWaveExposureFraction, &patchBreakingFoamFraction);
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
        // Update dynamic shallow-water rendering depth while preserving planetaryWaterDepthMeters across the SWE cap.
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
