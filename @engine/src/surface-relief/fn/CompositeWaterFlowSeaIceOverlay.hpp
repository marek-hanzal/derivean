#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"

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
                                                     glm::vec3* patchAlbedoRgbInOut = nullptr) noexcept {
    const double equilibriumWaterDepthMeters = std::max(0.0, seaIce.effectiveWaterDepthMeters);
    const double rawFreeboardMeters = std::max(0.0, seaIce.seaIceFreeboardDeltaMeters);
    const double dynamicWaterDepthMeters = std::max(0.0, elevationMetersInOut - seaIce.solidBedElevationMeters);
    constexpr double freeboardToDraftRatio = simulation::columnHydrosphere::archimedesSeaIceFreeboardRatio /
                                             (1.0 - simulation::columnHydrosphere::archimedesSeaIceFreeboardRatio);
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
}

// Single-owner local surface-flow overlay sampler shared across relief samplers, Jolt collision, 3D voxel/heightfield
// chunk bakers, and clipmap bakers. Strips crisp 0.25 m floating sea ice before liquid-water margin blending and
// re-applies Archimedes-grounded floes on top so rendering and collision remain bit-consistent everywhere.
[[nodiscard]] inline bool sampleLocalSurfaceFlowOverlayWithSeaIce(
    const LocalSurfaceFlowSnapshot& localFlow, const OceanAndSeaIceSurfaceDecomposition& seaIce,
    glm::dvec3 surfaceDirection, double baseElevationMeters, float baseTemperatureKelvin, glm::vec3 baseAlbedoRgb,
    double& outElevationMeters, float& outTemperatureKelvin, glm::vec3& outAlbedoRgb, double filterWidthMeters = 0.25,
    bool photometricAreaAverageOnly = false, double* flowOverlayBlendWeightOut = nullptr,
    glm::vec3* flowOverlayPatchAlbedoOut = nullptr) noexcept {
    const bool hasFloatingSeaIce =
        localFlow.fluidKind == SurfaceFlowFluidKind::Water && hasFloatingSeaIceDecomposition(seaIce);
    const double baseLiquidElevationMeters =
        hasFloatingSeaIce ? (baseElevationMeters - seaIce.seaIceFreeboardDeltaMeters) : baseElevationMeters;
    const glm::vec3 baseLiquidAlbedoRgb =
        hasFloatingSeaIce ? evaluatePopeFryWaterAlbedoRgb(seaIce.dryBedAlbedoRgb, seaIce.effectiveWaterDepthMeters)
                          : baseAlbedoRgb;
    if (!sampleLocalSurfaceFlowOverlay(localFlow, surfaceDirection, baseLiquidElevationMeters, baseTemperatureKelvin,
                                       baseLiquidAlbedoRgb, outElevationMeters, outTemperatureKelvin, outAlbedoRgb,
                                       filterWidthMeters, photometricAreaAverageOnly, flowOverlayBlendWeightOut,
                                       flowOverlayPatchAlbedoOut)) {
        return false;
    }
    if (hasFloatingSeaIce) {
        applyFloatingSeaIceOverlayOnDynamicWater(seaIce, outElevationMeters, &outAlbedoRgb, flowOverlayPatchAlbedoOut);
    }
    return true;
}

} // namespace derivean::engine::surfaceExplorer
