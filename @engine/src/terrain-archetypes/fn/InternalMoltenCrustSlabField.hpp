#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalMoltenCrustHierarchy.hpp"
#include "terrain-archetypes/fn/InternalMoltenCrustVoronoiField.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

struct MoltenCrustSlabFieldSample {
    double reliefMeters = 0.0;
    double surfaceTemperatureKelvin = moltenCrustMinimumChilledSkinKelvin;
    double solidCrustMask = 0.0;
    double coolingCrustSkinFraction = 0.0;
    glm::vec3 linearAlbedoRgb = chilledSilicateCrustAlbedoRgb;
    float roughness = chilledSilicateCrustRoughness;
};

// Evaluates per-slab conductive surface skin temperature [K] scaled proportionally to bulkTemperatureKelvin across
// young, intermediate, and mature chilled silicate plates (Hon et al. 1994; Flynn et al. 1993; docs/credits.md).
[[nodiscard]] inline double evaluatePerSlabTopTemperatureKelvin(double slabAgeUnit,
                                                                double bulkTemperatureKelvin) noexcept {
    const double youngSlabKelvin = std::min(
        bulkTemperatureKelvin, std::clamp(bulkTemperatureKelvin * moltenCrustYoungSlabTemperatureRatio,
                                          moltenCrustYoungSlabMinimumKelvin, moltenCrustYoungSlabMaximumKelvin));
    const double midSlabKelvin =
        std::min(youngSlabKelvin, std::clamp(bulkTemperatureKelvin * moltenCrustMidSlabTemperatureRatio,
                                             moltenCrustMidSlabMinimumKelvin, moltenCrustMidSlabMaximumKelvin));
    const double oldSlabKelvin =
        std::min(midSlabKelvin, std::clamp(bulkTemperatureKelvin * moltenCrustOldSlabTemperatureRatio,
                                           moltenCrustOldSlabMinimumKelvin, moltenCrustOldSlabMaximumKelvin));
    const double clampedAgeUnit = std::clamp(slabAgeUnit, 0.0, 1.0);
    return clampedAgeUnit < 0.5 ? std::lerp(youngSlabKelvin, midSlabKelvin, clampedAgeUnit * 2.0)
                                : std::lerp(midSlabKelvin, oldSlabKelvin, (clampedAgeUnit - 0.5) * 2.0);
}

// Evaluates 3D multi-scale convective crust shields, tilted rafting slabs (+2.0 to +3.4 m dark prows), dipping
// subducting plate edges (-0.8 to -1.5 m with molten overflow), and open incandescent upwelling pools.
[[nodiscard]] inline MoltenCrustSlabFieldSample evaluateMoltenCrustSlabFieldSample(
    const core::Vector3Double& queryPositionMeters, double planetRadiusMeters, std::uint64_t planetSeed,
    double bulkTemperatureKelvin, double liquidFraction, double clampedDetailBudget,
    double horizontalFilterWidthMeters = 0.25) noexcept {
    const double resolvedRadiusMeters = (std::isfinite(planetRadiusMeters) && planetRadiusMeters > 0.0)
                                            ? planetRadiusMeters
                                            : defaultPlanetRadiusMeters;
    const core::Vector3Double radialUpUnit = sanitizeUnitDirectionVector(queryPositionMeters);
    const core::Vector3Double spherePositionMeters = core::scaleVector(radialUpUnit, resolvedRadiusMeters);

    const double superheatSurvival =
        1.0 - evaluateHermiteSmoothStep(moltenCrustSuperheatedMeltoutStartKelvin,
                                        moltenCrustSuperheatedMeltoutCompleteKelvin, bulkTemperatureKelvin);
    const double coolingCrustSkinFraction =
        std::clamp(superheatSurvival * (0.35 + 0.65 * (1.0 - liquidFraction)), 0.0, 1.0);
    const double riftOpenness = evaluateHermiteSmoothStep(0.02, 0.75, liquidFraction);

    const core::Vector3Double domainWarp = evaluateMoltenCrustVectorNoiseThreeDimensional(
        spherePositionMeters, moltenCrustDomainWarpScaleMeters, planetSeed ^ moltenCrustWarpSeedSalt);
    const core::Vector3Double surfaceRoughnessNoise = evaluateMoltenCrustVectorNoiseThreeDimensional(
        spherePositionMeters, moltenCrustSurfaceRoughnessScaleMeters, planetSeed ^ moltenCrustRoughnessSeedSalt);

    const MoltenCrustHierarchyPlateSample hierarchy = evaluateMoltenCrustHierarchyPlateSample(
        spherePositionMeters, radialUpUnit, planetSeed, riftOpenness, clampedDetailBudget, domainWarp,
        surfaceRoughnessNoise, horizontalFilterWidthMeters);

    const double solidCrustMask = std::clamp(hierarchy.slabElevationFactor * superheatSurvival, 0.0, 1.0);
    const double reliefMeters = std::lerp(hierarchy.recessFloorElevationMeters, hierarchy.slabTopElevationMeters,
                                          hierarchy.slabElevationFactor) *
                                superheatSurvival * clampedDetailBudget;

    const double slabCenterConductionScale =
        std::lerp(1.0, moltenCrustSlabCenterCoolingScale,
                  evaluateHermiteSmoothStep(0.0, moltenCrustSlabMarginConductionReachMeters,
                                            std::max(hierarchy.primaryInsetMeters, 0.0)));
    const double chilledSlabTopKelvin =
        evaluatePerSlabTopTemperatureKelvin(hierarchy.slabAgeUnit, bulkTemperatureKelvin) * slabCenterConductionScale;
    const double convectiveFilament = 0.5 + 0.5 * surfaceRoughnessNoise.coordinateY;
    const double upwellingThermalBoost = 0.04 * hierarchy.upwellingIntensity + 0.04 * hierarchy.upwellingPoolMask;
    const double activeMoltenRiftKelvin =
        bulkTemperatureKelvin * std::min(1.0, 0.92 + 0.06 * convectiveFilament + upwellingThermalBoost);
    const double meltGlowScale = evaluateHermiteSmoothStep(0.0, 0.22, liquidFraction);
    const double resolvedRiftKelvin = std::lerp(chilledSlabTopKelvin, activeMoltenRiftKelvin, meltGlowScale);
    const double upperRiftKelvin = std::max(chilledSlabTopKelvin, resolvedRiftKelvin);

    const double rimLowerLipTargetKelvin =
        std::clamp(bulkTemperatureKelvin * moltenCrustRimLowerLipTemperatureRatio, moltenCrustRimLowerLipMinimumKelvin,
                   moltenCrustRimLowerLipMaximumKelvin);
    const double rimMidWallTargetKelvin =
        std::clamp(bulkTemperatureKelvin * moltenCrustRimMidWallTemperatureRatio, moltenCrustRimMidWallMinimumKelvin,
                   moltenCrustRimMidWallMaximumKelvin);
    const double rimLowerLipKelvin = std::clamp(rimLowerLipTargetKelvin, chilledSlabTopKelvin, upperRiftKelvin);
    const double rimMidWallKelvin = std::clamp(rimMidWallTargetKelvin, chilledSlabTopKelvin, rimLowerLipKelvin);
    const double lowerWallBlend = evaluateHermiteSmoothStep(0.02, 0.28, hierarchy.slabElevationFactor);
    const double midWallBlend = evaluateHermiteSmoothStep(0.24, 0.64, hierarchy.slabElevationFactor);
    const double upperLipBlend = evaluateHermiteSmoothStep(0.58, 0.88, hierarchy.slabElevationFactor);
    double wallAndTopKelvin = std::lerp(resolvedRiftKelvin, rimLowerLipKelvin, lowerWallBlend);
    wallAndTopKelvin = std::lerp(wallAndTopKelvin, rimMidWallKelvin, midWallBlend);
    wallAndTopKelvin = std::lerp(wallAndTopKelvin, chilledSlabTopKelvin, upperLipBlend);
    wallAndTopKelvin = std::lerp(wallAndTopKelvin, resolvedRiftKelvin, 0.72 * hierarchy.subductionOverflowMask);
    const double effectiveTemperatureKelvin = std::lerp(resolvedRiftKelvin, wallAndTopKelvin, superheatSurvival);

    const float slabAlbedoModulation = static_cast<float>(
        std::clamp(0.74 + 0.28 * hierarchy.slabAgeUnit + 0.22 * surfaceRoughnessNoise.coordinateY +
                       0.12 * surfaceRoughnessNoise.coordinateX - 0.12 * hierarchy.compressionIntensity,
                   0.55, 1.42));
    const glm::vec3 slabAlbedoRgb = chilledSilicateCrustAlbedoRgb * slabAlbedoModulation;
    const glm::vec3 resolvedAlbedoRgb =
        glm::mix(incandescentFractureLinearAlbedoRgb, slabAlbedoRgb, static_cast<float>(solidCrustMask));
    const float slabRoughness = static_cast<float>(
        std::clamp(static_cast<double>(chilledSilicateCrustRoughness) - 0.12 * surfaceRoughnessNoise.coordinateY -
                       0.06 * (1.0 - hierarchy.slabAgeUnit) - 0.20 * hierarchy.cliffRimBand +
                       0.06 * hierarchy.compressionIntensity,
                   0.42, 0.88));
    const float resolvedRoughness =
        std::lerp(moltenFractureSurfaceRoughness, slabRoughness, static_cast<float>(solidCrustMask));

    return MoltenCrustSlabFieldSample{
        .reliefMeters = reliefMeters,
        .surfaceTemperatureKelvin = effectiveTemperatureKelvin,
        .solidCrustMask = solidCrustMask,
        .coolingCrustSkinFraction = coolingCrustSkinFraction,
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(resolvedAlbedoRgb),
        .roughness = resolvedRoughness,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
