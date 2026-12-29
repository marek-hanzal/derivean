#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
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

// Evaluates stepped 3D polygonal cooled silicate crust slabs (+0.95 m tops with craggy relief and buckled rim up-curl)
// over recessed incandescent melt channels (-0.45 m), per-slab age-scaled temperatures relative to bulkTemperatureKelvin
// (older charcoal plates, mid ember-slate plates, younger warm crimson plates), glowing broken cliff bevels, and
// continuous cooling closure as surfaceLiquidFraction approaches zero.
[[nodiscard]] inline double evaluatePerSlabTopTemperatureKelvin(double slabAgeUnit,
                                                                double bulkTemperatureKelvin) noexcept {
    const double youngSlabKelvin = std::min(
        bulkTemperatureKelvin,
        std::clamp(bulkTemperatureKelvin * moltenCrustYoungSlabTemperatureRatio, moltenCrustYoungSlabMinimumKelvin,
                   moltenCrustYoungSlabMaximumKelvin));
    const double midSlabKelvin = std::min(
        youngSlabKelvin,
        std::clamp(bulkTemperatureKelvin * moltenCrustMidSlabTemperatureRatio, moltenCrustMidSlabMinimumKelvin,
                   moltenCrustMidSlabMaximumKelvin));
    const double oldSlabKelvin = std::min(
        midSlabKelvin,
        std::clamp(bulkTemperatureKelvin * moltenCrustOldSlabTemperatureRatio, moltenCrustOldSlabMinimumKelvin,
                   moltenCrustOldSlabMaximumKelvin));
    const double clampedAgeUnit = std::clamp(slabAgeUnit, 0.0, 1.0);
    return clampedAgeUnit < 0.5 ? std::lerp(youngSlabKelvin, midSlabKelvin, clampedAgeUnit * 2.0)
                                : std::lerp(midSlabKelvin, oldSlabKelvin, (clampedAgeUnit - 0.5) * 2.0);
}

[[nodiscard]] inline MoltenCrustSlabFieldSample evaluateMoltenCrustSlabFieldSample(
    const core::Vector3Double& queryPositionMeters, double planetRadiusMeters, std::uint64_t planetSeed,
    double bulkTemperatureKelvin, double liquidFraction, double clampedDetailBudget) noexcept {
    const double resolvedRadiusMeters =
        (std::isfinite(planetRadiusMeters) && planetRadiusMeters > 0.0) ? planetRadiusMeters : defaultPlanetRadiusMeters;
    const core::Vector3Double spherePositionMeters =
        core::scaleVector(sanitizeUnitDirectionVector(queryPositionMeters), resolvedRadiusMeters);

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

    const core::Vector3Double warpedPrimaryPosition{
        spherePositionMeters.coordinateX + moltenCrustDomainWarpAmplitudeMeters * domainWarp.coordinateX,
        spherePositionMeters.coordinateY + moltenCrustDomainWarpAmplitudeMeters * domainWarp.coordinateY,
        spherePositionMeters.coordinateZ + moltenCrustDomainWarpAmplitudeMeters * domainWarp.coordinateZ,
    };
    const MoltenCrustVoronoiCellHit primaryHit = evaluateMoltenCrustVoronoiCell(
        warpedPrimaryPosition, moltenCrustRaftPlateScaleMeters, planetSeed ^ moltenCrustPrimarySeedSalt);

    const double primaryRiftHalfWidthMeters = moltenCrustPrimaryRiftMaximumHalfWidthMeters * riftOpenness;
    const double primaryInsetMeters = primaryHit.edgeDistanceMeters - primaryRiftHalfWidthMeters;
    const double primarySlabFactor =
        evaluateHermiteSmoothStep(0.0, moltenCrustSlabWallWidthMeters, primaryInsetMeters);

    double secondarySlabFactor = 1.0;
    if (clampedDetailBudget > 0.05) {
        const core::Vector3Double warpedSecondaryPosition{
            spherePositionMeters.coordinateX + moltenCrustSubFractureWarpAmplitudeMeters * domainWarp.coordinateX,
            spherePositionMeters.coordinateY + moltenCrustSubFractureWarpAmplitudeMeters * domainWarp.coordinateY,
            spherePositionMeters.coordinateZ + moltenCrustSubFractureWarpAmplitudeMeters * domainWarp.coordinateZ,
        };
        const MoltenCrustVoronoiCellHit secondaryHit = evaluateMoltenCrustVoronoiCell(
            warpedSecondaryPosition, moltenCrustSubFractureScaleMeters, planetSeed ^ moltenCrustSecondarySeedSalt);
        const double secondaryCrackActivation =
            evaluateHermiteSmoothStep(-0.18, 0.25, surfaceRoughnessNoise.coordinateZ);
        const double secondaryRiftHalfWidthMeters =
            primaryRiftHalfWidthMeters * moltenCrustSecondaryRiftWidthRatio * secondaryCrackActivation;
        const double secondaryInsetMeters = secondaryHit.edgeDistanceMeters - secondaryRiftHalfWidthMeters;
        const double rawSecondarySlabFactor =
            evaluateHermiteSmoothStep(0.0, 0.72 * moltenCrustSlabWallWidthMeters, secondaryInsetMeters);
        const double secondaryCarveWeight = clampedDetailBudget * secondaryCrackActivation;
        secondarySlabFactor = 1.0 - secondaryCarveWeight * (1.0 - rawSecondarySlabFactor);
    }

    const double slabElevationFactor = std::clamp(primarySlabFactor * secondarySlabFactor, 0.0, 1.0);
    const double solidCrustMask = std::clamp(slabElevationFactor * superheatSurvival, 0.0, 1.0);

    const double slabBuoyancyUnit =
        2.0 * convertMoltenHashToTop24UnitDouble(mixSplitMix64Bits(primaryHit.cellHash ^ 0x963EE407A24BAED4ULL)) - 1.0;
    const double slabAgeUnit =
        convertMoltenHashToTop24UnitDouble(mixSplitMix64Bits(primaryHit.cellHash ^ 0x517CC1B727220A95ULL));
    const double rimCenterMeters = moltenCrustSlabWallWidthMeters + 1.25;
    const double rimNormalized = (primaryInsetMeters - rimCenterMeters) / 1.65;
    const double rimPressureRidge =
        std::abs(rimNormalized) < 1.0
            ? ((1.0 - rimNormalized * rimNormalized) * (1.0 - rimNormalized * rimNormalized))
            : 0.0;
    const double slabTopElevationMeters =
        moltenCrustRaftElevationAmplitudeMeters + moltenCrustPerSlabBuoyancyAmplitudeMeters * slabBuoyancyUnit +
        moltenCrustTopRoughnessAmplitudeMeters * surfaceRoughnessNoise.coordinateX +
        moltenCrustRimUpCurlElevationMeters * rimPressureRidge;
    const double recessFloorElevationMeters =
        -std::lerp(moltenCrustSolidifiedSeamRecessMeters, moltenCrustFractureRecessMeters, riftOpenness);
    const double reliefMeters =
        std::lerp(recessFloorElevationMeters, slabTopElevationMeters, slabElevationFactor) * superheatSurvival *
        clampedDetailBudget;

    const double chilledSlabTopKelvin = evaluatePerSlabTopTemperatureKelvin(slabAgeUnit, bulkTemperatureKelvin);
    const double convectiveFilament = 0.5 + 0.5 * surfaceRoughnessNoise.coordinateY;
    const double activeMoltenRiftKelvin = bulkTemperatureKelvin * (0.86 + 0.14 * convectiveFilament);
    const double meltGlowScale = evaluateHermiteSmoothStep(0.0, 0.22, liquidFraction);
    const double resolvedRiftKelvin = std::lerp(chilledSlabTopKelvin, activeMoltenRiftKelvin, meltGlowScale);

    const double rimLowerLipTargetKelvin = std::clamp(bulkTemperatureKelvin * moltenCrustRimLowerLipTemperatureRatio,
                                                      moltenCrustRimLowerLipMinimumKelvin,
                                                      moltenCrustRimLowerLipMaximumKelvin);
    const double rimMidWallTargetKelvin = std::clamp(bulkTemperatureKelvin * moltenCrustRimMidWallTemperatureRatio,
                                                     moltenCrustRimMidWallMinimumKelvin,
                                                     moltenCrustRimMidWallMaximumKelvin);
    const double rimLowerLipKelvin = std::clamp(rimLowerLipTargetKelvin, chilledSlabTopKelvin, resolvedRiftKelvin);
    const double rimMidWallKelvin = std::clamp(rimMidWallTargetKelvin, chilledSlabTopKelvin, rimLowerLipKelvin);
    const double lowerWallBlend = evaluateHermiteSmoothStep(0.02, 0.28, slabElevationFactor);
    const double midWallBlend = evaluateHermiteSmoothStep(0.24, 0.64, slabElevationFactor);
    const double upperLipBlend = evaluateHermiteSmoothStep(0.58, 0.88, slabElevationFactor);
    double wallAndTopKelvin = std::lerp(resolvedRiftKelvin, rimLowerLipKelvin, lowerWallBlend);
    wallAndTopKelvin = std::lerp(wallAndTopKelvin, rimMidWallKelvin, midWallBlend);
    wallAndTopKelvin = std::lerp(wallAndTopKelvin, chilledSlabTopKelvin, upperLipBlend);
    const double effectiveTemperatureKelvin = std::lerp(resolvedRiftKelvin, wallAndTopKelvin, superheatSurvival);

    const float slabAlbedoModulation = static_cast<float>(
        std::clamp(0.84 + 0.16 * slabAgeUnit + 0.18 * surfaceRoughnessNoise.coordinateY, 0.65, 1.32));
    const glm::vec3 slabAlbedoRgb = chilledSilicateCrustAlbedoRgb * slabAlbedoModulation;
    const glm::vec3 resolvedAlbedoRgb =
        glm::mix(incandescentFractureLinearAlbedoRgb, slabAlbedoRgb, static_cast<float>(solidCrustMask));
    const float slabRoughness = static_cast<float>(
        std::clamp(static_cast<double>(chilledSilicateCrustRoughness) - 0.08 * surfaceRoughnessNoise.coordinateY, 0.66,
                   0.88));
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
