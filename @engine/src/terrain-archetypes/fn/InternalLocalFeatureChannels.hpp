#pragma once

#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/LocalFeatureArchetypeResult.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline ArchetypeVolumeSample buildRawFallbackVolumeSample(
    double queryElevationMeters, const WorldArchetypeContext& worldContext) noexcept {
    const double surfaceElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double temperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    return ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - surfaceElevationMeters,
        .linearAlbedoRgb = fallbackLinearAlbedoRgb,
        .roughness = fallbackSurfaceRoughness,
        .temperatureKelvin = static_cast<float>(temperatureKelvin),
        .moltenCrustWeight = 0.0f,
        .wetnessFraction = 0.0f,
        .snowCapThicknessMeters = 0.0f,
        .biogenicCarbonateFraction =
            static_cast<float>(sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction)),
        .isFallbackGrey = true,
    };
}

[[nodiscard]] inline LocalFeatureArchetypeResult evaluateMoltenSilicateArchetype(
    const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double clampedDetailBudget) noexcept {
    const double surfaceElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double temperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, silicateSolidusTemperatureKelvin);
    const double liquidFraction = sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction);

    const double superheatSurvival =
        1.0 - evaluateHermiteSmoothStep(moltenCrustSuperheatedMeltoutStartKelvin,
                                        moltenCrustSuperheatedMeltoutCompleteKelvin, temperatureKelvin);
    const double coolingCrustSkinFraction =
        std::clamp(superheatSurvival * (0.35 + 0.65 * (1.0 - liquidFraction)), 0.0, 1.0);

    const double primaryFractureDistance = evaluateCellularFractureEdgeDistance(
        queryPositionMeters, moltenCrustRaftPlateScaleMeters, worldContext.planetSeed ^ 0x4D4F4C54454E31ULL);
    const double secondaryFractureDistance =
        clampedDetailBudget > 0.1
            ? evaluateCellularFractureEdgeDistance(queryPositionMeters, moltenCrustSubFractureScaleMeters,
                                                   worldContext.planetSeed ^ 0x4D4F4C54454E32ULL)
            : 1.0;
    const double combinedFractureDistance =
        std::min(primaryFractureDistance, std::lerp(1.0, secondaryFractureDistance, 0.45 * clampedDetailBudget));

    const double fractureWidth = std::clamp(0.45 * (1.0 - 0.65 * coolingCrustSkinFraction), 0.06, 0.45);
    const double fractureBandMask = 1.0 - evaluateHermiteSmoothStep(0.0, fractureWidth, combinedFractureDistance);
    const double raftPlateMask = std::clamp(coolingCrustSkinFraction * (1.0 - fractureBandMask), 0.0, 1.0);

    const double raftReliefMeters =
        (moltenCrustRaftElevationAmplitudeMeters * raftPlateMask - moltenCrustFractureRecessMeters * fractureBandMask) *
        clampedDetailBudget;

    const double meltGlowScale = evaluateHermiteSmoothStep(0.0, 0.25, liquidFraction);
    const float fractureGlowWeight = static_cast<float>(std::clamp(fractureBandMask * meltGlowScale, 0.0, 1.0));
    const glm::vec3 chilledAndGlowingAlbedoRgb =
        glm::mix(chilledSilicateCrustAlbedoRgb, incandescentFractureLinearAlbedoRgb, fractureGlowWeight);
    const float surfaceRoughness =
        std::lerp(chilledSilicateCrustRoughness, moltenFractureSurfaceRoughness, fractureGlowWeight);
    const double chilledPlateTemperatureKelvin =
        std::max(moltenCrustMinimumChilledSkinKelvin, 0.55 * temperatureKelvin);
    const double effectiveTemperatureKelvin =
        std::lerp(temperatureKelvin, chilledPlateTemperatureKelvin, raftPlateMask * 0.65);

    LocalFeatureArchetypeResult result{};
    result.volume = ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - (surfaceElevationMeters + raftReliefMeters),
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(chilledAndGlowingAlbedoRgb),
        .roughness = surfaceRoughness,
        .temperatureKelvin = static_cast<float>(effectiveTemperatureKelvin),
        .moltenCrustWeight = static_cast<float>(raftPlateMask),
        .wetnessFraction = 0.0f,
        .snowCapThicknessMeters = 0.0f,
        .biogenicCarbonateFraction = 0.0f,
        .isFallbackGrey = false,
    };

    if (liquidFraction > moltenSilicateMinimumLiquidFraction || temperatureKelvin >= silicateSolidusTemperatureKelvin) {
        const double referenceCrustDepthMeters =
            std::clamp(sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters),
                       moltenMinimumCrustReferenceMeters, moltenMaximumFluidDepthReferenceMeters);
        const double effectiveMeltFraction =
            std::max(liquidFraction, evaluateHermiteSmoothStep(silicateSolidusTemperatureKelvin,
                                                               silicateLiquidusTemperatureKelvin, temperatureKelvin));
        result.fluid = ArchetypeFluidSample{
            .hasFluid = true,
            .fluidSurfaceElevationMeters = surfaceElevationMeters,
            .fluidDepthMeters =
                std::max(moltenMinimumFluidDepthMeters, effectiveMeltFraction * referenceCrustDepthMeters),
            .fluidTemperatureKelvin = static_cast<float>(temperatureKelvin),
            .fluidMeltFraction = static_cast<float>(std::clamp(effectiveMeltFraction, 0.0, 1.0)),
            .coolingCrustSkinFraction = static_cast<float>(coolingCrustSkinFraction),
            .surfaceIceCoverFraction = 0.0f,
            .flowVelocityMetersPerSecond =
                static_cast<float>(sanitizeNonNegativeDouble(worldContext.liveFlowVelocityMetersPerSecond)),
            .opticalAbsorptionRgb = moltenSilicateOpticalAbsorptionRgb,
            .isFallback = false,
        };
    }
    return result;
}

[[nodiscard]] inline LocalFeatureArchetypeResult evaluateLiquidWaterOceanArchetype(
    const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double clampedDetailBudget) noexcept {
    const double seabedElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double waterDepthMeters = sanitizeNonNegativeDouble(worldContext.waterDepthMeters);
    const double temperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const double seaIceCoverFraction = sanitizeClampedUnitDouble(worldContext.surfaceIceFraction);

    const double shallowReliefFade =
        1.0 - evaluateHermiteSmoothStep(5.0, seabedMicroReliefFadeDepthMeters, waterDepthMeters);
    const double seabedNoise = evaluateSmoothLatticeNoiseSigned(queryPositionMeters, seabedMicroReliefScaleMeters,
                                                                worldContext.planetSeed ^ 0x53454142454431ULL);
    const double seabedReliefMeters =
        seabedMicroReliefAmplitudeMeters * seabedNoise * shallowReliefFade * clampedDetailBudget;

    const glm::vec3 drySeabedAlbedoRgb =
        evaluateDataDrivenLithologyAlbedoRgb(worldContext.basaltFraction, worldContext.felsicFraction,
                                             worldContext.carbonateFraction, worldContext.biogenicCarbonateFraction);
    const glm::vec3 submergedSeabedAlbedoRgb =
        surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(drySeabedAlbedoRgb, 1.0);

    LocalFeatureArchetypeResult result{};
    result.volume = ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - (seabedElevationMeters + seabedReliefMeters),
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(submergedSeabedAlbedoRgb),
        .roughness = submergedSeabedRoughness,
        .temperatureKelvin = static_cast<float>(temperatureKelvin),
        .moltenCrustWeight = 0.0f,
        .wetnessFraction = 1.0f,
        .snowCapThicknessMeters = 0.0f,
        .biogenicCarbonateFraction =
            static_cast<float>(sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction)),
        .isFallbackGrey = false,
    };

    if (waterDepthMeters >= liquidWaterMinimumDepthMeters) {
        result.fluid = ArchetypeFluidSample{
            .hasFluid = true,
            .fluidSurfaceElevationMeters = seabedElevationMeters + waterDepthMeters,
            .fluidDepthMeters = waterDepthMeters,
            .fluidTemperatureKelvin = static_cast<float>(temperatureKelvin),
            .fluidMeltFraction = 0.0f,
            .coolingCrustSkinFraction = 0.0f,
            .surfaceIceCoverFraction = static_cast<float>(seaIceCoverFraction),
            .flowVelocityMetersPerSecond =
                static_cast<float>(sanitizeNonNegativeDouble(worldContext.liveFlowVelocityMetersPerSecond)),
            .opticalAbsorptionRgb = pureLiquidWaterOpticalAbsorptionRgb,
            .isFallback = false,
        };
    }
    return result;
}

} // namespace derivean::engine::terrainArchetypes::detail
