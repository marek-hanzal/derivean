#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeProfile.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

struct CarbonateCascadePointSample {
    double reliefMeters = carbonateCascadeBaseFloorMeters;
    double cascadeFloorElevationOffsetMeters = carbonateCascadeBaseFloorMeters;
    double corridorInteriorMask = 0.0;
    double poolWaterMask = 0.0;
    double poolShallowRimFactor = 0.0;
    double travertineRimMask = 0.0;
    double damCurtainWallMask = 0.0;
    double spillwayWaterfallMask = 0.0;
    double waterfallSplashMask = 0.0;
    double rimstoneLipElevationOffsetMeters = carbonateCascadeBaseFloorMeters;
    double flutePhase = 0.5;
    double poolToneSeed = 0.5;
    double effectiveUpslopeMeters = 0.0;
    double lateralNormalizedDistance = 0.0;
};

struct CarbonateCascadeMacroSample {
    double reliefMeters = carbonateCascadeBaseFloorMeters;
    double cascadeFloorElevationOffsetMeters = carbonateCascadeBaseFloorMeters;
    double macroSlopeGradient = 0.0;
    double macroUpwardNormalCosine = 1.0;
    double corridorInteriorMask = 0.0;
    double poolWaterMask = 0.0;
    double poolShallowRimFactor = 0.0;
    double travertineRimMask = 0.0;
    double damCurtainWallMask = 0.0;
    double spillwayWaterfallMask = 0.0;
    double waterfallSplashMask = 0.0;
    double rimstoneLipElevationOffsetMeters = carbonateCascadeBaseFloorMeters;
    double flutePhase = 0.5;
    double poolToneSeed = 0.5;
    double effectiveUpslopeMeters = 0.0;
    double lateralNormalizedDistance = 0.0;
};

// Sphere-safe triplanar evaluation of descending karst travertine cascade valleys and overlapping scalloped rimstone
// pools across Band A, Band B, and Band C (zero polar/antipodal phase stretch, lowest basin anchored >= +8.5 m).
[[nodiscard]] inline CarbonateCascadePointSample evaluateCarbonateCascadePoint(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters, const std::array<core::Vector3Double, 3U>& basis,
    const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames) noexcept {
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const std::uint64_t seed = worldContext.planetSeed;
    const core::Vector3Double sphereSurfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double vigor = computeCarbonateCascadeVigor(worldContext);

    const core::Vector3Double rotatedMacroPosition = rotatePositionIntoAxisFrame(sphereSurfaceMeters, frames[0U]);
    const core::Vector3Double rotatedMesoPosition = rotatePositionIntoAxisFrame(sphereSurfaceMeters, frames[3U]);

    const double coordinateZero = core::computeDotProduct(sphereSurfaceMeters, basis[0U]);
    const double coordinateOne = core::computeDotProduct(sphereSurfaceMeters, basis[1U]);
    const double coordinateTwo = core::computeDotProduct(sphereSurfaceMeters, basis[2U]);
    const double absoluteZero = std::abs(core::computeDotProduct(unitDirection, basis[0U]));
    const double absoluteOne = std::abs(core::computeDotProduct(unitDirection, basis[1U]));
    const double absoluteTwo = std::abs(core::computeDotProduct(unitDirection, basis[2U]));
    const double dominantProjection = std::max({absoluteZero, absoluteOne, absoluteTwo});

    const std::array<double, 3U> faceGates{{
        evaluateHermiteSmoothStep(dominantProjection - 0.14, dominantProjection - 0.02, absoluteZero),
        evaluateHermiteSmoothStep(dominantProjection - 0.14, dominantProjection - 0.02, absoluteOne),
        evaluateHermiteSmoothStep(dominantProjection - 0.14, dominantProjection - 0.02, absoluteTwo),
    }};
    const std::array<std::array<double, 2U>, 3U> faceCoordinates{
        {{coordinateOne, coordinateTwo}, {coordinateTwo, coordinateZero}, {coordinateZero, coordinateOne}}};

    double gateSum = 0.0;
    double reliefMetersSum = 0.0;
    double floorOffsetSum = 0.0;
    double corridorMaskSum = 0.0;
    double poolWaterSum = 0.0;
    double shallowRimSum = 0.0;
    double travertineRimSum = 0.0;
    double damCurtainSum = 0.0;
    double spillwaySum = 0.0;
    double splashSum = 0.0;
    double rimElevationSum = 0.0;
    double flutePhaseSum = 0.0;
    double poolToneSum = 0.0;
    double upslopeSum = 0.0;
    double lateralRatioSum = 0.0;

    for (std::size_t faceIndex = 0U; faceIndex < 3U; ++faceIndex) {
        const double gate = faceGates[faceIndex];
        if (!(gate > 1.0e-4)) {
            continue;
        }
        const CarbonateCascadeFaceSample faceSample = evaluateCarbonateCascadeFace(
            faceCoordinates[faceIndex][0U], faceCoordinates[faceIndex][1U], rotatedMacroPosition, rotatedMesoPosition,
            vigor, safeFilterWidthMeters,
            seed ^ (static_cast<std::uint64_t>(faceIndex + 1U) * 0x4341534346414331ULL));
        gateSum += gate;
        reliefMetersSum += gate * faceSample.reliefMeters;
        floorOffsetSum += gate * faceSample.cascadeFloorElevationOffsetMeters;
        corridorMaskSum += gate * faceSample.corridorInteriorMask;
        poolWaterSum += gate * faceSample.poolWaterMask;
        shallowRimSum += gate * faceSample.poolShallowRimFactor;
        travertineRimSum += gate * faceSample.travertineRimMask;
        damCurtainSum += gate * faceSample.damCurtainWallMask;
        spillwaySum += gate * faceSample.spillwayWaterfallMask;
        splashSum += gate * faceSample.waterfallSplashMask;
        rimElevationSum += gate * faceSample.rimstoneLipElevationOffsetMeters;
        flutePhaseSum += gate * faceSample.flutePhase;
        poolToneSum += gate * faceSample.poolToneSeed;
        upslopeSum += gate * faceSample.effectiveUpslopeMeters;
        lateralRatioSum += gate * faceSample.lateralNormalizedDistance;
    }

    if (!(gateSum > 1.0e-6)) {
        return CarbonateCascadePointSample{};
    }
    const double inverseGateSum = 1.0 / gateSum;
    return CarbonateCascadePointSample{
        .reliefMeters = std::max(carbonateCascadeMinimumReliefMeters, reliefMetersSum * inverseGateSum),
        .cascadeFloorElevationOffsetMeters =
            std::max(carbonateCascadeMinimumReliefMeters, floorOffsetSum * inverseGateSum),
        .corridorInteriorMask = std::clamp(corridorMaskSum * inverseGateSum, 0.0, 1.0),
        .poolWaterMask = std::clamp(poolWaterSum * inverseGateSum, 0.0, 1.0),
        .poolShallowRimFactor = std::clamp(shallowRimSum * inverseGateSum, 0.0, 1.0),
        .travertineRimMask = std::clamp(travertineRimSum * inverseGateSum, 0.0, 1.0),
        .damCurtainWallMask = std::clamp(damCurtainSum * inverseGateSum, 0.0, 1.0),
        .spillwayWaterfallMask = std::clamp(spillwaySum * inverseGateSum, 0.0, 1.0),
        .waterfallSplashMask = std::clamp(splashSum * inverseGateSum, 0.0, 1.0),
        .rimstoneLipElevationOffsetMeters =
            std::max(carbonateCascadeMinimumReliefMeters, rimElevationSum * inverseGateSum),
        .flutePhase = std::clamp(flutePhaseSum * inverseGateSum, 0.0, 1.0),
        .poolToneSeed = std::clamp(poolToneSum * inverseGateSum, 0.0, 1.0),
        .effectiveUpslopeMeters = std::max(0.0, upslopeSum * inverseGateSum),
        .lateralNormalizedDistance = std::max(0.0, lateralRatioSum * inverseGateSum),
    };
}

[[nodiscard]] inline CarbonateCascadeMacroSample evaluateCarbonateCascadeMacroSample(
    const core::Vector3Double& queryPositionMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    const core::Vector3Double unitDirection = sanitizeUnitDirectionVector(
        core::finitePosition(queryPositionMeters) && core::computeVectorLength(queryPositionMeters) > 1.0
            ? queryPositionMeters
            : worldContext.unitDirection);
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const auto basis = buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4341534341444531ULL);
    const auto frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4341534341444532ULL);
    const CarbonateCascadePointSample center =
        evaluateCarbonateCascadePoint(unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);

    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(unitDirection, eastTangent, northTangent);
    const double probeStepMeters = std::clamp(0.40 * horizontalFilterWidthMeters, 0.85, 18.0);
    const double angularStepRadians = probeStepMeters / planetRadiusMeters;
    const core::Vector3Double eastDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(eastTangent, angularStepRadians)));
    const core::Vector3Double northDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(northTangent, angularStepRadians)));
    const double eastReliefMeters =
        evaluateCarbonateCascadePoint(eastDirection, worldContext, horizontalFilterWidthMeters, basis, frames)
            .reliefMeters;
    const double northReliefMeters =
        evaluateCarbonateCascadePoint(northDirection, worldContext, horizontalFilterWidthMeters, basis, frames)
            .reliefMeters;
    const double slopeGradient = std::hypot((eastReliefMeters - center.reliefMeters) / probeStepMeters,
                                            (northReliefMeters - center.reliefMeters) / probeStepMeters);

    return CarbonateCascadeMacroSample{
        .reliefMeters = center.reliefMeters,
        .cascadeFloorElevationOffsetMeters = center.cascadeFloorElevationOffsetMeters,
        .macroSlopeGradient = slopeGradient,
        .macroUpwardNormalCosine = 1.0 / std::sqrt(1.0 + slopeGradient * slopeGradient),
        .corridorInteriorMask = center.corridorInteriorMask,
        .poolWaterMask = center.poolWaterMask,
        .poolShallowRimFactor = center.poolShallowRimFactor,
        .travertineRimMask = center.travertineRimMask,
        .damCurtainWallMask = center.damCurtainWallMask,
        .spillwayWaterfallMask = center.spillwayWaterfallMask,
        .waterfallSplashMask = center.waterfallSplashMask,
        .rimstoneLipElevationOffsetMeters = center.rimstoneLipElevationOffsetMeters,
        .flutePhase = center.flutePhase,
        .poolToneSeed = center.poolToneSeed,
        .effectiveUpslopeMeters = center.effectiveUpslopeMeters,
        .lateralNormalizedDistance = center.lateralNormalizedDistance,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
