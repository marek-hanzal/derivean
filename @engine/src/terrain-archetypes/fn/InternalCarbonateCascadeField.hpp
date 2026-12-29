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
#include <glm/vec3.hpp>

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
    double fluidSurfaceElevationOffsetMeters = carbonateCascadeBaseFloorMeters;
    double fluidDepthMeters = 0.0;
    double flowVelocityMetersPerSecond = 0.0;
    double aerationFraction = 0.0;
    glm::vec3 downhillDirectionWorldUnit{0.0f, 0.0f, 0.0f};
    bool hasChannelWater = false;
};

struct CarbonateCascadeMacroSample {
    CarbonateCascadePointSample point{};
    double reliefMeters = carbonateCascadeBaseFloorMeters;
    double macroSlopeGradient = 0.0;
    double macroUpwardNormalCosine = 1.0;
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
    const std::array<std::array<std::size_t, 2U>, 3U> faceAxisIndices{{{1U, 2U}, {2U, 0U}, {0U, 1U}}};

    double gateSum = 0.0, reliefMetersSum = 0.0, floorOffsetSum = 0.0, corridorMaskSum = 0.0;
    double poolWaterSum = 0.0, shallowRimSum = 0.0, travertineRimSum = 0.0, damCurtainSum = 0.0;
    double spillwaySum = 0.0, splashSum = 0.0, rimElevationSum = 0.0, flutePhaseSum = 0.0;
    double poolToneSum = 0.0, upslopeSum = 0.0, lateralRatioSum = 0.0;
    double fluidElevationSum = 0.0, flowVelocitySum = 0.0, aerationSum = 0.0, channelWaterGateSum = 0.0;
    core::Vector3Double downhillWorldSum{0.0, 0.0, 0.0};

    for (std::size_t faceIndex = 0U; faceIndex < 3U; ++faceIndex) {
        const double gate = faceGates[faceIndex];
        if (!(gate > 1.0e-4)) {
            continue;
        }
        const CarbonateCascadeFaceSample faceSample = evaluateCarbonateCascadeFace(
            faceCoordinates[faceIndex][0U], faceCoordinates[faceIndex][1U], rotatedMacroPosition, rotatedMesoPosition,
            vigor, safeFilterWidthMeters, seed ^ (static_cast<std::uint64_t>(faceIndex + 1U) * 0x4341534346414331ULL));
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
        fluidElevationSum += gate * faceSample.fluidSurfaceElevationOffsetMeters;
        flowVelocitySum += gate * faceSample.flowVelocityMetersPerSecond;
        aerationSum += gate * faceSample.aerationFraction;
        if (faceSample.hasChannelWater) {
            channelWaterGateSum += gate;
        }
        const core::Vector3Double faceDownhillWorld =
            core::addVectors(core::scaleVector(basis[faceAxisIndices[faceIndex][0U]], faceSample.downhillFaceAcross),
                             core::scaleVector(basis[faceAxisIndices[faceIndex][1U]], faceSample.downhillFaceAlong));
        downhillWorldSum = core::addVectors(downhillWorldSum, core::scaleVector(faceDownhillWorld, gate));
    }

    if (!(gateSum > 1.0e-6)) {
        return CarbonateCascadePointSample{};
    }
    const double inverseGateSum = 1.0 / gateSum;
    const double resolvedReliefMeters = std::max(carbonateCascadeMinimumReliefMeters, reliefMetersSum * inverseGateSum);
    const double resolvedFluidElevationOffsetMeters = fluidElevationSum * inverseGateSum;
    const double resolvedDepthMeters = resolvedFluidElevationOffsetMeters - resolvedReliefMeters;
    const bool hasChannelWater = (channelWaterGateSum * inverseGateSum) > 0.35 && resolvedDepthMeters > 0.035;
    const core::Vector3Double radialComponent =
        core::scaleVector(unitDirection, core::computeDotProduct(downhillWorldSum, unitDirection));
    const core::Vector3Double tangentDownhill = core::subtractVectors(downhillWorldSum, radialComponent);
    const double tangentLength = core::computeVectorLength(tangentDownhill);
    const glm::vec3 downhillDirectionUnit =
        tangentLength > 1.0e-9 ? glm::vec3{static_cast<float>(tangentDownhill.coordinateX / tangentLength),
                                           static_cast<float>(tangentDownhill.coordinateY / tangentLength),
                                           static_cast<float>(tangentDownhill.coordinateZ / tangentLength)}
                               : glm::vec3{0.0f, 0.0f, 0.0f};
    return CarbonateCascadePointSample{
        .reliefMeters = resolvedReliefMeters,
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
        .fluidSurfaceElevationOffsetMeters = resolvedFluidElevationOffsetMeters,
        .fluidDepthMeters = hasChannelWater ? std::clamp(resolvedDepthMeters, 0.035, 1.85) : 0.0,
        .flowVelocityMetersPerSecond = std::max(0.0, flowVelocitySum * inverseGateSum),
        .aerationFraction = std::clamp(aerationSum * inverseGateSum, 0.0, 1.0),
        .downhillDirectionWorldUnit = downhillDirectionUnit,
        .hasChannelWater = hasChannelWater,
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
        .point = center,
        .reliefMeters = center.reliefMeters,
        .macroSlopeGradient = slopeGradient,
        .macroUpwardNormalCosine = 1.0 / std::sqrt(1.0 + slopeGradient * slopeGradient),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
