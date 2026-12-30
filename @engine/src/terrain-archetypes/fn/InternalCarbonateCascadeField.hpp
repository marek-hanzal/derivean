#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeProfile.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "terrain-archetypes/schema/CarbonateCascadePointSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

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
    const std::uint64_t seed = worldContext.planetSeed;
    const PlanetaryTriplanarFrame triplanarFrame = buildPlanetaryTriplanarFrame(unitDirection, worldContext, basis);
    const core::Vector3Double& sphereSurfaceMeters = triplanarFrame.sphereSurfaceMeters;
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double vigor = computeCarbonateCascadeVigor(worldContext);

    const core::Vector3Double rotatedMacroPosition = rotatePositionIntoAxisFrame(sphereSurfaceMeters, frames[0U]);
    const core::Vector3Double rotatedMesoPosition = rotatePositionIntoAxisFrame(sphereSurfaceMeters, frames[3U]);

    double gateSum = 0.0;
    double channelWaterGateSum = 0.0;
    CarbonateCascadePointSample blended{
        .reliefMeters = 0.0,
        .cascadeFloorElevationOffsetMeters = 0.0,
        .rimstoneLipElevationOffsetMeters = 0.0,
        .flutePhase = 0.0,
        .poolToneSeed = 0.0,
        .fluidSurfaceElevationOffsetMeters = 0.0,
    };
    core::Vector3Double downhillWorldSum{0.0, 0.0, 0.0};

    for (std::size_t faceIndex = 0U; faceIndex < 3U; ++faceIndex) {
        const double gate = triplanarFrame.faceGates[faceIndex];
        if (!(gate > 1.0e-4)) {
            continue;
        }
        const CarbonateCascadeFaceSample faceSample = evaluateCarbonateCascadeFace(
            triplanarFrame.faceCoordinates[faceIndex][0U], triplanarFrame.faceCoordinates[faceIndex][1U],
            rotatedMacroPosition, rotatedMesoPosition, vigor, safeFilterWidthMeters,
            seed ^ (static_cast<std::uint64_t>(faceIndex + 1U) * 0x4341534346414331ULL));
        const CarbonateCascadePointSample& facePoint = faceSample.point;
        gateSum += gate;
        blended.reliefMeters += gate * facePoint.reliefMeters;
        blended.cascadeFloorElevationOffsetMeters += gate * facePoint.cascadeFloorElevationOffsetMeters;
        blended.corridorInteriorMask += gate * facePoint.corridorInteriorMask;
        blended.poolWaterMask += gate * facePoint.poolWaterMask;
        blended.poolShallowRimFactor += gate * facePoint.poolShallowRimFactor;
        blended.travertineRimMask += gate * facePoint.travertineRimMask;
        blended.damCurtainWallMask += gate * facePoint.damCurtainWallMask;
        blended.spillwayWaterfallMask += gate * facePoint.spillwayWaterfallMask;
        blended.waterfallSplashMask += gate * facePoint.waterfallSplashMask;
        blended.rimstoneLipElevationOffsetMeters += gate * facePoint.rimstoneLipElevationOffsetMeters;
        blended.flutePhase += gate * facePoint.flutePhase;
        blended.poolToneSeed += gate * facePoint.poolToneSeed;
        blended.effectiveUpslopeMeters += gate * facePoint.effectiveUpslopeMeters;
        blended.lateralNormalizedDistance += gate * facePoint.lateralNormalizedDistance;
        blended.fluidSurfaceElevationOffsetMeters += gate * facePoint.fluidSurfaceElevationOffsetMeters;
        blended.flowVelocityMetersPerSecond += gate * facePoint.flowVelocityMetersPerSecond;
        blended.aerationFraction += gate * facePoint.aerationFraction;
        if (facePoint.hasChannelWater) {
            channelWaterGateSum += gate;
        }
        const core::Vector3Double faceDownhillWorld = liftFaceVectorToWorldSpace(
            basis, triplanarFrame, faceIndex, faceSample.downhillFaceAcross, faceSample.downhillFaceAlong);
        downhillWorldSum = core::addVectors(downhillWorldSum, core::scaleVector(faceDownhillWorld, gate));
    }

    if (!(gateSum > 1.0e-6)) {
        return CarbonateCascadePointSample{};
    }
    const double inverseGateSum = 1.0 / gateSum;
    const double resolvedReliefMeters =
        std::max(carbonateCascadeMinimumReliefMeters, blended.reliefMeters * inverseGateSum);
    const double resolvedFluidElevationOffsetMeters = blended.fluidSurfaceElevationOffsetMeters * inverseGateSum;
    const double resolvedDepthMeters = resolvedFluidElevationOffsetMeters - resolvedReliefMeters;
    const bool hasChannelWater = (channelWaterGateSum * inverseGateSum) > 0.35 && resolvedDepthMeters > 0.035;

    return CarbonateCascadePointSample{
        .reliefMeters = resolvedReliefMeters,
        .cascadeFloorElevationOffsetMeters =
            std::max(carbonateCascadeMinimumReliefMeters, blended.cascadeFloorElevationOffsetMeters * inverseGateSum),
        .corridorInteriorMask = std::clamp(blended.corridorInteriorMask * inverseGateSum, 0.0, 1.0),
        .poolWaterMask = std::clamp(blended.poolWaterMask * inverseGateSum, 0.0, 1.0),
        .poolShallowRimFactor = std::clamp(blended.poolShallowRimFactor * inverseGateSum, 0.0, 1.0),
        .travertineRimMask = std::clamp(blended.travertineRimMask * inverseGateSum, 0.0, 1.0),
        .damCurtainWallMask = std::clamp(blended.damCurtainWallMask * inverseGateSum, 0.0, 1.0),
        .spillwayWaterfallMask = std::clamp(blended.spillwayWaterfallMask * inverseGateSum, 0.0, 1.0),
        .waterfallSplashMask = std::clamp(blended.waterfallSplashMask * inverseGateSum, 0.0, 1.0),
        .rimstoneLipElevationOffsetMeters =
            std::max(carbonateCascadeMinimumReliefMeters, blended.rimstoneLipElevationOffsetMeters * inverseGateSum),
        .flutePhase = std::clamp(blended.flutePhase * inverseGateSum, 0.0, 1.0),
        .poolToneSeed = std::clamp(blended.poolToneSeed * inverseGateSum, 0.0, 1.0),
        .effectiveUpslopeMeters = std::max(0.0, blended.effectiveUpslopeMeters * inverseGateSum),
        .lateralNormalizedDistance = std::max(0.0, blended.lateralNormalizedDistance * inverseGateSum),
        .fluidSurfaceElevationOffsetMeters = resolvedFluidElevationOffsetMeters,
        .fluidDepthMeters = hasChannelWater ? std::clamp(resolvedDepthMeters, 0.035, 1.85) : 0.0,
        .flowVelocityMetersPerSecond = std::max(0.0, blended.flowVelocityMetersPerSecond * inverseGateSum),
        .aerationFraction = std::clamp(blended.aerationFraction * inverseGateSum, 0.0, 1.0),
        .downhillDirectionWorldUnit = projectWorldVectorToSurfaceTangentUnit(unitDirection, downhillWorldSum),
        .hasChannelWater = hasChannelWater,
    };
}

[[nodiscard]] inline CarbonateCascadeMacroSample evaluateCarbonateCascadeMacroSample(
    const core::Vector3Double& queryPositionMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    const core::Vector3Double unitDirection = resolveQuerySurfaceUnitDirection(queryPositionMeters, worldContext);
    const double planetRadiusMeters = resolveSafePlanetRadiusMeters(worldContext);
    const auto basis = buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4341534341444531ULL);
    const auto frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4341534341444532ULL);
    const CarbonateCascadePointSample center =
        evaluateCarbonateCascadePoint(unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
    const double probeStepMeters = std::clamp(0.40 * horizontalFilterWidthMeters, 0.85, 18.0);
    const MacroLandformSlopeSample slopeSample = evaluatePlanetaryMacroSlopeFromRelief(
        unitDirection, planetRadiusMeters, center.reliefMeters, probeStepMeters,
        [&](const core::Vector3Double& probeDirection) noexcept {
            return evaluateCarbonateCascadePoint(probeDirection, worldContext, horizontalFilterWidthMeters, basis,
                                                 frames)
                .reliefMeters;
        });

    return CarbonateCascadeMacroSample{
        .point = center,
        .reliefMeters = center.reliefMeters,
        .macroSlopeGradient = slopeSample.macroSlopeGradient,
        .macroUpwardNormalCosine = slopeSample.macroUpwardNormalCosine,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
