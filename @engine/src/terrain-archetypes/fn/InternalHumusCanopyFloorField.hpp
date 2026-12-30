#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorProfile.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "terrain-archetypes/schema/HumusCanopyFloorPointSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr std::uint64_t humusCanopyFloorBasisSeedSalt = 0x48554D5553464C31ULL;
inline constexpr std::uint64_t humusCanopyFloorFrameSeedSalt = 0x48554D5553464C32ULL;

struct HumusCanopyFloorMacroSample {
    HumusCanopyFloorPointSample point{};
    double macroSlopeGradient = 0.0;
    double macroUpwardNormalCosine = 1.0;
};

// Sphere-safe triplanar evaluation of rolling humus-mantled hills, incised meandering drainage channels with dendritic
// tributary swales, and asymmetric pit-and-mound micro-topography across Band A, Band B, and Band C (zero polar
// stretch; lowest channel floor anchored strictly >= +6.8 m above base elevation).
[[nodiscard]] inline HumusCanopyFloorPointSample evaluateHumusCanopyFloorPoint(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters, const std::array<core::Vector3Double, 3U>& basis,
    const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames) noexcept {
    const std::uint64_t seed = worldContext.planetSeed;
    const PlanetaryTriplanarFrame triplanarFrame = buildPlanetaryTriplanarFrame(unitDirection, worldContext, basis);
    const core::Vector3Double& sphereSurfaceMeters = triplanarFrame.sphereSurfaceMeters;
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double vigor = computeHumusCanopyFloorVigor(worldContext);

    const core::Vector3Double rotatedMacroPosition = rotatePositionIntoAxisFrame(sphereSurfaceMeters, frames[0U]);
    const core::Vector3Double rotatedMesoPosition = rotatePositionIntoAxisFrame(sphereSurfaceMeters, frames[2U]);
    const core::Vector3Double rotatedDetailPosition = rotatePositionIntoAxisFrame(sphereSurfaceMeters, frames[4U]);

    double gateSum = 0.0;
    double channelWaterGateSum = 0.0;
    HumusCanopyFloorPointSample weighted{
        .reliefMeters = 0.0,
        .channelFloorElevationOffsetMeters = 0.0,
        .gullyRimElevationOffsetMeters = 0.0,
        .aspectCoolnessMask = 0.0,
        .fluidSurfaceElevationOffsetMeters = 0.0,
    };
    core::Vector3Double downhillWorldSum{0.0, 0.0, 0.0};

    for (std::size_t faceIndex = 0U; faceIndex < 3U; ++faceIndex) {
        const double gate = triplanarFrame.faceGates[faceIndex];
        if (!(gate > 1.0e-4)) {
            continue;
        }
        const HumusCanopyFloorFaceSample faceSample = evaluateHumusCanopyFloorFace(
            triplanarFrame.faceCoordinates[faceIndex][0U], triplanarFrame.faceCoordinates[faceIndex][1U],
            rotatedMacroPosition, rotatedMesoPosition, rotatedDetailPosition, vigor, safeFilterWidthMeters,
            seed ^ (static_cast<std::uint64_t>(faceIndex + 1U) * 0x48554D4641434531ULL));
        const HumusCanopyFloorPointSample& facePoint = faceSample.point;
        gateSum += gate;
        weighted.reliefMeters += gate * facePoint.reliefMeters;
        weighted.channelFloorElevationOffsetMeters += gate * facePoint.channelFloorElevationOffsetMeters;
        weighted.gullyRimElevationOffsetMeters += gate * facePoint.gullyRimElevationOffsetMeters;
        weighted.streamWaterMask += gate * facePoint.streamWaterMask;
        weighted.streamShallowFactor += gate * facePoint.streamShallowFactor;
        weighted.gravelBarMask += gate * facePoint.gravelBarMask;
        weighted.tributaryBedMask += gate * facePoint.tributaryBedMask;
        weighted.cutBankWallMask += gate * facePoint.cutBankWallMask;
        weighted.gullyBankZoneMask += gate * facePoint.gullyBankZoneMask;
        weighted.outerBendMask += gate * facePoint.outerBendMask;
        weighted.moundKnollMask += gate * facePoint.moundKnollMask;
        weighted.cradlePitMask += gate * facePoint.cradlePitMask;
        weighted.moundSlumpMask += gate * facePoint.moundSlumpMask;
        weighted.ridgeHeightFactor += gate * facePoint.ridgeHeightFactor;
        weighted.swaleMoistureMask += gate * facePoint.swaleMoistureMask;
        weighted.aspectCoolnessMask += gate * facePoint.aspectCoolnessMask;
        weighted.lateralDistanceFromChannelMeters += gate * facePoint.lateralDistanceFromChannelMeters;
        weighted.fluidSurfaceElevationOffsetMeters += gate * facePoint.fluidSurfaceElevationOffsetMeters;
        weighted.flowVelocityMetersPerSecond += gate * facePoint.flowVelocityMetersPerSecond;
        weighted.aerationFraction += gate * facePoint.aerationFraction;
        if (facePoint.hasChannelWater) {
            channelWaterGateSum += gate;
        }
        const core::Vector3Double faceDownhillWorld = liftFaceVectorToWorldSpace(
            basis, triplanarFrame, faceIndex, faceSample.downhillFaceAcross, faceSample.downhillFaceAlong);
        downhillWorldSum = core::addVectors(downhillWorldSum, core::scaleVector(faceDownhillWorld, gate));
    }

    if (!(gateSum > 1.0e-6)) {
        return HumusCanopyFloorPointSample{};
    }
    const double inverseGateSum = 1.0 / gateSum;
    const double resolvedReliefMeters =
        std::max(humusCanopyFloorMinimumReliefMeters, weighted.reliefMeters * inverseGateSum);
    const double resolvedFluidElevationOffsetMeters = weighted.fluidSurfaceElevationOffsetMeters * inverseGateSum;
    const double resolvedDepthMeters = resolvedFluidElevationOffsetMeters - resolvedReliefMeters;
    const bool hasChannelWater = (channelWaterGateSum * inverseGateSum) > 0.35 && resolvedDepthMeters > 0.03;

    return HumusCanopyFloorPointSample{
        .reliefMeters = resolvedReliefMeters,
        .channelFloorElevationOffsetMeters =
            std::max(humusCanopyFloorMinimumReliefMeters, weighted.channelFloorElevationOffsetMeters * inverseGateSum),
        .gullyRimElevationOffsetMeters =
            std::max(humusCanopyFloorMinimumReliefMeters, weighted.gullyRimElevationOffsetMeters * inverseGateSum),
        .streamWaterMask = std::clamp(weighted.streamWaterMask * inverseGateSum, 0.0, 1.0),
        .streamShallowFactor = std::clamp(weighted.streamShallowFactor * inverseGateSum, 0.0, 1.0),
        .gravelBarMask = std::clamp(weighted.gravelBarMask * inverseGateSum, 0.0, 1.0),
        .tributaryBedMask = std::clamp(weighted.tributaryBedMask * inverseGateSum, 0.0, 1.0),
        .cutBankWallMask = std::clamp(weighted.cutBankWallMask * inverseGateSum, 0.0, 1.0),
        .gullyBankZoneMask = std::clamp(weighted.gullyBankZoneMask * inverseGateSum, 0.0, 1.0),
        .outerBendMask = std::clamp(weighted.outerBendMask * inverseGateSum, 0.0, 1.0),
        .moundKnollMask = std::clamp(weighted.moundKnollMask * inverseGateSum, 0.0, 1.0),
        .cradlePitMask = std::clamp(weighted.cradlePitMask * inverseGateSum, 0.0, 1.0),
        .moundSlumpMask = std::clamp(weighted.moundSlumpMask * inverseGateSum, 0.0, 1.0),
        .ridgeHeightFactor = std::clamp(weighted.ridgeHeightFactor * inverseGateSum, 0.0, 1.0),
        .swaleMoistureMask = std::clamp(weighted.swaleMoistureMask * inverseGateSum, 0.0, 1.0),
        .aspectCoolnessMask = std::clamp(weighted.aspectCoolnessMask * inverseGateSum, 0.0, 1.0),
        .lateralDistanceFromChannelMeters = std::max(0.0, weighted.lateralDistanceFromChannelMeters * inverseGateSum),
        .fluidSurfaceElevationOffsetMeters = resolvedFluidElevationOffsetMeters,
        .fluidDepthMeters = hasChannelWater ? std::clamp(resolvedDepthMeters, 0.03, 0.85) : 0.0,
        .flowVelocityMetersPerSecond = std::max(0.0, weighted.flowVelocityMetersPerSecond * inverseGateSum),
        .aerationFraction = std::clamp(weighted.aerationFraction * inverseGateSum, 0.0, 1.0),
        .downhillDirectionWorldUnit = projectWorldVectorToSurfaceTangentUnit(unitDirection, downhillWorldSum),
        .hasChannelWater = hasChannelWater,
    };
}

[[nodiscard]] inline HumusCanopyFloorMacroSample evaluateHumusCanopyFloorMacroSample(
    const core::Vector3Double& queryPositionMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    const core::Vector3Double unitDirection = resolveQuerySurfaceUnitDirection(queryPositionMeters, worldContext);
    const double planetRadiusMeters = resolveSafePlanetRadiusMeters(worldContext);
    const auto basis = buildGlobalSeededRotationBasis(worldContext.planetSeed ^ humusCanopyFloorBasisSeedSalt);
    const auto frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ humusCanopyFloorFrameSeedSalt);
    const HumusCanopyFloorPointSample center =
        evaluateHumusCanopyFloorPoint(unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
    const double probeStepMeters = std::clamp(0.40 * horizontalFilterWidthMeters, 0.75, 16.0);
    const MacroLandformSlopeSample slopeSample = evaluatePlanetaryMacroSlopeFromRelief(
        unitDirection, planetRadiusMeters, center.reliefMeters, probeStepMeters,
        [&](const core::Vector3Double& probeDirection) noexcept {
            return evaluateHumusCanopyFloorPoint(probeDirection, worldContext, horizontalFilterWidthMeters, basis,
                                                 frames)
                .reliefMeters;
        });

    return HumusCanopyFloorMacroSample{
        .point = center,
        .macroSlopeGradient = slopeSample.macroSlopeGradient,
        .macroUpwardNormalCosine = slopeSample.macroUpwardNormalCosine,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
