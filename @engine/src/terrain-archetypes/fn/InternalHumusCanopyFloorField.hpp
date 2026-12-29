#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorProfile.hpp"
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

inline constexpr std::uint64_t humusCanopyFloorBasisSeedSalt = 0x48554D5553464C31ULL;
inline constexpr std::uint64_t humusCanopyFloorFrameSeedSalt = 0x48554D5553464C32ULL;

struct HumusCanopyFloorPointSample {
    double reliefMeters = humusCanopyFloorChannelFloorBaseMeters;
    double channelFloorElevationOffsetMeters = humusCanopyFloorChannelFloorBaseMeters;
    double gullyRimElevationOffsetMeters = humusCanopyFloorChannelFloorBaseMeters + 11.5;
    double streamWaterMask = 0.0;
    double streamShallowFactor = 0.0;
    double gravelBarMask = 0.0;
    double tributaryBedMask = 0.0;
    double cutBankWallMask = 0.0;
    double gullyBankZoneMask = 0.0;
    double outerBendMask = 0.0;
    double moundKnollMask = 0.0;
    double cradlePitMask = 0.0;
    double moundSlumpMask = 0.0;
    double ridgeHeightFactor = 0.0;
    double swaleMoistureMask = 0.0;
    double aspectCoolnessMask = 0.5;
    double lateralDistanceFromChannelMeters = 0.0;
    double fluidSurfaceElevationOffsetMeters = humusCanopyFloorChannelFloorBaseMeters;
    double fluidDepthMeters = 0.0;
    double flowVelocityMetersPerSecond = 0.0;
    double aerationFraction = 0.0;
    glm::vec3 downhillDirectionWorldUnit{0.0f, 0.0f, 0.0f};
    bool hasChannelWater = false;
};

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
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const std::uint64_t seed = worldContext.planetSeed;
    const core::Vector3Double sphereSurfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double vigor = computeHumusCanopyFloorVigor(worldContext);

    const core::Vector3Double rotatedMacroPosition = rotatePositionIntoAxisFrame(sphereSurfaceMeters, frames[0U]);
    const core::Vector3Double rotatedMesoPosition = rotatePositionIntoAxisFrame(sphereSurfaceMeters, frames[2U]);
    const core::Vector3Double rotatedDetailPosition = rotatePositionIntoAxisFrame(sphereSurfaceMeters, frames[4U]);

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

    double gateSum = 0.0;
    double reliefMetersSum = 0.0, channelFloorSum = 0.0, gullyRimSum = 0.0;
    double streamWaterSum = 0.0, streamShallowSum = 0.0, gravelBarSum = 0.0, tributaryBedSum = 0.0;
    double cutBankWallSum = 0.0, gullyBankZoneSum = 0.0, outerBendSum = 0.0;
    double moundKnollSum = 0.0, cradlePitSum = 0.0, moundSlumpSum = 0.0;
    double ridgeHeightSum = 0.0, swaleMoistureSum = 0.0, aspectCoolnessSum = 0.0, lateralDistanceSum = 0.0;
    double fluidElevationSum = 0.0, flowVelocitySum = 0.0, aerationSum = 0.0, channelWaterGateSum = 0.0;
    core::Vector3Double downhillWorldSum{0.0, 0.0, 0.0};

    for (std::size_t faceIndex = 0U; faceIndex < 3U; ++faceIndex) {
        const double gate = faceGates[faceIndex];
        if (!(gate > 1.0e-4)) {
            continue;
        }
        const HumusCanopyFloorFaceSample faceSample = evaluateHumusCanopyFloorFace(
            faceCoordinates[faceIndex][0U], faceCoordinates[faceIndex][1U], rotatedMacroPosition, rotatedMesoPosition,
            rotatedDetailPosition, vigor, safeFilterWidthMeters,
            seed ^ (static_cast<std::uint64_t>(faceIndex + 1U) * 0x48554D4641434531ULL));
        gateSum += gate;
        reliefMetersSum += gate * faceSample.reliefMeters;
        channelFloorSum += gate * faceSample.channelFloorElevationOffsetMeters;
        gullyRimSum += gate * faceSample.gullyRimElevationOffsetMeters;
        streamWaterSum += gate * faceSample.streamWaterMask;
        streamShallowSum += gate * faceSample.streamShallowFactor;
        gravelBarSum += gate * faceSample.gravelBarMask;
        tributaryBedSum += gate * faceSample.tributaryBedMask;
        cutBankWallSum += gate * faceSample.cutBankWallMask;
        gullyBankZoneSum += gate * faceSample.gullyBankZoneMask;
        outerBendSum += gate * faceSample.outerBendMask;
        moundKnollSum += gate * faceSample.moundKnollMask;
        cradlePitSum += gate * faceSample.cradlePitMask;
        moundSlumpSum += gate * faceSample.moundSlumpMask;
        ridgeHeightSum += gate * faceSample.ridgeHeightFactor;
        swaleMoistureSum += gate * faceSample.swaleMoistureMask;
        aspectCoolnessSum += gate * faceSample.aspectCoolnessMask;
        lateralDistanceSum += gate * faceSample.lateralDistanceFromChannelMeters;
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
        return HumusCanopyFloorPointSample{};
    }
    const double inverseGateSum = 1.0 / gateSum;
    const double resolvedReliefMeters = std::max(humusCanopyFloorMinimumReliefMeters, reliefMetersSum * inverseGateSum);
    const double resolvedFluidElevationOffsetMeters = fluidElevationSum * inverseGateSum;
    const double resolvedDepthMeters = resolvedFluidElevationOffsetMeters - resolvedReliefMeters;
    const bool hasChannelWater = (channelWaterGateSum * inverseGateSum) > 0.35 && resolvedDepthMeters > 0.03;
    const core::Vector3Double radialComponent =
        core::scaleVector(unitDirection, core::computeDotProduct(downhillWorldSum, unitDirection));
    const core::Vector3Double tangentDownhill = core::subtractVectors(downhillWorldSum, radialComponent);
    const double tangentLength = core::computeVectorLength(tangentDownhill);
    const glm::vec3 downhillDirectionUnit =
        tangentLength > 1.0e-9 ? glm::vec3{static_cast<float>(tangentDownhill.coordinateX / tangentLength),
                                           static_cast<float>(tangentDownhill.coordinateY / tangentLength),
                                           static_cast<float>(tangentDownhill.coordinateZ / tangentLength)}
                               : glm::vec3{0.0f, 0.0f, 0.0f};
    return HumusCanopyFloorPointSample{
        .reliefMeters = resolvedReliefMeters,
        .channelFloorElevationOffsetMeters =
            std::max(humusCanopyFloorMinimumReliefMeters, channelFloorSum * inverseGateSum),
        .gullyRimElevationOffsetMeters = std::max(humusCanopyFloorMinimumReliefMeters, gullyRimSum * inverseGateSum),
        .streamWaterMask = std::clamp(streamWaterSum * inverseGateSum, 0.0, 1.0),
        .streamShallowFactor = std::clamp(streamShallowSum * inverseGateSum, 0.0, 1.0),
        .gravelBarMask = std::clamp(gravelBarSum * inverseGateSum, 0.0, 1.0),
        .tributaryBedMask = std::clamp(tributaryBedSum * inverseGateSum, 0.0, 1.0),
        .cutBankWallMask = std::clamp(cutBankWallSum * inverseGateSum, 0.0, 1.0),
        .gullyBankZoneMask = std::clamp(gullyBankZoneSum * inverseGateSum, 0.0, 1.0),
        .outerBendMask = std::clamp(outerBendSum * inverseGateSum, 0.0, 1.0),
        .moundKnollMask = std::clamp(moundKnollSum * inverseGateSum, 0.0, 1.0),
        .cradlePitMask = std::clamp(cradlePitSum * inverseGateSum, 0.0, 1.0),
        .moundSlumpMask = std::clamp(moundSlumpSum * inverseGateSum, 0.0, 1.0),
        .ridgeHeightFactor = std::clamp(ridgeHeightSum * inverseGateSum, 0.0, 1.0),
        .swaleMoistureMask = std::clamp(swaleMoistureSum * inverseGateSum, 0.0, 1.0),
        .aspectCoolnessMask = std::clamp(aspectCoolnessSum * inverseGateSum, 0.0, 1.0),
        .lateralDistanceFromChannelMeters = std::max(0.0, lateralDistanceSum * inverseGateSum),
        .fluidSurfaceElevationOffsetMeters = resolvedFluidElevationOffsetMeters,
        .fluidDepthMeters = hasChannelWater ? std::clamp(resolvedDepthMeters, 0.03, 0.85) : 0.0,
        .flowVelocityMetersPerSecond = std::max(0.0, flowVelocitySum * inverseGateSum),
        .aerationFraction = std::clamp(aerationSum * inverseGateSum, 0.0, 1.0),
        .downhillDirectionWorldUnit = downhillDirectionUnit,
        .hasChannelWater = hasChannelWater,
    };
}

[[nodiscard]] inline HumusCanopyFloorMacroSample evaluateHumusCanopyFloorMacroSample(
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
    const auto basis = buildGlobalSeededRotationBasis(worldContext.planetSeed ^ humusCanopyFloorBasisSeedSalt);
    const auto frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ humusCanopyFloorFrameSeedSalt);
    const HumusCanopyFloorPointSample center =
        evaluateHumusCanopyFloorPoint(unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);

    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(unitDirection, eastTangent, northTangent);
    const double probeStepMeters = std::clamp(0.40 * horizontalFilterWidthMeters, 0.75, 16.0);
    const double angularStepRadians = probeStepMeters / planetRadiusMeters;
    const core::Vector3Double eastDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(eastTangent, angularStepRadians)));
    const core::Vector3Double northDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(northTangent, angularStepRadians)));
    const double eastReliefMeters =
        evaluateHumusCanopyFloorPoint(eastDirection, worldContext, horizontalFilterWidthMeters, basis, frames)
            .reliefMeters;
    const double northReliefMeters =
        evaluateHumusCanopyFloorPoint(northDirection, worldContext, horizontalFilterWidthMeters, basis, frames)
            .reliefMeters;
    const double slopeGradient = std::hypot((eastReliefMeters - center.reliefMeters) / probeStepMeters,
                                            (northReliefMeters - center.reliefMeters) / probeStepMeters);

    return HumusCanopyFloorMacroSample{
        .point = center,
        .macroSlopeGradient = slopeGradient,
        .macroUpwardNormalCosine = 1.0 / std::sqrt(1.0 + slopeGradient * slopeGradient),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
