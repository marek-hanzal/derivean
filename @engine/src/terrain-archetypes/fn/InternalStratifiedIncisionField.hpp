#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionFlutes.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionProfile.hpp"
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

struct StratifiedIncisionPointSample {
    double reliefMeters = 0.0;
    double normalizedWallCoordinate = 1.0;
    double depthBelowCaprockMeters = 0.0;
    double caprockElevationOffsetMeters = 0.0;
    double channelFloorOffsetMeters = -585.0;
    double trunkNormalizedCoordinate = 1.0;
    double talusFanWeight = 0.0;
    double verticalFluteMask = 0.0;
};

struct StratifiedIncisionMacroSample {
    double reliefMeters = 0.0;
    double macroSlopeGradient = 0.0;
    double macroUpwardNormalCosine = 1.0;
    double normalizedWallCoordinate = 1.0;
    double depthBelowCaprockMeters = 0.0;
    double caprockElevationOffsetMeters = 0.0;
    double channelFloorOffsetMeters = -585.0;
    double trunkNormalizedCoordinate = 1.0;
    double talusFanWeight = 0.0;
    double verticalFluteMask = 0.0;
};

[[nodiscard]] inline StratifiedIncisionPointSample evaluateStratifiedIncisionPoint(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters, const std::array<core::Vector3Double, 3U>& basis,
    const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames) noexcept {
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const std::uint64_t seed = worldContext.planetSeed;
    const core::Vector3Double sphereSurfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);

    const double coordinateZero = core::computeDotProduct(sphereSurfaceMeters, basis[0U]);
    const double coordinateOne = core::computeDotProduct(sphereSurfaceMeters, basis[1U]);
    const double coordinateTwo = core::computeDotProduct(sphereSurfaceMeters, basis[2U]);
    const double absoluteDirectionZero = std::abs(core::computeDotProduct(unitDirection, basis[0U]));
    const double absoluteDirectionOne = std::abs(core::computeDotProduct(unitDirection, basis[1U]));
    const double absoluteDirectionTwo = std::abs(core::computeDotProduct(unitDirection, basis[2U]));
    const double dominantAbsoluteProjection =
        std::max({absoluteDirectionZero, absoluteDirectionOne, absoluteDirectionTwo});

    const std::array<double, 3U> faceGates{{
        evaluateHermiteSmoothStep(dominantAbsoluteProjection - 0.14, dominantAbsoluteProjection - 0.02,
                                  absoluteDirectionZero),
        evaluateHermiteSmoothStep(dominantAbsoluteProjection - 0.14, dominantAbsoluteProjection - 0.02,
                                  absoluteDirectionOne),
        evaluateHermiteSmoothStep(dominantAbsoluteProjection - 0.14, dominantAbsoluteProjection - 0.02,
                                  absoluteDirectionTwo),
    }};
    const std::array<std::array<double, 2U>, 3U> faceCoordinates{{
        {coordinateOne, coordinateTwo},
        {coordinateTwo, coordinateZero},
        {coordinateZero, coordinateOne},
    }};

    double combinedWall = 2.0;
    double trunkWall = 2.0;
    for (std::size_t faceIndex = 0U; faceIndex < 3U; ++faceIndex) {
        if (!(faceGates[faceIndex] > 1.0e-4)) {
            continue;
        }
        const StratifiedFaceIncisionSample faceSample = evaluateStratifiedIncisionFace(
            faceCoordinates[faceIndex][0U], faceCoordinates[faceIndex][1U], sphereSurfaceMeters,
            horizontalFilterWidthMeters, seed ^ (static_cast<std::uint64_t>(faceIndex + 1U) * 0x517CC1B727220A95ULL));
        const double fadeLift = 2.2 * (1.0 - faceGates[faceIndex]);
        combinedWall =
            evaluatePolynomialSmoothMinimum(combinedWall, faceSample.combinedWallCoordinate + fadeLift, 0.12);
        trunkWall = evaluatePolynomialSmoothMinimum(trunkWall, faceSample.trunkWallCoordinate + fadeLift, 0.12);
    }

    const double vigor = computeStratifiedIncisionVigor(worldContext);
    const StratifiedIncisionWallSculptSample wallSculpt = evaluateStratifiedIncisionWallSculpting(
        sphereSurfaceMeters, combinedWall, vigor, horizontalFilterWidthMeters, frames, seed);
    const double flutedWallCoordinate = std::clamp(combinedWall + wallSculpt.wallCoordinateDelta, 0.0, 1.5);

    const double totalIncisionDepthMeters = 585.0 * vigor;
    const double stepCrispness = evaluateWavelengthNyquistWeight(150.0, horizontalFilterWidthMeters);
    const double incisionDepthMeters =
        evaluateStratifiedDifferentialErosionDepthMeters(flutedWallCoordinate, stepCrispness, totalIncisionDepthMeters);

    // Gentle flat-topped caprock tableland undulation (+-10 m) plus subtle weathered desert rimrock cuesta steps
    // (long-wavelength Nyquist gating keeps Band A -> Band B flat tableland seams 100% watertight at aerial altitudes).
    const double caprockUndulationMeters =
        8.5 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 3'400.0, seed ^ 0x504C415431ULL) +
        3.2 * evaluateWavelengthNyquistWeight(620.0, horizontalFilterWidthMeters) *
            evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 620.0, seed ^ 0x504C415432ULL);
    const double plateauTopMask = evaluateHermiteSmoothStep(0.88, 0.95, flutedWallCoordinate);
    const double caprockStepWave =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 1'100.0, seed ^ 0x435545535441ULL);
    const double subtleCuestaBenchMeters = 7.0 * plateauTopMask *
                                           evaluateWavelengthNyquistWeight(520.0, horizontalFilterWidthMeters) *
                                           (evaluateHermiteSmoothStep(0.20, 0.42, caprockStepWave) - 0.35);
    const double slabMicroReliefMeters =
        0.9 * plateauTopMask * evaluateWavelengthNyquistWeight(220.0, horizontalFilterWidthMeters) *
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 220.0, seed ^ 0x534C414231ULL);
    // Anchor the incised basal channel floor at baseElevation (0 m) and elevate the flat caprock tableland to
    // +totalIncisionDepthMeters so base-heightfield horizon clipmaps never cast a false shadow roof into the gorge.
    const double caprockTopOffsetMeters = totalIncisionDepthMeters + caprockUndulationMeters;
    const double reliefMeters = caprockTopOffsetMeters + subtleCuestaBenchMeters + slabMicroReliefMeters -
                                incisionDepthMeters + wallSculpt.talusFanDepositMeters;

    return StratifiedIncisionPointSample{
        .reliefMeters = reliefMeters,
        .normalizedWallCoordinate = std::clamp(flutedWallCoordinate, 0.0, 1.0),
        .depthBelowCaprockMeters = std::max(0.0, caprockTopOffsetMeters - reliefMeters),
        .caprockElevationOffsetMeters = caprockTopOffsetMeters,
        .channelFloorOffsetMeters = caprockUndulationMeters,
        .trunkNormalizedCoordinate = std::clamp(trunkWall, 0.0, 1.0),
        .talusFanWeight = wallSculpt.talusFanWeight,
        .verticalFluteMask = wallSculpt.verticalFluteMask,
    };
}

[[nodiscard]] inline StratifiedIncisionMacroSample evaluateStratifiedIncisionMacroSample(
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
    const auto basis = buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x5354524154494631ULL);
    const auto frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x5354524154494632ULL);
    const StratifiedIncisionPointSample center =
        evaluateStratifiedIncisionPoint(unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);

    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(unitDirection, eastTangent, northTangent);
    const double probeStepMeters = std::clamp(0.5 * horizontalFilterWidthMeters, 2.0, 26.0);
    const double angularStepRadians = probeStepMeters / planetRadiusMeters;
    const core::Vector3Double eastDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(eastTangent, angularStepRadians)));
    const core::Vector3Double northDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(northTangent, angularStepRadians)));
    const double eastReliefMeters =
        evaluateStratifiedIncisionPoint(eastDirection, worldContext, horizontalFilterWidthMeters, basis, frames)
            .reliefMeters;
    const double northReliefMeters =
        evaluateStratifiedIncisionPoint(northDirection, worldContext, horizontalFilterWidthMeters, basis, frames)
            .reliefMeters;
    const double slopeGradient = std::hypot((eastReliefMeters - center.reliefMeters) / probeStepMeters,
                                            (northReliefMeters - center.reliefMeters) / probeStepMeters);

    return StratifiedIncisionMacroSample{
        .reliefMeters = center.reliefMeters,
        .macroSlopeGradient = slopeGradient,
        .macroUpwardNormalCosine = 1.0 / std::sqrt(1.0 + slopeGradient * slopeGradient),
        .normalizedWallCoordinate = center.normalizedWallCoordinate,
        .depthBelowCaprockMeters = center.depthBelowCaprockMeters,
        .caprockElevationOffsetMeters = center.caprockElevationOffsetMeters,
        .channelFloorOffsetMeters = center.channelFloorOffsetMeters,
        .trunkNormalizedCoordinate = center.trunkNormalizedCoordinate,
        .talusFanWeight = center.talusFanWeight,
        .verticalFluteMask = center.verticalFluteMask,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
