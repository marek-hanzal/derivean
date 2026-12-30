#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalConjugateJointEvaluation.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalPlanetaryFrame.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/FractureBreakupSample.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/StratigraphicHorizonSample.hpp"
#include "terrain-archetypes/schema/StratigraphicWarpSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Pass 4: Evaluates 2-3 oblique 3D conjugate joint/cleavage plane sets aligned to the column's tectonic fabric via
// constant planet-fixed axes (Ladeira & Price 1981; Peytavie et al. 2009; docs/credits.md) and carves QEF-friendly
// planar V-slot crevices into brittle strata while smoothly restoring exact bedrock SDF deep below crevice tips.
[[nodiscard]] inline FractureBreakupSample fractureAndBlockBreakup3DPrepared(
    const core::Vector3Double& worldPositionMeters, double radialLengthMeters, const core::Vector3Double& sphereMeters,
    double erodedSignedDistanceMeters, const StratigraphicWarpSample& warpSample,
    const StratigraphicHorizonSample& horizonSample, const PreparedGeologicalColumnStack& preparedColumn,
    const detail::PreparedGeologicalRecipeConstants& constants, const ArchetypeLodContext& lodContext,
    bool suppressSignedDistanceCarving = false,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants = nullptr, bool computeOptics = true,
    bool talusMayUseFractureProximity = true) noexcept {
    constexpr double creviceWallSlope = 0.14;
    constexpr double inverseCreviceWallSlope = 1.0 / creviceWallSlope;

    const double safeErodedSignedDistanceMeters = detail::sanitizeFiniteDouble(erodedSignedDistanceMeters, 0.0);
    if (constants.jointSetCount == 0U || !(constants.fractureApertureMeters > 1.0e-4) ||
        !(constants.threeDimensionalLodGate > 1.0e-6)) {
        return FractureBreakupSample{
            .fracturedSignedDistanceMeters = safeErodedSignedDistanceMeters,
            .fractureProximity = 0.0f,
        };
    }

    const double brittleDamage =
        columnInvariants != nullptr
            ? columnInvariants->brittleDamage
            : detail::sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.effectiveBrittleDamage));
    const double effectiveBrittleness =
        std::clamp(static_cast<double>(horizonSample.layerBrittleness) + 0.25 * brittleDamage, 0.0, 1.0);
    const double columnExposureGate =
        columnInvariants != nullptr
            ? columnInvariants->columnCarvingGate
            : detail::sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.localDifferentialCarvingGate)) *
                  (1.0 - detail::evaluateHermiteSmoothStep(0.04, 0.28,
                                                           detail::sanitizeClampedUnitDouble(static_cast<double>(
                                                               preparedColumn.localSurfaceFluidMask))));
    const double brittleGate =
        detail::evaluateHermiteSmoothStep(constants.breakupThreshold, std::min(1.0, constants.breakupThreshold + 0.22),
                                          effectiveBrittleness) *
        columnExposureGate;
    if (!(brittleGate > 1.0e-6)) {
        return FractureBreakupSample{
            .fracturedSignedDistanceMeters = safeErodedSignedDistanceMeters,
            .fractureProximity = 0.0f,
        };
    }

    const double damageApertureAmplifier =
        columnInvariants != nullptr ? columnInvariants->damageApertureAmplifier : (0.85 + 0.55 * brittleDamage);
    const double baseHalfApertureMeters =
        0.5 * constants.fractureApertureMeters * damageApertureAmplifier * brittleGate;
    const double bevelMeters = std::clamp(constants.sharpEdgeBevelMeters, 0.0, 0.35 * baseHalfApertureMeters);
    const double depthInsideSolidMeters = std::max(0.0, -safeErodedSignedDistanceMeters);
    double maximumFractureProximity = detail::sanitizeClampedUnitDouble(warpSample.faultPlaneProximity) * brittleGate *
                                      constants.threeDimensionalLodGate;

    // Exact early-outs: deep inside solid (depthRelevance == 0) or scalar-only air above aperture & Pass 5a talus band.
    const bool needFractureProximity = computeOptics || talusMayUseFractureProximity;
    const double upperBoundOuterCreviceDepth =
        2.6 * (baseHalfApertureMeters * constants.threeDimensionalLodGate * inverseCreviceWallSlope);
    const double scalarAirSkipFloorMeters =
        talusMayUseFractureProximity
            ? std::max(baseHalfApertureMeters * constants.threeDimensionalLodGate + bevelMeters,
                       constants.talusBudget > 1.0e-4 ? (1.15 * constants.talusBudget + 3.55) : 0.0)
            : (baseHalfApertureMeters * constants.threeDimensionalLodGate + bevelMeters);
    if (depthInsideSolidMeters >= upperBoundOuterCreviceDepth ||
        (!computeOptics && !suppressSignedDistanceCarving &&
         safeErodedSignedDistanceMeters >= scalarAirSkipFloorMeters)) {
        return FractureBreakupSample{
            .fracturedSignedDistanceMeters = safeErodedSignedDistanceMeters,
            .fractureProximity = static_cast<float>(std::clamp(maximumFractureProximity, 0.0, 1.0)),
        };
    }

    const detail::PreparedConjugateJointEvaluation preparedJoints = detail::prepareConjugateJointEvaluation(
        worldPositionMeters, radialLengthMeters, sphereMeters, depthInsideSolidMeters, brittleDamage,
        baseHalfApertureMeters, inverseCreviceWallSlope, warpSample, horizonSample, preparedColumn, constants,
        lodContext, columnInvariants);
    if (!preparedJoints.anyActiveJointSet) {
        return FractureBreakupSample{
            .fracturedSignedDistanceMeters = safeErodedSignedDistanceMeters,
            .fractureProximity = static_cast<float>(std::clamp(maximumFractureProximity, 0.0, 1.0)),
        };
    }

    constexpr std::array<double, 3U> verticalDipSigns{1.0, -1.0, 1.0};
    const double strikeWarpUndulation =
        0.42 * core::computeDotProduct(warpSample.domainWarpWorldOffsetMeters, preparedColumn.strikeAxisUnit);
    const double dipWarpUndulation =
        constants.jointSetCount > 2U
            ? 0.42 * core::computeDotProduct(warpSample.domainWarpWorldOffsetMeters, preparedColumn.dipAxisUnit)
            : 0.0;
    double currentSignedDistanceMeters = safeErodedSignedDistanceMeters;

    for (std::uint32_t jointSetIndex = 0U; jointSetIndex < constants.jointSetCount; ++jointSetIndex) {
        const double depthRelevance = preparedJoints.jointDepthRelevances[jointSetIndex];
        if (!(depthRelevance > 1.0e-7)) {
            continue;
        }
        const double spacingMeters = preparedJoints.jointSpacingsMeters[jointSetIndex];
        const double effectiveHalfApertureMeters = preparedJoints.jointEffectiveHalfApertures[jointSetIndex];
        const double subtlePlaneUndulationMeters = (jointSetIndex == 2U ? dipWarpUndulation : strikeWarpUndulation) +
                                                   0.08 * spacingMeters * preparedJoints.undulationSines[jointSetIndex];
        const double proximityBandMeters = std::max(2.4 * effectiveHalfApertureMeters, 0.35);
        const double slotTopDepth = effectiveHalfApertureMeters - creviceWallSlope * depthInsideSolidMeters;
        const double verticalTerm =
            verticalDipSigns[jointSetIndex] * preparedJoints.relativeElevationMeters * constants.cosineJointDip +
            subtlePlaneUndulationMeters;

        double accumulatedSlotDistance = 0.0;
        double weightedProximity = 0.0;
        const double inverseSpacing = 1.0 / spacingMeters;
        for (std::size_t bindingIndex = 0U; bindingIndex < preparedJoints.hoistedAxisCount; ++bindingIndex) {
            const double axisWeight = preparedJoints.hoistedWeights[bindingIndex];
            if (!(axisWeight > 1.0e-6)) {
                continue;
            }
            const double dipCoordinate = preparedJoints.hoistedDipMeters[bindingIndex];
            const double strikeCoordinate = preparedJoints.hoistedStrikeMeters[bindingIndex];
            const double horizontalMeters =
                jointSetIndex == 0U ? (dipCoordinate * preparedJoints.cosineConjugateAzimuth +
                                       strikeCoordinate * preparedJoints.sineConjugateAzimuth)
                                    : (jointSetIndex == 1U ? (dipCoordinate * preparedJoints.cosineConjugateAzimuth -
                                                              strikeCoordinate * preparedJoints.sineConjugateAzimuth)
                                                           : strikeCoordinate);
            const double planeCycles = (horizontalMeters * constants.sineJointDip + verticalTerm) * inverseSpacing;
            const double distanceToNearestPlaneMeters = std::abs(planeCycles - std::round(planeCycles)) * spacingMeters;
            accumulatedSlotDistance += axisWeight * (slotTopDepth - distanceToNearestPlaneMeters);
            if (needFractureProximity) {
                weightedProximity +=
                    axisWeight *
                    (1.0 - detail::evaluateHermiteSmoothStep(0.0, proximityBandMeters, distanceToNearestPlaneMeters));
            }
        }

        if (!suppressSignedDistanceCarving) {
            const double rawCarvedSignedDistance = detail::evaluatePolynomialSmoothMaximum(
                currentSignedDistanceMeters, accumulatedSlotDistance, bevelMeters);
            currentSignedDistanceMeters += (rawCarvedSignedDistance - currentSignedDistanceMeters) * depthRelevance;
        }
        if (needFractureProximity) {
            const double setProximity =
                weightedProximity * depthRelevance * brittleGate * preparedJoints.jointNyquistGates[jointSetIndex];
            maximumFractureProximity = std::max(maximumFractureProximity, setProximity);
        }
    }

    return FractureBreakupSample{
        .fracturedSignedDistanceMeters = currentSignedDistanceMeters,
        .fractureProximity = static_cast<float>(std::clamp(maximumFractureProximity, 0.0, 1.0)),
    };
}

} // namespace derivean::engine::terrainArchetypes
