// Cohesive owner (297 lines): Pass 4 conjugate 3D brittle fracture planes, Nyquist gating, and exact scalar/talus
// early-outs.
#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalHighwayMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalPlanetaryFrame.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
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
#include <numbers>

namespace derivean::engine::terrainArchetypes {

// Output of Pass 4 (FractureAndBlockBreakup3D): carved blocky 3D signed distance and active fracture proximity [0..1].
struct FractureBreakupSample {
    double fracturedSignedDistanceMeters = 0.0;
    float fractureProximity = 0.0f;

    bool operator==(const FractureBreakupSample&) const = default;
};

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
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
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

    // Exact early-outs:
    // (1) Deep inside solid beyond 2.6 * maximumCreviceDepthMeters, depthRelevance == 0 for every joint set.
    // (2) When !computeOptics (scalar SDF only) in air above BOTH (baseHalfAperture + bevel) AND Pass 5a talus outer
    //     band (since Pass 5a reads fractureProximity inside the talus band), Pass 4 has strictly 0.0 effect on SDF.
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

    double cosineConjugateAzimuth = 1.0;
    double sineConjugateAzimuth = 0.0;
    if (columnInvariants != nullptr) {
        cosineConjugateAzimuth = columnInvariants->cosineConjugateAzimuth;
        sineConjugateAzimuth = columnInvariants->sineConjugateAzimuth;
    } else {
        const double fabricAlignmentFactor =
            std::clamp(detail::sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.fabricAnisotropyStrength)) *
                           constants.fabricJointAlignmentStrength,
                       0.0, 1.0);
        const double conjugateAzimuthRadians = (30.0 - 12.0 * fabricAlignmentFactor) * degreesToRadians;
        cosineConjugateAzimuth = std::cos(conjugateAzimuthRadians);
        sineConjugateAzimuth = std::sin(conjugateAzimuthRadians);
    }

    const double competenceSpacingScale =
        (0.80 + 0.40 * detail::sanitizeClampedUnitDouble(static_cast<double>(horizonSample.layerHardness))) /
        (1.0 + 0.35 * brittleDamage);
    const double primarySpacingMeters = std::max(constants.primaryJointSpacingBase * competenceSpacingScale, 0.50);
    const double secondarySpacingMeters = std::max(constants.secondaryJointSpacingBase * competenceSpacingScale, 0.50);
    const double tertiarySpacingMeters = std::max(0.575 * (primarySpacingMeters + secondarySpacingMeters), 0.50);
    const std::array<double, 3U> jointSpacingsMeters{
        primarySpacingMeters,
        secondarySpacingMeters,
        tertiarySpacingMeters,
    };

    std::array<double, 3U> jointNyquistGates{};
    std::array<double, 3U> jointDepthRelevances{};
    std::array<double, 3U> jointEffectiveHalfApertures{};
    alignas(32) std::array<double, 4U> undulationAngles{};
    bool anyActiveJointSet = false;
    const double baseUndulationCoordinate =
        warpSample.strikeCoordinateMeters * 0.37 + warpSample.stratigraphicHeightMeters * 0.29;
    const double safeHorizontalFilterWidthMeters =
        detail::sanitizeNonNegativeDouble(lodContext.horizontalFilterWidthMeters);
    for (std::uint32_t jointSetIndex = 0U; jointSetIndex < constants.jointSetCount; ++jointSetIndex) {
        const double spacingMeters = jointSpacingsMeters[jointSetIndex];
        const double wavelengthNyquistWeight =
            safeHorizontalFilterWidthMeters <= 0.18 * spacingMeters
                ? 1.0
                : detail::evaluateWavelengthNyquistWeight(spacingMeters, safeHorizontalFilterWidthMeters);
        const double jointNyquistGate = wavelengthNyquistWeight * constants.threeDimensionalLodGate;
        if (!(jointNyquistGate > 1.0e-6)) {
            continue;
        }
        const double effectiveHalfApertureMeters = baseHalfApertureMeters * jointNyquistGate;
        const double maximumCreviceDepthMeters = effectiveHalfApertureMeters * inverseCreviceWallSlope;
        const double depthRelevance =
            1.0 - detail::evaluateHermiteSmoothStep(1.2 * maximumCreviceDepthMeters, 2.6 * maximumCreviceDepthMeters,
                                                    depthInsideSolidMeters);
        if (!(depthRelevance > 1.0e-7)) {
            continue;
        }
        jointNyquistGates[jointSetIndex] = jointNyquistGate;
        jointDepthRelevances[jointSetIndex] = depthRelevance;
        jointEffectiveHalfApertures[jointSetIndex] = effectiveHalfApertureMeters;
        const double jointPhaseOffset =
            columnInvariants != nullptr
                ? columnInvariants->jointPhaseOffsets[jointSetIndex]
                : 2.0 * std::numbers::pi *
                      detail::convertBitsToUnitDouble(detail::mixSplitMix64Bits(
                          preparedColumn.planetSeed ^
                          (0x4A4F494E5431ULL + static_cast<std::uint64_t>(jointSetIndex) * 0x9E3779B9ULL)));
        undulationAngles[jointSetIndex] = baseUndulationCoordinate / std::max(spacingMeters, 1.0) + jointPhaseOffset;
        anyActiveJointSet = true;
    }
    if (!anyActiveJointSet) {
        return FractureBreakupSample{
            .fracturedSignedDistanceMeters = safeErodedSignedDistanceMeters,
            .fractureProximity = static_cast<float>(std::clamp(maximumFractureProximity, 0.0, 1.0)),
        };
    }

    alignas(32) std::array<double, 4U> undulationSines{};
    if (constants.jointSetCount <= 2U) {
        detail::evaluatePairSineHighway(undulationAngles[0U], undulationAngles[1U], undulationSines[0U],
                                        undulationSines[1U]);
    } else {
        detail::evaluateQuadSineHighway(undulationAngles.data(), undulationSines.data());
    }

    const core::Vector3Double warpShift = core::scaleVector(warpSample.domainWarpWorldOffsetMeters, 0.55);
    double relativeElevationMeters = 0.0;
    core::Vector3Double warpedSpherePosition = sphereMeters;
    if (constants.hasAnyDomainWarp) {
        const core::Vector3Double warpedWorldPosition = core::addVectors(worldPositionMeters, warpShift);
        const double warpedRadialMeters =
            core::finitePosition(warpedWorldPosition) ? core::computeVectorLength(warpedWorldPosition) : 0.0;
        relativeElevationMeters =
            (warpedRadialMeters - preparedColumn.planetRadiusMeters) - preparedColumn.baseMacroElevationMeters;
        warpedSpherePosition =
            warpedRadialMeters > 1.0
                ? core::scaleVector(warpedWorldPosition, preparedColumn.planetRadiusMeters / warpedRadialMeters)
                : core::Vector3Double{0.0, 0.0, 0.0};
    } else {
        relativeElevationMeters =
            (radialLengthMeters - preparedColumn.planetRadiusMeters) - preparedColumn.baseMacroElevationMeters;
    }

    const bool hasHoistedAxes = preparedColumn.constantDipAxisCount > 0U;
    const std::size_t hoistedAxisCount =
        hasHoistedAxes ? std::min<std::size_t>(preparedColumn.constantDipAxisCount, 3U) : 1U;
    std::array<double, 3U> hoistedDipMeters{};
    std::array<double, 3U> hoistedStrikeMeters{};
    std::array<double, 3U> hoistedWeights{1.0, 0.0, 0.0};
    for (std::size_t bindingIndex = 0U; bindingIndex < hoistedAxisCount; ++bindingIndex) {
        const core::Vector3Double& dipAxis =
            hasHoistedAxes ? preparedColumn.constantDipAxes[bindingIndex] : preparedColumn.dipAxisUnit;
        const core::Vector3Double& strikeAxis =
            hasHoistedAxes ? preparedColumn.constantStrikeAxes[bindingIndex] : preparedColumn.strikeAxisUnit;
        hoistedDipMeters[bindingIndex] = core::computeDotProduct(warpedSpherePosition, dipAxis);
        hoistedStrikeMeters[bindingIndex] = core::computeDotProduct(warpedSpherePosition, strikeAxis);
        hoistedWeights[bindingIndex] = hasHoistedAxes ? preparedColumn.constantDipAxisWeights[bindingIndex] : 1.0;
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
        const double depthRelevance = jointDepthRelevances[jointSetIndex];
        if (!(depthRelevance > 1.0e-7)) {
            continue;
        }
        const double spacingMeters = jointSpacingsMeters[jointSetIndex];
        const double effectiveHalfApertureMeters = jointEffectiveHalfApertures[jointSetIndex];
        const double subtlePlaneUndulationMeters = (jointSetIndex == 2U ? dipWarpUndulation : strikeWarpUndulation) +
                                                   0.08 * spacingMeters * undulationSines[jointSetIndex];
        const double proximityBandMeters = std::max(2.4 * effectiveHalfApertureMeters, 0.35);
        const double slotTopDepth = effectiveHalfApertureMeters - creviceWallSlope * depthInsideSolidMeters;
        const double verticalTerm =
            verticalDipSigns[jointSetIndex] * relativeElevationMeters * constants.cosineJointDip +
            subtlePlaneUndulationMeters;

        double accumulatedSlotDistance = 0.0;
        double weightedProximity = 0.0;
        const double inverseSpacing = 1.0 / spacingMeters;
        for (std::size_t bindingIndex = 0U; bindingIndex < hoistedAxisCount; ++bindingIndex) {
            const double axisWeight = hoistedWeights[bindingIndex];
            if (!(axisWeight > 1.0e-6)) {
                continue;
            }
            const double dipCoordinate = hoistedDipMeters[bindingIndex];
            const double strikeCoordinate = hoistedStrikeMeters[bindingIndex];
            const double horizontalMeters =
                jointSetIndex == 0U
                    ? (dipCoordinate * cosineConjugateAzimuth + strikeCoordinate * sineConjugateAzimuth)
                    : (jointSetIndex == 1U
                           ? (dipCoordinate * cosineConjugateAzimuth - strikeCoordinate * sineConjugateAzimuth)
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
                weightedProximity * depthRelevance * brittleGate * jointNyquistGates[jointSetIndex];
            maximumFractureProximity = std::max(maximumFractureProximity, setProximity);
        }
    }

    return FractureBreakupSample{
        .fracturedSignedDistanceMeters = currentSignedDistanceMeters,
        .fractureProximity = static_cast<float>(std::clamp(maximumFractureProximity, 0.0, 1.0)),
    };
}

} // namespace derivean::engine::terrainArchetypes
