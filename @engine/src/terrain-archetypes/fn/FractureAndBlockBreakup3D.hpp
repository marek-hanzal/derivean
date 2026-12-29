#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalPlanetaryFrame.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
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
// planar V-slot crevices into brittle strata while leaving ductile beds intact.
[[nodiscard]] inline FractureBreakupSample fractureAndBlockBreakup3D(
    const core::Vector3Double& worldPositionMeters, double erodedSignedDistanceMeters,
    const StratigraphicWarpSample& warpSample, const StratigraphicHorizonSample& horizonSample,
    const PreparedGeologicalColumnStack& preparedColumn, const GeologicalStackRecipe& recipe,
    const ArchetypeLodContext& lodContext, bool suppressSignedDistanceCarving = false) noexcept {
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    constexpr double creviceWallSlope = 0.14;

    const double safeErodedSignedDistanceMeters = detail::sanitizeFiniteDouble(erodedSignedDistanceMeters, 0.0);
    const std::uint32_t jointSetCount = std::min(recipe.conjugateJointSetCount, 3U);
    const double fractureApertureMeters = detail::sanitizeNonNegativeDouble(recipe.fractureApertureMeters);
    if (jointSetCount == 0U || !(fractureApertureMeters > 1.0e-4)) {
        return FractureBreakupSample{
            .fracturedSignedDistanceMeters = safeErodedSignedDistanceMeters,
            .fractureProximity = 0.0f,
        };
    }

    const double threeDimensionalLodGate = detail::evaluateThreeDimensionalLodGate(lodContext);
    if (!(threeDimensionalLodGate > 1.0e-6)) {
        return FractureBreakupSample{
            .fracturedSignedDistanceMeters = safeErodedSignedDistanceMeters,
            .fractureProximity = 0.0f,
        };
    }

    const double effectiveBrittleness =
        std::clamp(static_cast<double>(horizonSample.layerBrittleness) +
                       0.25 * detail::sanitizeClampedUnitDouble(preparedColumn.effectiveBrittleDamage),
                   0.0, 1.0);
    const double breakupThreshold =
        std::clamp(detail::sanitizeFiniteDouble(recipe.brittleBreakupThreshold, 0.45), 0.05, 0.95);
    const double columnExposureGate =
        detail::sanitizeClampedUnitDouble(preparedColumn.localDifferentialCarvingGate) *
        (1.0 - detail::evaluateHermiteSmoothStep(
                   0.04, 0.28, detail::sanitizeClampedUnitDouble(preparedColumn.localSurfaceFluidMask)));
    const double brittleGate = detail::evaluateHermiteSmoothStep(
                                   breakupThreshold, std::min(1.0, breakupThreshold + 0.22), effectiveBrittleness) *
                               columnExposureGate;
    if (!(brittleGate > 1.0e-6)) {
        return FractureBreakupSample{
            .fracturedSignedDistanceMeters = safeErodedSignedDistanceMeters,
            .fractureProximity = 0.0f,
        };
    }

    const double clampedDipDegrees =
        std::clamp(detail::sanitizeFiniteDouble(recipe.jointDipAngleDegrees, 72.0), 30.0, 90.0);
    const double jointDipRadians = clampedDipDegrees * degreesToRadians;
    const double sineDip = std::sin(jointDipRadians);
    const double cosineDip = std::cos(jointDipRadians);

    const double fabricAlignmentFactor =
        std::clamp(detail::sanitizeClampedUnitDouble(preparedColumn.fabricAnisotropyStrength) *
                       std::clamp(detail::sanitizeNonNegativeDouble(recipe.fabricJointAlignmentStrength), 0.0, 1.5),
                   0.0, 1.0);
    const double conjugateAzimuthRadians = (30.0 - 12.0 * fabricAlignmentFactor) * degreesToRadians;
    const double cosineConjugateAzimuth = std::cos(conjugateAzimuthRadians);
    const double sineConjugateAzimuth = std::sin(conjugateAzimuthRadians);

    const std::array<double, 3U> verticalDipSigns{1.0, -1.0, 1.0};
    const core::Vector3Double warpedWorldPosition =
        core::addVectors(worldPositionMeters, core::scaleVector(warpSample.domainWarpWorldOffsetMeters, 0.55));
    const double radialLengthMeters =
        core::finitePosition(warpedWorldPosition) ? core::computeVectorLength(warpedWorldPosition) : 0.0;
    const double relativeElevationMeters =
        (radialLengthMeters - preparedColumn.planetRadiusMeters) - preparedColumn.baseMacroElevationMeters;
    const core::Vector3Double warpedSpherePosition =
        radialLengthMeters > 1.0
            ? core::scaleVector(warpedWorldPosition, preparedColumn.planetRadiusMeters / radialLengthMeters)
            : core::Vector3Double{0.0, 0.0, 0.0};

    // Pre-project warped sphere coordinates onto the hoisted column-constant dip/strike basis (zero per-voxel 13-axis
    // search; exact planar conjugate spacing across Band A, Band B, and unit tests).
    const std::size_t hoistedAxisCount =
        preparedColumn.constantDipAxisCount > 0U ? std::min<std::size_t>(preparedColumn.constantDipAxisCount, 3U) : 1U;
    std::array<double, 3U> hoistedDipMeters{};
    std::array<double, 3U> hoistedStrikeMeters{};
    std::array<double, 3U> hoistedWeights{1.0, 0.0, 0.0};
    for (std::size_t bindingIndex = 0U; bindingIndex < hoistedAxisCount; ++bindingIndex) {
        const core::Vector3Double& dipAxis = preparedColumn.constantDipAxisCount > 0U
                                                 ? preparedColumn.constantDipAxes[bindingIndex]
                                                 : preparedColumn.dipAxisUnit;
        const core::Vector3Double& strikeAxis = preparedColumn.constantDipAxisCount > 0U
                                                    ? preparedColumn.constantStrikeAxes[bindingIndex]
                                                    : preparedColumn.strikeAxisUnit;
        hoistedDipMeters[bindingIndex] = core::computeDotProduct(warpedSpherePosition, dipAxis);
        hoistedStrikeMeters[bindingIndex] = core::computeDotProduct(warpedSpherePosition, strikeAxis);
        hoistedWeights[bindingIndex] =
            preparedColumn.constantDipAxisCount > 0U ? preparedColumn.constantDipAxisWeights[bindingIndex] : 1.0;
    }

    // Ladeira & Price (1981): harder competent beds space joints wider while brittle damage densifies fracture spacing.
    const double competenceSpacingScale =
        (0.80 + 0.40 * detail::sanitizeClampedUnitDouble(static_cast<double>(horizonSample.layerHardness))) /
        (1.0 + 0.35 * detail::sanitizeClampedUnitDouble(preparedColumn.effectiveBrittleDamage));
    const double primarySpacingMeters =
        std::max(detail::sanitizeNonNegativeDouble(recipe.primaryJointSpacingMeters) * competenceSpacingScale, 0.50);
    const double secondarySpacingMeters =
        std::max(detail::sanitizeNonNegativeDouble(recipe.secondaryJointSpacingMeters) * competenceSpacingScale, 0.50);
    const double tertiarySpacingMeters = std::max(0.575 * (primarySpacingMeters + secondarySpacingMeters), 0.50);
    const std::array<double, 3U> jointSpacingsMeters{
        primarySpacingMeters,
        secondarySpacingMeters,
        tertiarySpacingMeters,
    };

    const double damageApertureAmplifier =
        0.85 + 0.55 * detail::sanitizeClampedUnitDouble(preparedColumn.effectiveBrittleDamage);
    const double baseHalfApertureMeters = 0.5 * fractureApertureMeters * damageApertureAmplifier * brittleGate;
    const double bevelMeters =
        std::clamp(detail::sanitizeNonNegativeDouble(recipe.sharpEdgeBevelMeters), 0.0, 0.35 * baseHalfApertureMeters);
    const double depthInsideSolidMeters = std::max(0.0, -safeErodedSignedDistanceMeters);

    double currentSignedDistanceMeters = safeErodedSignedDistanceMeters;
    double maximumFractureProximity =
        detail::sanitizeClampedUnitDouble(warpSample.faultPlaneProximity) * brittleGate * threeDimensionalLodGate;

    for (std::uint32_t jointSetIndex = 0U; jointSetIndex < jointSetCount; ++jointSetIndex) {
        const double spacingMeters = jointSpacingsMeters[jointSetIndex];
        const double jointNyquistGate =
            detail::evaluateWavelengthNyquistWeight(spacingMeters, lodContext.horizontalFilterWidthMeters) *
            threeDimensionalLodGate;
        if (!(jointNyquistGate > 1.0e-6)) {
            continue;
        }

        const double effectiveHalfApertureMeters = baseHalfApertureMeters * jointNyquistGate;
        const double maximumCreviceDepthMeters = effectiveHalfApertureMeters / creviceWallSlope;
        const std::uint64_t jointWarpSeed =
            preparedColumn.planetSeed ^ (0x4A4F494E5431ULL + static_cast<std::uint64_t>(jointSetIndex) * 0x9E3779B9ULL);
        const double jointPhaseOffset =
            2.0 * std::numbers::pi * detail::convertBitsToUnitDouble(detail::mixSplitMix64Bits(jointWarpSeed));
        const double domainWarpUndulationMeters =
            0.42 * core::computeDotProduct(warpSample.domainWarpWorldOffsetMeters, jointSetIndex == 2U
                                                                                       ? preparedColumn.dipAxisUnit
                                                                                       : preparedColumn.strikeAxisUnit);
        const double subtlePlaneUndulationMeters =
            domainWarpUndulationMeters +
            0.08 * spacingMeters *
                std::sin((warpSample.strikeCoordinateMeters * 0.37 + warpSample.stratigraphicHeightMeters * 0.29) /
                             std::max(spacingMeters, 1.0) +
                         jointPhaseOffset);

        const double depthRelevance =
            1.0 - detail::evaluateHermiteSmoothStep(1.2 * maximumCreviceDepthMeters, 2.6 * maximumCreviceDepthMeters,
                                                    depthInsideSolidMeters);
        const double proximityBandMeters = std::max(2.4 * effectiveHalfApertureMeters, 0.35);

        double accumulatedSlotDistance = 0.0;
        double weightedProximity = 0.0;
        for (std::size_t bindingIndex = 0U; bindingIndex < hoistedAxisCount; ++bindingIndex) {
            const double axisWeight = hoistedWeights[bindingIndex];
            if (!(axisWeight > 1.0e-6)) {
                continue;
            }
            const double dipCoordinateMeters = hoistedDipMeters[bindingIndex];
            const double strikeCoordinateMeters = hoistedStrikeMeters[bindingIndex];
            const double horizontalMeters =
                jointSetIndex == 0U
                    ? (dipCoordinateMeters * cosineConjugateAzimuth + strikeCoordinateMeters * sineConjugateAzimuth)
                    : (jointSetIndex == 1U ? (dipCoordinateMeters * cosineConjugateAzimuth -
                                              strikeCoordinateMeters * sineConjugateAzimuth)
                                           : strikeCoordinateMeters);
            const double planeCoordinateMeters = horizontalMeters * sineDip +
                                                 verticalDipSigns[jointSetIndex] * relativeElevationMeters * cosineDip +
                                                 subtlePlaneUndulationMeters;
            const double planeCycles = planeCoordinateMeters / spacingMeters;
            const double distanceToNearestPlaneMeters = std::abs(planeCycles - std::round(planeCycles)) * spacingMeters;
            accumulatedSlotDistance +=
                axisWeight * ((effectiveHalfApertureMeters - creviceWallSlope * depthInsideSolidMeters) -
                              distanceToNearestPlaneMeters);
            weightedProximity += axisWeight * (1.0 - detail::evaluateHermiteSmoothStep(0.0, proximityBandMeters,
                                                                                       distanceToNearestPlaneMeters));
        }

        if (!suppressSignedDistanceCarving) {
            currentSignedDistanceMeters = detail::evaluatePolynomialSmoothMaximum(currentSignedDistanceMeters,
                                                                                  accumulatedSlotDistance, bevelMeters);
        }
        const double setProximity = weightedProximity * depthRelevance * brittleGate * jointNyquistGate;
        maximumFractureProximity = std::max(maximumFractureProximity, setProximity);
    }

    return FractureBreakupSample{
        .fracturedSignedDistanceMeters = currentSignedDistanceMeters,
        .fractureProximity = static_cast<float>(std::clamp(maximumFractureProximity, 0.0, 1.0)),
    };
}

} // namespace derivean::engine::terrainArchetypes
