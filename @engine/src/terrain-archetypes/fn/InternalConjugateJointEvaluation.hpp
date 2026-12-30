#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalHighwayMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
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

namespace derivean::engine::terrainArchetypes::detail {

struct PreparedConjugateJointEvaluation {
    std::array<double, 3U> jointSpacingsMeters{};
    std::array<double, 3U> jointNyquistGates{};
    std::array<double, 3U> jointDepthRelevances{};
    std::array<double, 3U> jointEffectiveHalfApertures{};
    alignas(32) std::array<double, 4U> undulationSines{};
    double cosineConjugateAzimuth = 1.0;
    double sineConjugateAzimuth = 0.0;
    double relativeElevationMeters = 0.0;
    std::size_t hoistedAxisCount = 1U;
    std::array<double, 3U> hoistedDipMeters{};
    std::array<double, 3U> hoistedStrikeMeters{};
    std::array<double, 3U> hoistedWeights{1.0, 0.0, 0.0};
    bool anyActiveJointSet = false;
};

// Pure Pass-4 preparation helper: computes per-set Nyquist/depth gating, Highway sine undulation, and warped hoisted
// planetary axis projections for conjugate brittle fracture plane carving.
[[nodiscard]] inline PreparedConjugateJointEvaluation prepareConjugateJointEvaluation(
    const core::Vector3Double& worldPositionMeters, double radialLengthMeters, const core::Vector3Double& sphereMeters,
    double depthInsideSolidMeters, double brittleDamage, double baseHalfApertureMeters, double inverseCreviceWallSlope,
    const StratigraphicWarpSample& warpSample, const StratigraphicHorizonSample& horizonSample,
    const PreparedGeologicalColumnStack& preparedColumn, const PreparedGeologicalRecipeConstants& constants,
    const ArchetypeLodContext& lodContext, const PreparedColumnVolumeStackInvariants* columnInvariants) noexcept {
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    PreparedConjugateJointEvaluation prepared{};

    if (columnInvariants != nullptr) {
        prepared.cosineConjugateAzimuth = columnInvariants->cosineConjugateAzimuth;
        prepared.sineConjugateAzimuth = columnInvariants->sineConjugateAzimuth;
    } else {
        const double fabricAlignmentFactor =
            std::clamp(sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.fabricAnisotropyStrength)) *
                           constants.fabricJointAlignmentStrength,
                       0.0, 1.0);
        const double conjugateAzimuthRadians = (30.0 - 12.0 * fabricAlignmentFactor) * degreesToRadians;
        prepared.cosineConjugateAzimuth = std::cos(conjugateAzimuthRadians);
        prepared.sineConjugateAzimuth = std::sin(conjugateAzimuthRadians);
    }

    const double competenceSpacingScale =
        (0.80 + 0.40 * sanitizeClampedUnitDouble(static_cast<double>(horizonSample.layerHardness))) /
        (1.0 + 0.35 * brittleDamage);
    const double primarySpacingMeters = std::max(constants.primaryJointSpacingBase * competenceSpacingScale, 0.50);
    const double secondarySpacingMeters = std::max(constants.secondaryJointSpacingBase * competenceSpacingScale, 0.50);
    const double tertiarySpacingMeters = std::max(0.575 * (primarySpacingMeters + secondarySpacingMeters), 0.50);
    prepared.jointSpacingsMeters = {primarySpacingMeters, secondarySpacingMeters, tertiarySpacingMeters};

    alignas(32) std::array<double, 4U> undulationAngles{};
    const double baseUndulationCoordinate =
        warpSample.strikeCoordinateMeters * 0.37 + warpSample.stratigraphicHeightMeters * 0.29;
    const double safeHorizontalFilterWidthMeters = sanitizeNonNegativeDouble(lodContext.horizontalFilterWidthMeters);
    for (std::uint32_t jointSetIndex = 0U; jointSetIndex < constants.jointSetCount; ++jointSetIndex) {
        const double spacingMeters = prepared.jointSpacingsMeters[jointSetIndex];
        const double wavelengthNyquistWeight =
            safeHorizontalFilterWidthMeters <= 0.18 * spacingMeters
                ? 1.0
                : evaluateWavelengthNyquistWeight(spacingMeters, safeHorizontalFilterWidthMeters);
        const double jointNyquistGate = wavelengthNyquistWeight * constants.threeDimensionalLodGate;
        if (!(jointNyquistGate > 1.0e-6)) {
            continue;
        }
        const double effectiveHalfApertureMeters = baseHalfApertureMeters * jointNyquistGate;
        const double maximumCreviceDepthMeters = effectiveHalfApertureMeters * inverseCreviceWallSlope;
        const double depthRelevance =
            1.0 - evaluateHermiteSmoothStep(1.2 * maximumCreviceDepthMeters, 2.6 * maximumCreviceDepthMeters,
                                            depthInsideSolidMeters);
        if (!(depthRelevance > 1.0e-7)) {
            continue;
        }
        prepared.jointNyquistGates[jointSetIndex] = jointNyquistGate;
        prepared.jointDepthRelevances[jointSetIndex] = depthRelevance;
        prepared.jointEffectiveHalfApertures[jointSetIndex] = effectiveHalfApertureMeters;
        const double jointPhaseOffset =
            columnInvariants != nullptr
                ? columnInvariants->jointPhaseOffsets[jointSetIndex]
                : 2.0 * std::numbers::pi *
                      convertBitsToUnitDouble(mixSplitMix64Bits(
                          preparedColumn.planetSeed ^
                          (0x4A4F494E5431ULL + static_cast<std::uint64_t>(jointSetIndex) * 0x9E3779B9ULL)));
        undulationAngles[jointSetIndex] = baseUndulationCoordinate / std::max(spacingMeters, 1.0) + jointPhaseOffset;
        prepared.anyActiveJointSet = true;
    }
    if (!prepared.anyActiveJointSet) {
        return prepared;
    }

    if (constants.jointSetCount <= 2U) {
        evaluatePairSineHighway(undulationAngles[0U], undulationAngles[1U], prepared.undulationSines[0U],
                                prepared.undulationSines[1U]);
    } else {
        evaluateQuadSineHighway(undulationAngles.data(), prepared.undulationSines.data());
    }

    const core::Vector3Double warpShift = core::scaleVector(warpSample.domainWarpWorldOffsetMeters, 0.55);
    core::Vector3Double warpedSpherePosition = sphereMeters;
    if (constants.hasAnyDomainWarp) {
        const core::Vector3Double warpedWorldPosition = core::addVectors(worldPositionMeters, warpShift);
        const double warpedRadialMeters =
            core::finitePosition(warpedWorldPosition) ? core::computeVectorLength(warpedWorldPosition) : 0.0;
        prepared.relativeElevationMeters =
            (warpedRadialMeters - preparedColumn.planetRadiusMeters) - preparedColumn.baseMacroElevationMeters;
        warpedSpherePosition =
            warpedRadialMeters > 1.0
                ? core::scaleVector(warpedWorldPosition, preparedColumn.planetRadiusMeters / warpedRadialMeters)
                : core::Vector3Double{0.0, 0.0, 0.0};
    } else {
        prepared.relativeElevationMeters =
            (radialLengthMeters - preparedColumn.planetRadiusMeters) - preparedColumn.baseMacroElevationMeters;
    }

    const bool hasHoistedAxes = preparedColumn.constantDipAxisCount > 0U;
    prepared.hoistedAxisCount = hasHoistedAxes ? std::min<std::size_t>(preparedColumn.constantDipAxisCount, 3U) : 1U;
    for (std::size_t bindingIndex = 0U; bindingIndex < prepared.hoistedAxisCount; ++bindingIndex) {
        const core::Vector3Double& dipAxis =
            hasHoistedAxes ? preparedColumn.constantDipAxes[bindingIndex] : preparedColumn.dipAxisUnit;
        const core::Vector3Double& strikeAxis =
            hasHoistedAxes ? preparedColumn.constantStrikeAxes[bindingIndex] : preparedColumn.strikeAxisUnit;
        prepared.hoistedDipMeters[bindingIndex] = core::computeDotProduct(warpedSpherePosition, dipAxis);
        prepared.hoistedStrikeMeters[bindingIndex] = core::computeDotProduct(warpedSpherePosition, strikeAxis);
        prepared.hoistedWeights[bindingIndex] =
            hasHoistedAxes ? preparedColumn.constantDipAxisWeights[bindingIndex] : 1.0;
    }
    return prepared;
}

} // namespace derivean::engine::terrainArchetypes::detail
