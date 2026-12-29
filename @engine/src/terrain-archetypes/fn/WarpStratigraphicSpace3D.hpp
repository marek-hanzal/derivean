#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalDomainWarp3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalPlanetaryFrame.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/StratigraphicWarpSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::engine::terrainArchetypes {

// Pass 1: Transforms 3D planet-fixed world position into warped 3D stratigraphic space (bedding tilt, asymmetric
// overturned folds with strike plunge, and discontinuous dipping 3D thrust/normal fault planes: === -> ///\\) using
// constant planet-fixed axis bindings so spherical curvature never cancels horizontal dip/strike gradients (Ramsay &
// Huber 1987; docs/credits.md).
[[nodiscard]] inline StratigraphicWarpSample warpStratigraphicSpace3D(
    const core::Vector3Double& worldPositionMeters, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext = {}) noexcept {
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double defaultMacroLimbWavelengthMeters = 3'600.0;

    const detail::GeologicalDomainWarpSample domainWarp =
        detail::evaluateGeologicalDomainWarp3D(worldPositionMeters, preparedColumn, recipe, lodContext);
    const double radialLengthMeters =
        core::finitePosition(worldPositionMeters) ? core::computeVectorLength(worldPositionMeters) : 0.0;
    const double radialElevationMeters = radialLengthMeters - preparedColumn.planetRadiusMeters;
    const double relativeElevationMeters =
        (radialElevationMeters - preparedColumn.baseMacroElevationMeters) + domainWarp.verticalOffsetMeters;

    const core::Vector3Double sphereMeters =
        radialLengthMeters > 1.0
            ? core::scaleVector(worldPositionMeters, preparedColumn.planetRadiusMeters / radialLengthMeters)
            : core::Vector3Double{0.0, 0.0, 0.0};
    const bool hasHoistedAxes = preparedColumn.constantDipAxisCount > 0U;
    const std::size_t activeAxisCount =
        hasHoistedAxes ? std::min<std::size_t>(preparedColumn.constantDipAxisCount, 3U) : 1U;

    const double strainAmplifier = 1.0 + detail::sanitizeNonNegativeDouble(recipe.tectonicStrainAmplification) *
                                             detail::sanitizeNonNegativeDouble(preparedColumn.effectiveStrainIntensity);

    const double clampedTiltDegrees =
        std::clamp(detail::sanitizeFiniteDouble(recipe.beddingTiltDegrees, 0.0), -85.0, 85.0);
    const double tiltRadians = clampedTiltDegrees * degreesToRadians;
    const double cosineTilt = std::cos(tiltRadians);
    const double sineTilt = std::sin(tiltRadians);
    const double macroLimbWavelengthMeters = recipe.macroDipLimbWavelengthMeters > 1.0
                                                 ? recipe.macroDipLimbWavelengthMeters
                                                 : defaultMacroLimbWavelengthMeters;
    const double macroLimbWaveNumber = twoPi / macroLimbWavelengthMeters;
    const double inverseMacroLimbWaveNumber = macroLimbWavelengthMeters / twoPi;

    const double foldAmplitudeMeters = detail::sanitizeNonNegativeDouble(recipe.foldAmplitudeMeters) * strainAmplifier;
    const double foldWavelengthMeters = detail::sanitizeNonNegativeDouble(recipe.foldWavelengthMeters);
    const bool hasFolds = foldAmplitudeMeters > 1.0e-6 && foldWavelengthMeters > 1.0e-3;
    const double foldWaveNumber = hasFolds ? (twoPi / foldWavelengthMeters) : 0.0;
    const double seedFoldPhase = hasFolds ? twoPi * detail::convertBitsToUnitDouble(detail::mixSplitMix64Bits(
                                                        preparedColumn.planetSeed ^ 0x464F4C44ULL))
                                          : 0.0;
    const double asymmetryFactor =
        std::clamp(detail::sanitizeFiniteDouble(recipe.foldAsymmetryFactor, 0.0), -0.85, 0.85);
    const double axialShearCoefficient = 0.25 * asymmetryFactor;

    const double faultSpacingMeters = detail::sanitizeNonNegativeDouble(recipe.faultSpacingMeters);
    const double rawFaultThrowMeters = detail::sanitizeFiniteDouble(recipe.faultThrowMeters, 0.0);
    const bool hasFaults = faultSpacingMeters > 1.0e-3 && std::abs(rawFaultThrowMeters) > 1.0e-6;
    const double faultDipRadians =
        std::clamp(detail::sanitizeFiniteDouble(recipe.faultDipDegrees, 45.0), 15.0, 85.0) * degreesToRadians;
    const double sineFaultDip = std::sin(faultDipRadians);
    const double cosineFaultDip = std::cos(faultDipRadians);
    const double seedFaultPhase = hasFaults ? twoPi * detail::convertBitsToUnitDouble(detail::mixSplitMix64Bits(
                                                          preparedColumn.planetSeed ^ 0x4641554C5450ULL))
                                            : 0.0;
    const double faultBendWaveNumber = hasFaults ? (twoPi / (3.2 * faultSpacingMeters)) : 0.0;
    const double tectonicThrowMultiplier =
        1.0 + 0.65 * detail::sanitizeClampedUnitDouble(preparedColumn.effectiveBrittleDamage) +
        0.35 * detail::sanitizeNonNegativeDouble(preparedColumn.effectiveStrainIntensity);
    const double effectiveFaultThrowMeters =
        rawFaultThrowMeters * tectonicThrowMultiplier * preparedColumn.signedConvergenceDirection;
    const double faultDamageZoneWidthMeters = hasFaults ? std::clamp(0.06 * faultSpacingMeters, 0.35, 3.0) : 1.0;

    // 0. Structural uplift rim-bending (Melosh 1989 Ch. 5 & Ch. 8): deep strata bend upward into raised shock rims
    //    and central uplifts proportionally to positive local relief above the regional plain datum.
    const double radialUpliftGain = detail::sanitizeNonNegativeDouble(recipe.radialUpliftStrataBendingGain);
    double radialUpliftShiftMeters = 0.0;
    double radialUpliftHorizontalDipSlope = 0.0;
    if (radialUpliftGain > 1.0e-6) {
        const double referenceDatumOffsetMeters =
            detail::sanitizeFiniteDouble(recipe.radialUpliftReferenceOffsetMeters, 0.0);
        const double localUpliftMeters = std::max(
            0.0, detail::sanitizeFiniteDouble(preparedColumn.localMacroReliefMeters, 0.0) - referenceDatumOffsetMeters);
        if (localUpliftMeters > 1.0e-4) {
            radialUpliftShiftMeters =
                radialUpliftGain * (localUpliftMeters + 0.0022 * localUpliftMeters * localUpliftMeters);
            const double upliftDerivative = radialUpliftGain * (1.0 + 0.0044 * localUpliftMeters);
            const double effectiveSlope = std::clamp(std::max(preparedColumn.localSlopeGradient, 0.35), 0.0, 2.0);
            radialUpliftHorizontalDipSlope =
                upliftDerivative * effectiveSlope * detail::evaluateHermiteSmoothStep(0.0, 20.0, localUpliftMeters);
        }
    }

    double warpedOffsetMeters = relativeElevationMeters * cosineTilt - radialUpliftShiftMeters;
    core::Vector3Double stratigraphicGradientWorld =
        radialUpliftHorizontalDipSlope > 1.0e-6
            ? core::subtractVectors(core::scaleVector(preparedColumn.radialUpUnit, cosineTilt),
                                    core::scaleVector(preparedColumn.dipAxisUnit, radialUpliftHorizontalDipSlope))
            : core::scaleVector(preparedColumn.radialUpUnit, cosineTilt);
    double faultDisplacementMeters = 0.0;
    double faultPlaneProximity = 0.0;
    double weightedDipCoordinateMeters = 0.0;
    double weightedStrikeCoordinateMeters = 0.0;

    for (std::size_t bindingIndex = 0U; bindingIndex < activeAxisCount; ++bindingIndex) {
        const double axisWeight = hasHoistedAxes ? preparedColumn.constantDipAxisWeights[bindingIndex] : 1.0;
        if (!(axisWeight > 1.0e-6)) {
            continue;
        }
        const core::Vector3Double& dipAxis =
            hasHoistedAxes ? preparedColumn.constantDipAxes[bindingIndex] : preparedColumn.dipAxisUnit;
        const core::Vector3Double& strikeAxis =
            hasHoistedAxes ? preparedColumn.constantStrikeAxes[bindingIndex] : preparedColumn.strikeAxisUnit;
        const double rawDipMeters = core::computeDotProduct(sphereMeters, dipAxis) + domainWarp.dipOffsetMeters;
        const double rawStrikeMeters =
            core::computeDotProduct(sphereMeters, strikeAxis) + domainWarp.strikeOffsetMeters;

        // 1. Bounded-limb chevron/fold bedding tilt (branchless cubic Chebyshev limb preserving ~96-102% of full dip
        // angle across fold limbs ///\\ with smooth C-infinity fold hinges and sub-millimeter float32 shader
        // precision).
        const double limbPhase = macroLimbWaveNumber * rawDipMeters;
        const double sineLimb = std::sin(limbPhase);
        const double sineLimbSquared = sineLimb * sineLimb;
        const double boundedDipMeters = inverseMacroLimbWaveNumber * sineLimb * (1.0 + 0.24 * sineLimbSquared);
        const double boundedDipDerivative = std::cos(limbPhase) * (1.0 + 0.72 * sineLimbSquared);
        weightedDipCoordinateMeters += axisWeight * boundedDipMeters;
        weightedStrikeCoordinateMeters +=
            axisWeight * (inverseMacroLimbWaveNumber * std::sin(macroLimbWaveNumber * rawStrikeMeters));

        if (std::abs(sineTilt) > 1.0e-7) {
            warpedOffsetMeters += axisWeight * boundedDipMeters * sineTilt;
            stratigraphicGradientWorld = core::addVectors(
                stratigraphicGradientWorld, core::scaleVector(dipAxis, axisWeight * sineTilt * boundedDipDerivative));
        }

        // 2. Asymmetric domain-warped 3D folds with gentle along-strike plunge and tilted axial surfaces.
        if (hasFolds) {
            const double plungeFrequency = 0.37 * foldWaveNumber;
            const double plungeAngle = plungeFrequency * rawStrikeMeters + seedFoldPhase;
            const double strikePlungeMeters = 0.22 * foldWavelengthMeters * std::sin(plungeAngle);
            const double strikePlungeDerivative = 0.22 * foldWavelengthMeters * plungeFrequency * std::cos(plungeAngle);
            const double rawFoldPhase =
                foldWaveNumber * (rawDipMeters + strikePlungeMeters + axialShearCoefficient * relativeElevationMeters);
            const double skewedFoldPhase = rawFoldPhase + asymmetryFactor * std::sin(rawFoldPhase);
            const double foldWaveValue =
                std::sin(skewedFoldPhase) + 0.18 * asymmetryFactor * std::sin(2.0 * skewedFoldPhase);
            const double foldWaveDerivative =
                (std::cos(skewedFoldPhase) + 0.36 * asymmetryFactor * std::cos(2.0 * skewedFoldPhase)) *
                (1.0 + asymmetryFactor * std::cos(rawFoldPhase));

            warpedOffsetMeters += axisWeight * foldAmplitudeMeters * foldWaveValue;
            const double gradientScale = axisWeight * foldAmplitudeMeters * foldWaveDerivative * foldWaveNumber;
            stratigraphicGradientWorld = core::addVectors(
                stratigraphicGradientWorld,
                core::addVectors(
                    core::addVectors(core::scaleVector(dipAxis, gradientScale),
                                     core::scaleVector(strikeAxis, gradientScale * strikePlungeDerivative)),
                    core::scaleVector(preparedColumn.radialUpUnit, gradientScale * axialShearCoefficient)));
        }

        // 3. Discontinuous dipping 3D thrust / normal fault planes (bounded imbricate domino sawtooth: === -> ///\\).
        if (hasFaults) {
            const double faultBendAngle = faultBendWaveNumber * rawStrikeMeters + seedFaultPhase;
            const double strikeFaultBendMeters = 0.08 * faultSpacingMeters * std::sin(faultBendAngle);
            const double strikeFaultBendDerivative =
                0.08 * faultSpacingMeters * faultBendWaveNumber * std::cos(faultBendAngle);
            const double faultNormalCoordinateMeters =
                rawDipMeters * sineFaultDip + relativeElevationMeters * cosineFaultDip + strikeFaultBendMeters;
            const double faultCycles = faultNormalCoordinateMeters / faultSpacingMeters;
            const double faultCellFraction = faultCycles - std::floor(faultCycles);
            const double axisFaultDisplacement = (0.5 - faultCellFraction) * effectiveFaultThrowMeters;
            faultDisplacementMeters += axisWeight * axisFaultDisplacement;
            warpedOffsetMeters += axisWeight * axisFaultDisplacement;

            const double distanceToFaultPlaneMeters =
                std::min(faultCellFraction, 1.0 - faultCellFraction) * faultSpacingMeters;
            const double axisProximity =
                1.0 - detail::evaluateHermiteSmoothStep(0.0, faultDamageZoneWidthMeters, distanceToFaultPlaneMeters);
            faultPlaneProximity = std::max(faultPlaneProximity, axisWeight * axisProximity);

            const double blockTiltSlope = -axisWeight * effectiveFaultThrowMeters / faultSpacingMeters;
            stratigraphicGradientWorld = core::addVectors(
                stratigraphicGradientWorld,
                core::addVectors(
                    core::addVectors(core::scaleVector(dipAxis, blockTiltSlope * sineFaultDip),
                                     core::scaleVector(preparedColumn.radialUpUnit, blockTiltSlope * cosineFaultDip)),
                    core::scaleVector(strikeAxis, blockTiltSlope * strikeFaultBendDerivative)));
        }
    }

    return StratigraphicWarpSample{
        .strikeCoordinateMeters = weightedStrikeCoordinateMeters,
        .stratigraphicHeightMeters = preparedColumn.baseMacroElevationMeters + warpedOffsetMeters,
        .dipCoordinateMeters = weightedDipCoordinateMeters,
        .faultDisplacementMeters = faultDisplacementMeters,
        .faultPlaneProximity = faultPlaneProximity,
        .stratigraphicGradientWorld = stratigraphicGradientWorld,
        .domainWarpWorldOffsetMeters = domainWarp.worldDisplacementMeters,
    };
}

} // namespace derivean::engine::terrainArchetypes
