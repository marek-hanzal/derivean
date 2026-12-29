#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalDomainWarp3D.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/StratigraphicWarpSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::terrainArchetypes {

// Pass 1: Transforms 3D planet-fixed world position into warped 3D stratigraphic space (bedding tilt, asymmetric
// overturned folds with strike plunge, and discontinuous dipping 3D thrust/normal fault planes: === -> ///\\) along
// with the analytical world-space stratigraphic gradient (Ramsay & Huber 1987; docs/credits.md).
[[nodiscard]] inline StratigraphicWarpSample warpStratigraphicSpace3D(
    const core::Vector3Double& worldPositionMeters, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext = {}) noexcept {
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    constexpr double twoPi = 2.0 * std::numbers::pi;

    const detail::GeologicalDomainWarpSample domainWarp =
        detail::evaluateGeologicalDomainWarp3D(worldPositionMeters, preparedColumn, recipe, lodContext);
    const double radialLengthMeters =
        core::finitePosition(worldPositionMeters) ? core::computeVectorLength(worldPositionMeters) : 0.0;
    const double radialElevationMeters = radialLengthMeters - preparedColumn.planetRadiusMeters;
    const double relativeElevationMeters =
        (radialElevationMeters - preparedColumn.baseMacroElevationMeters) + domainWarp.verticalOffsetMeters;
    const double strikeCoordinateMeters =
        core::computeDotProduct(worldPositionMeters, preparedColumn.strikeAxisUnit) + domainWarp.strikeOffsetMeters;
    const double dipCoordinateMeters =
        core::computeDotProduct(worldPositionMeters, preparedColumn.dipAxisUnit) + domainWarp.dipOffsetMeters;

    const double strainAmplifier = 1.0 + detail::sanitizeNonNegativeDouble(recipe.tectonicStrainAmplification) *
                                             detail::sanitizeNonNegativeDouble(preparedColumn.effectiveStrainIntensity);

    // 1. Rigid 2D bedding tilt rotation in the (dip, radialUp) cross-section preserving true stratigraphic thickness.
    const double clampedTiltDegrees =
        std::clamp(detail::sanitizeFiniteDouble(recipe.beddingTiltDegrees, 0.0), -85.0, 85.0);
    const double tiltRadians = clampedTiltDegrees * degreesToRadians;
    const double cosineTilt = std::cos(tiltRadians);
    const double sineTilt = std::sin(tiltRadians);
    double warpedOffsetMeters = relativeElevationMeters * cosineTilt + dipCoordinateMeters * sineTilt;
    core::Vector3Double stratigraphicGradientWorld =
        core::addVectors(core::scaleVector(preparedColumn.radialUpUnit, cosineTilt),
                         core::scaleVector(preparedColumn.dipAxisUnit, sineTilt));

    // 2. Asymmetric domain-warped 3D folds with gentle along-strike plunge and tilted axial surfaces.
    const double foldAmplitudeMeters = detail::sanitizeNonNegativeDouble(recipe.foldAmplitudeMeters) * strainAmplifier;
    const double foldWavelengthMeters = detail::sanitizeNonNegativeDouble(recipe.foldWavelengthMeters);
    if (foldAmplitudeMeters > 1.0e-6 && foldWavelengthMeters > 1.0e-3) {
        const double waveNumberPerMeter = twoPi / foldWavelengthMeters;
        const double seedFoldPhase = twoPi * detail::convertBitsToUnitDouble(
                                                 detail::mixSplitMix64Bits(preparedColumn.planetSeed ^ 0x464F4C44ULL));
        const double plungeFrequency = 0.37 * waveNumberPerMeter;
        const double plungeAngle = plungeFrequency * strikeCoordinateMeters + seedFoldPhase;
        const double strikePlungeMeters = 0.22 * foldWavelengthMeters * std::sin(plungeAngle);
        const double strikePlungeDerivativeStrike =
            0.22 * foldWavelengthMeters * plungeFrequency * std::cos(plungeAngle);

        const double asymmetryFactor =
            std::clamp(detail::sanitizeFiniteDouble(recipe.foldAsymmetryFactor, 0.0), -0.85, 0.85);
        const double axialShearCoefficient = 0.25 * asymmetryFactor;
        const double rawFoldPhase = waveNumberPerMeter * (dipCoordinateMeters + strikePlungeMeters +
                                                          axialShearCoefficient * relativeElevationMeters);
        const double skewedFoldPhase = rawFoldPhase + asymmetryFactor * std::sin(rawFoldPhase);
        const double foldWaveValue =
            std::sin(skewedFoldPhase) + 0.18 * asymmetryFactor * std::sin(2.0 * skewedFoldPhase);
        const double foldWaveDerivativePhase =
            (std::cos(skewedFoldPhase) + 0.36 * asymmetryFactor * std::cos(2.0 * skewedFoldPhase)) *
            (1.0 + asymmetryFactor * std::cos(rawFoldPhase));

        warpedOffsetMeters += foldAmplitudeMeters * foldWaveValue;
        const double commonFoldGradientScale = foldAmplitudeMeters * foldWaveDerivativePhase * waveNumberPerMeter;
        stratigraphicGradientWorld = core::addVectors(
            stratigraphicGradientWorld,
            core::addVectors(
                core::addVectors(core::scaleVector(preparedColumn.dipAxisUnit, commonFoldGradientScale),
                                 core::scaleVector(preparedColumn.strikeAxisUnit,
                                                   commonFoldGradientScale * strikePlungeDerivativeStrike)),
                core::scaleVector(preparedColumn.radialUpUnit, commonFoldGradientScale * axialShearCoefficient)));
    }

    // 3. Discontinuous dipping 3D thrust / normal fault planes (bounded imbricate domino sawtooth: === -> ///\\).
    double faultDisplacementMeters = 0.0;
    double faultPlaneProximity = 0.0;
    const double faultSpacingMeters = detail::sanitizeNonNegativeDouble(recipe.faultSpacingMeters);
    const double rawFaultThrowMeters = detail::sanitizeFiniteDouble(recipe.faultThrowMeters, 0.0);
    if (faultSpacingMeters > 1.0e-3 && std::abs(rawFaultThrowMeters) > 1.0e-6) {
        const double clampedFaultDipDegrees =
            std::clamp(detail::sanitizeFiniteDouble(recipe.faultDipDegrees, 45.0), 15.0, 85.0);
        const double faultDipRadians = clampedFaultDipDegrees * degreesToRadians;
        const double sineFaultDip = std::sin(faultDipRadians);
        const double cosineFaultDip = std::cos(faultDipRadians);

        const double seedFaultPhase =
            twoPi *
            detail::convertBitsToUnitDouble(detail::mixSplitMix64Bits(preparedColumn.planetSeed ^ 0x4641554C5450ULL));
        const double faultBendWaveNumber = twoPi / (3.2 * faultSpacingMeters);
        const double faultBendAngle = faultBendWaveNumber * strikeCoordinateMeters + seedFaultPhase;
        const double strikeFaultBendMeters = 0.08 * faultSpacingMeters * std::sin(faultBendAngle);
        const double strikeFaultBendDerivativeStrike =
            0.08 * faultSpacingMeters * faultBendWaveNumber * std::cos(faultBendAngle);

        const double faultNormalCoordinateMeters =
            dipCoordinateMeters * sineFaultDip + relativeElevationMeters * cosineFaultDip + strikeFaultBendMeters;
        const double faultCycles = faultNormalCoordinateMeters / faultSpacingMeters;
        const double faultCellFraction = faultCycles - std::floor(faultCycles);

        const double tectonicThrowMultiplier =
            1.0 + 0.65 * detail::sanitizeClampedUnitDouble(preparedColumn.effectiveBrittleDamage) +
            0.35 * detail::sanitizeNonNegativeDouble(preparedColumn.effectiveStrainIntensity);
        const double effectiveFaultThrowMeters =
            rawFaultThrowMeters * tectonicThrowMultiplier * preparedColumn.signedConvergenceDirection;

        faultDisplacementMeters = (0.5 - faultCellFraction) * effectiveFaultThrowMeters;
        warpedOffsetMeters += faultDisplacementMeters;

        const double distanceToFaultPlaneMeters =
            std::min(faultCellFraction, 1.0 - faultCellFraction) * faultSpacingMeters;
        const double faultDamageZoneWidthMeters = std::clamp(0.06 * faultSpacingMeters, 0.35, 3.0);
        faultPlaneProximity =
            1.0 - detail::evaluateHermiteSmoothStep(0.0, faultDamageZoneWidthMeters, distanceToFaultPlaneMeters);

        const double blockTiltSlope = -effectiveFaultThrowMeters / faultSpacingMeters;
        stratigraphicGradientWorld = core::addVectors(
            stratigraphicGradientWorld,
            core::addVectors(
                core::addVectors(core::scaleVector(preparedColumn.dipAxisUnit, blockTiltSlope * sineFaultDip),
                                 core::scaleVector(preparedColumn.radialUpUnit, blockTiltSlope * cosineFaultDip)),
                core::scaleVector(preparedColumn.strikeAxisUnit, blockTiltSlope * strikeFaultBendDerivativeStrike)));
    }

    return StratigraphicWarpSample{
        .strikeCoordinateMeters = strikeCoordinateMeters,
        .stratigraphicHeightMeters = preparedColumn.baseMacroElevationMeters + warpedOffsetMeters,
        .dipCoordinateMeters = dipCoordinateMeters,
        .faultDisplacementMeters = faultDisplacementMeters,
        .faultPlaneProximity = faultPlaneProximity,
        .stratigraphicGradientWorld = stratigraphicGradientWorld,
        .domainWarpWorldOffsetMeters = domainWarp.worldDisplacementMeters,
    };
}

} // namespace derivean::engine::terrainArchetypes
