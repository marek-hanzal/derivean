// Cohesive owner (282 lines): Pass 1 3D stratigraphic deformation (tilt, asymmetric folds, thrust faults, and radial
// uplift).
#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalDomainWarp3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalPlanetaryFrame.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/InternalStratigraphicWarpTrigBatch.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/StratigraphicWarpSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::engine::terrainArchetypes {

// Pass 1: Transforms 3D planet-fixed world position into warped 3D stratigraphic space (bedding tilt, asymmetric
// overturned folds with strike plunge, and discontinuous dipping 3D thrust/normal fault planes: === -> ///\\) using
// constant planet-fixed axis bindings (Ramsay & Huber 1987; docs/credits.md). Batches trig across active planetary
// axes via packed Highway SIMD Sin/SinCos and skips 18 cos + 12 vec ops when ComputeGradient == false.
template <bool ComputeGradient = true, bool ComputeDipCoordinate = true>
[[nodiscard]] inline StratigraphicWarpSample warpStratigraphicSpace3DPrepared(
    const core::Vector3Double& worldPositionMeters, double radialLengthMeters, const core::Vector3Double& sphereMeters,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    detail::GeologicalDomainWarpLatticeCache* latticeCache = nullptr,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants = nullptr,
    const detail::GeologicalDomainWarpSample* precomputedDomainWarp = nullptr,
    bool allowConstantSphereProjections = true) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;

    const detail::GeologicalDomainWarpSample domainWarp =
        precomputedDomainWarp != nullptr
            ? *precomputedDomainWarp
            : detail::evaluateGeologicalDomainWarp3DPrepared(worldPositionMeters, preparedColumn, constants,
                                                             latticeCache, columnInvariants);
    const double radialElevationMeters = radialLengthMeters - preparedColumn.planetRadiusMeters;
    const double relativeElevationMeters =
        (radialElevationMeters - preparedColumn.baseMacroElevationMeters) + domainWarp.verticalOffsetMeters;

    const bool hasHoistedAxes = preparedColumn.constantDipAxisCount > 0U;
    const std::size_t activeAxisCount =
        hasHoistedAxes ? std::min<std::size_t>(preparedColumn.constantDipAxisCount, 3U) : 1U;

    const double foldAmplitudeMeters =
        columnInvariants != nullptr
            ? columnInvariants->foldAmplitudeMeters
            : constants.foldBaseAmplitudeMeters *
                  (1.0 + constants.tectonicStrainAmplification * detail::sanitizeNonNegativeDouble(static_cast<double>(
                                                                     preparedColumn.effectiveStrainIntensity)));
    const bool hasFolds =
        columnInvariants != nullptr ? columnInvariants->hasFolds : (constants.hasFolds && foldAmplitudeMeters > 1.0e-6);
    const double seedFoldPhase =
        !hasFolds ? 0.0
                  : (columnInvariants != nullptr ? columnInvariants->seedFoldPhase
                                                 : twoPi * detail::convertBitsToUnitDouble(detail::mixSplitMix64Bits(
                                                               preparedColumn.planetSeed ^ 0x464F4C44ULL)));

    const bool hasFaults = constants.hasFaults;
    const double seedFaultPhase =
        !hasFaults ? 0.0
                   : (columnInvariants != nullptr ? columnInvariants->seedFaultPhase
                                                  : twoPi * detail::convertBitsToUnitDouble(detail::mixSplitMix64Bits(
                                                                preparedColumn.planetSeed ^ 0x4641554C5450ULL)));
    const double effectiveFaultThrowMeters =
        !hasFaults ? 0.0
                   : (columnInvariants != nullptr ? columnInvariants->effectiveFaultThrowMeters
                                                  : constants.rawFaultThrowMeters *
                                                        (1.0 +
                                                         0.65 * detail::sanitizeClampedUnitDouble(static_cast<double>(
                                                                    preparedColumn.effectiveBrittleDamage)) +
                                                         0.35 * detail::sanitizeNonNegativeDouble(static_cast<double>(
                                                                    preparedColumn.effectiveStrainIntensity))) *
                                                        static_cast<double>(preparedColumn.signedConvergenceDirection));

    double radialUpliftShiftMeters = 0.0;
    double radialUpliftHorizontalDipSlope = 0.0;
    if (columnInvariants != nullptr && !ComputeGradient) {
        radialUpliftShiftMeters = columnInvariants->radialUpliftShiftMeters;
    } else if (constants.radialUpliftGain > 1.0e-6) {
        const double localUpliftMeters =
            std::max(0.0, detail::sanitizeFiniteDouble(preparedColumn.localMacroReliefMeters, 0.0) -
                              constants.radialUpliftReferenceOffsetMeters);
        if (localUpliftMeters > 1.0e-4) {
            radialUpliftShiftMeters =
                constants.radialUpliftGain * (localUpliftMeters + 0.0022 * localUpliftMeters * localUpliftMeters);
            if constexpr (ComputeGradient) {
                const double upliftDerivative = constants.radialUpliftGain * (1.0 + 0.0044 * localUpliftMeters);
                const double effectiveSlope =
                    std::clamp(std::max(static_cast<double>(preparedColumn.localSlopeGradient), 0.35), 0.0, 2.0);
                radialUpliftHorizontalDipSlope =
                    upliftDerivative * effectiveSlope * detail::evaluateHermiteSmoothStep(0.0, 20.0, localUpliftMeters);
            }
        }
    }

    double warpedOffsetMeters = relativeElevationMeters * constants.cosineTilt - radialUpliftShiftMeters;
    core::Vector3Double stratigraphicGradientWorld{0.0, 0.0, 0.0};
    if constexpr (ComputeGradient) {
        stratigraphicGradientWorld =
            radialUpliftHorizontalDipSlope > 1.0e-6
                ? core::subtractVectors(core::scaleVector(preparedColumn.radialUpUnit, constants.cosineTilt),
                                        core::scaleVector(preparedColumn.dipAxisUnit, radialUpliftHorizontalDipSlope))
                : core::scaleVector(preparedColumn.radialUpUnit, constants.cosineTilt);
    }

    const bool hasTilt = std::abs(constants.sineTilt) > 1.0e-7;
    const bool needLimbSines = hasTilt || ComputeDipCoordinate || ComputeGradient;
    const bool usePrecomputedProjections =
        allowConstantSphereProjections && columnInvariants != nullptr && columnInvariants->hasConstantSphereProjections;
    std::array<double, 4U> axisWeights{};
    std::array<double, 4U> rawDipMeters{};
    std::array<double, 4U> rawStrikeMeters{};
    alignas(32) std::array<double, 4U> limbAngles{};
    alignas(32) std::array<double, 4U> strikeLimbAngles{};
    alignas(32) std::array<double, 4U> plungeAngles{};
    alignas(32) std::array<double, 4U> faultBendAngles{};
    const double plungeFrequency = 0.37 * constants.foldWaveNumber;
    for (std::size_t bindingIndex = 0U; bindingIndex < activeAxisCount; ++bindingIndex) {
        axisWeights[bindingIndex] = hasHoistedAxes ? preparedColumn.constantDipAxisWeights[bindingIndex] : 1.0;
        const double sphereDip =
            usePrecomputedProjections
                ? columnInvariants->constantSphereDipMeters[bindingIndex]
                : core::computeDotProduct(sphereMeters, hasHoistedAxes ? preparedColumn.constantDipAxes[bindingIndex]
                                                                       : preparedColumn.dipAxisUnit);
        const double sphereStrike =
            usePrecomputedProjections
                ? columnInvariants->constantSphereStrikeMeters[bindingIndex]
                : core::computeDotProduct(sphereMeters, hasHoistedAxes ? preparedColumn.constantStrikeAxes[bindingIndex]
                                                                       : preparedColumn.strikeAxisUnit);
        rawDipMeters[bindingIndex] = sphereDip + domainWarp.dipOffsetMeters;
        rawStrikeMeters[bindingIndex] = sphereStrike + domainWarp.strikeOffsetMeters;
        if (needLimbSines) {
            limbAngles[bindingIndex] = constants.macroLimbWaveNumber * rawDipMeters[bindingIndex];
        }
        strikeLimbAngles[bindingIndex] = constants.macroLimbWaveNumber * rawStrikeMeters[bindingIndex];
        if (hasFolds) {
            plungeAngles[bindingIndex] = plungeFrequency * rawStrikeMeters[bindingIndex] + seedFoldPhase;
        }
        if (hasFaults) {
            faultBendAngles[bindingIndex] =
                constants.faultBendWaveNumber * rawStrikeMeters[bindingIndex] + seedFaultPhase;
        }
    }

    const detail::StratigraphicWarpTrigOutputs trigOutputs = detail::evaluateStratigraphicWarpTrigHighway(
        activeAxisCount, needLimbSines, hasFolds, hasFaults, relativeElevationMeters, rawDipMeters, limbAngles,
        strikeLimbAngles, plungeAngles, faultBendAngles, constants);

    double faultDisplacementMeters = 0.0;
    double faultPlaneProximity = 0.0;
    double weightedDipCoordinateMeters = 0.0;
    double weightedStrikeCoordinateMeters = 0.0;
    const double inverseFaultSpacing = hasFaults ? (1.0 / constants.faultSpacingMeters) : 0.0;

    for (std::size_t bindingIndex = 0U; bindingIndex < activeAxisCount; ++bindingIndex) {
        const double axisWeight = axisWeights[bindingIndex];
        if (!(axisWeight > 1.0e-6)) {
            continue;
        }
        const core::Vector3Double& dipAxis =
            hasHoistedAxes ? preparedColumn.constantDipAxes[bindingIndex] : preparedColumn.dipAxisUnit;
        const core::Vector3Double& strikeAxis =
            hasHoistedAxes ? preparedColumn.constantStrikeAxes[bindingIndex] : preparedColumn.strikeAxisUnit;
        weightedStrikeCoordinateMeters +=
            axisWeight * (constants.inverseMacroLimbWaveNumber * trigOutputs.sineStrikeLimbs[bindingIndex]);
        if (needLimbSines) {
            const double sineLimb = trigOutputs.sineLimbs[bindingIndex];
            const double sineLimbSquared = sineLimb * sineLimb;
            const double boundedDipMeters =
                constants.inverseMacroLimbWaveNumber * sineLimb * (1.0 + 0.24 * sineLimbSquared);
            weightedDipCoordinateMeters += axisWeight * boundedDipMeters;
            if (hasTilt) {
                warpedOffsetMeters += axisWeight * boundedDipMeters * constants.sineTilt;
                if constexpr (ComputeGradient) {
                    const double boundedDipDerivative =
                        std::cos(limbAngles[bindingIndex]) * (1.0 + 0.72 * sineLimbSquared);
                    stratigraphicGradientWorld = core::addVectors(
                        stratigraphicGradientWorld,
                        core::scaleVector(dipAxis, axisWeight * constants.sineTilt * boundedDipDerivative));
                }
            }
        }
        if (hasFolds) {
            const double sineDoubleSkewed =
                2.0 * trigOutputs.sineSkewedFolds[bindingIndex] * trigOutputs.cosineSkewedFolds[bindingIndex];
            const double foldWaveValue =
                trigOutputs.sineSkewedFolds[bindingIndex] + 0.18 * constants.asymmetryFactor * sineDoubleSkewed;
            warpedOffsetMeters += axisWeight * foldAmplitudeMeters * foldWaveValue;
            if constexpr (ComputeGradient) {
                const double strikePlungeDerivative =
                    0.22 * constants.foldWavelengthMeters * plungeFrequency * std::cos(plungeAngles[bindingIndex]);
                const double foldWaveDerivative =
                    (trigOutputs.cosineSkewedFolds[bindingIndex] +
                     0.36 * constants.asymmetryFactor * std::cos(2.0 * trigOutputs.skewedFoldAngles[bindingIndex])) *
                    (1.0 + constants.asymmetryFactor * std::cos(trigOutputs.rawFoldAngles[bindingIndex]));
                const double gradientScale =
                    axisWeight * foldAmplitudeMeters * foldWaveDerivative * constants.foldWaveNumber;
                stratigraphicGradientWorld = core::addVectors(
                    stratigraphicGradientWorld,
                    core::addVectors(
                        core::addVectors(core::scaleVector(dipAxis, gradientScale),
                                         core::scaleVector(strikeAxis, gradientScale * strikePlungeDerivative)),
                        core::scaleVector(preparedColumn.radialUpUnit,
                                          gradientScale * constants.axialShearCoefficient)));
            }
        }
        if (hasFaults) {
            const double strikeFaultBendMeters =
                0.08 * constants.faultSpacingMeters * trigOutputs.sineFaultBends[bindingIndex];
            const double faultNormalCoordinateMeters = rawDipMeters[bindingIndex] * constants.sineFaultDip +
                                                       relativeElevationMeters * constants.cosineFaultDip +
                                                       strikeFaultBendMeters;
            const double faultCycles = faultNormalCoordinateMeters * inverseFaultSpacing;
            const double faultCellFraction = faultCycles - std::floor(faultCycles);
            const double axisFaultDisplacement = (0.5 - faultCellFraction) * effectiveFaultThrowMeters;
            faultDisplacementMeters += axisWeight * axisFaultDisplacement;
            warpedOffsetMeters += axisWeight * axisFaultDisplacement;
            const double distanceToFaultPlaneMeters =
                std::min(faultCellFraction, 1.0 - faultCellFraction) * constants.faultSpacingMeters;
            const double axisProximity =
                1.0 - detail::evaluateHermiteSmoothStep(0.0, constants.faultDamageZoneWidthMeters,
                                                        distanceToFaultPlaneMeters);
            faultPlaneProximity = std::max(faultPlaneProximity, axisWeight * axisProximity);
            if constexpr (ComputeGradient) {
                const double strikeFaultBendDerivative = 0.08 * constants.faultSpacingMeters *
                                                         constants.faultBendWaveNumber *
                                                         std::cos(faultBendAngles[bindingIndex]);
                const double blockTiltSlope = -axisWeight * effectiveFaultThrowMeters * inverseFaultSpacing;
                stratigraphicGradientWorld = core::addVectors(
                    stratigraphicGradientWorld,
                    core::addVectors(
                        core::addVectors(
                            core::scaleVector(dipAxis, blockTiltSlope * constants.sineFaultDip),
                            core::scaleVector(preparedColumn.radialUpUnit, blockTiltSlope * constants.cosineFaultDip)),
                        core::scaleVector(strikeAxis, blockTiltSlope * strikeFaultBendDerivative)));
            }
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

template <bool ComputeGradient = true>
[[nodiscard]] inline StratigraphicWarpSample warpStratigraphicSpace3D(
    const core::Vector3Double& worldPositionMeters, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext = {}) noexcept {
    const double radialLengthMeters =
        core::finitePosition(worldPositionMeters) ? core::computeVectorLength(worldPositionMeters) : 0.0;
    const core::Vector3Double sphereMeters =
        radialLengthMeters > 1.0
            ? core::scaleVector(worldPositionMeters, preparedColumn.planetRadiusMeters / radialLengthMeters)
            : core::Vector3Double{0.0, 0.0, 0.0};
    const detail::PreparedGeologicalRecipeConstants constants =
        detail::prepareGeologicalRecipeConstants(recipe, lodContext);
    return warpStratigraphicSpace3DPrepared<ComputeGradient>(worldPositionMeters, radialLengthMeters, sphereMeters,
                                                             preparedColumn, constants, nullptr, nullptr, nullptr);
}

} // namespace derivean::engine::terrainArchetypes
