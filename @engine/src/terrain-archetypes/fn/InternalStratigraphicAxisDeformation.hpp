#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/InternalStratigraphicWarpTrigBatch.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::terrainArchetypes::detail {

struct RadialUpliftStrataShiftSample {
    double verticalShiftMeters = 0.0;
    double horizontalDipSlope = 0.0;
};

// Pure Pass-1 helper: computes radial uplift strata bending offset and optional horizontal dip slope gradient.
template <bool ComputeGradient>
[[nodiscard]] inline RadialUpliftStrataShiftSample evaluateRadialUpliftStrataShift(
    const PreparedGeologicalColumnStack& preparedColumn, const PreparedGeologicalRecipeConstants& constants,
    const PreparedColumnVolumeStackInvariants* columnInvariants) noexcept {
    RadialUpliftStrataShiftSample output{};
    if (columnInvariants != nullptr && !ComputeGradient) {
        output.verticalShiftMeters = columnInvariants->radialUpliftShiftMeters;
        return output;
    }
    if (!(constants.radialUpliftGain > 1.0e-6)) {
        return output;
    }
    const double localUpliftMeters = std::max(0.0, sanitizeFiniteDouble(preparedColumn.localMacroReliefMeters, 0.0) -
                                                       constants.radialUpliftReferenceOffsetMeters);
    if (!(localUpliftMeters > 1.0e-4)) {
        return output;
    }
    output.verticalShiftMeters =
        constants.radialUpliftGain * (localUpliftMeters + 0.0022 * localUpliftMeters * localUpliftMeters);
    if constexpr (ComputeGradient) {
        const double upliftDerivative = constants.radialUpliftGain * (1.0 + 0.0044 * localUpliftMeters);
        const double effectiveSlope =
            std::clamp(std::max(static_cast<double>(preparedColumn.localSlopeGradient), 0.35), 0.0, 2.0);
        output.horizontalDipSlope =
            upliftDerivative * effectiveSlope * evaluateHermiteSmoothStep(0.0, 20.0, localUpliftMeters);
    }
    return output;
}

// Pure Pass-1 per-axis accumulation: combines bounded bedding tilt, asymmetric overturned folds with strike plunge,
// and dipping discontinuous thrust/normal fault throws for one constant planetary axis binding.
template <bool ComputeGradient>
inline void accumulateStratigraphicAxisDeformation(
    std::size_t bindingIndex, double axisWeight, const core::Vector3Double& dipAxis,
    const core::Vector3Double& strikeAxis, const core::Vector3Double& radialUpUnit, bool needLimbSines, bool hasTilt,
    bool hasFolds, bool hasFaults, double foldAmplitudeMeters, double plungeFrequency, double effectiveFaultThrowMeters,
    double inverseFaultSpacing, double relativeElevationMeters, double rawDipMeters, double limbAngle,
    double plungeAngle, double faultBendAngle, const StratigraphicWarpTrigOutputs& trigOutputs,
    const PreparedGeologicalRecipeConstants& constants, double& weightedStrikeCoordinateMetersInOut,
    double& weightedDipCoordinateMetersInOut, double& warpedOffsetMetersInOut, double& faultDisplacementMetersInOut,
    double& faultPlaneProximityInOut, core::Vector3Double& stratigraphicGradientWorldInOut) noexcept {
    weightedStrikeCoordinateMetersInOut +=
        axisWeight * (constants.inverseMacroLimbWaveNumber * trigOutputs.sineStrikeLimbs[bindingIndex]);
    if (needLimbSines) {
        const double sineLimb = trigOutputs.sineLimbs[bindingIndex];
        const double sineLimbSquared = sineLimb * sineLimb;
        const double boundedDipMeters =
            constants.inverseMacroLimbWaveNumber * sineLimb * (1.0 + 0.24 * sineLimbSquared);
        weightedDipCoordinateMetersInOut += axisWeight * boundedDipMeters;
        if (hasTilt) {
            warpedOffsetMetersInOut += axisWeight * boundedDipMeters * constants.sineTilt;
            if constexpr (ComputeGradient) {
                const double boundedDipDerivative = std::cos(limbAngle) * (1.0 + 0.72 * sineLimbSquared);
                stratigraphicGradientWorldInOut = core::addVectors(
                    stratigraphicGradientWorldInOut,
                    core::scaleVector(dipAxis, axisWeight * constants.sineTilt * boundedDipDerivative));
            }
        }
    }
    if (hasFolds) {
        const double sineDoubleSkewed =
            2.0 * trigOutputs.sineSkewedFolds[bindingIndex] * trigOutputs.cosineSkewedFolds[bindingIndex];
        const double foldWaveValue =
            trigOutputs.sineSkewedFolds[bindingIndex] + 0.18 * constants.asymmetryFactor * sineDoubleSkewed;
        warpedOffsetMetersInOut += axisWeight * foldAmplitudeMeters * foldWaveValue;
        if constexpr (ComputeGradient) {
            const double strikePlungeDerivative =
                0.22 * constants.foldWavelengthMeters * plungeFrequency * std::cos(plungeAngle);
            const double foldWaveDerivative =
                (trigOutputs.cosineSkewedFolds[bindingIndex] +
                 0.36 * constants.asymmetryFactor * std::cos(2.0 * trigOutputs.skewedFoldAngles[bindingIndex])) *
                (1.0 + constants.asymmetryFactor * std::cos(trigOutputs.rawFoldAngles[bindingIndex]));
            const double gradientScale =
                axisWeight * foldAmplitudeMeters * foldWaveDerivative * constants.foldWaveNumber;
            stratigraphicGradientWorldInOut = core::addVectors(
                stratigraphicGradientWorldInOut,
                core::addVectors(
                    core::addVectors(core::scaleVector(dipAxis, gradientScale),
                                     core::scaleVector(strikeAxis, gradientScale * strikePlungeDerivative)),
                    core::scaleVector(radialUpUnit, gradientScale * constants.axialShearCoefficient)));
        }
    }
    if (hasFaults) {
        const double strikeFaultBendMeters =
            0.08 * constants.faultSpacingMeters * trigOutputs.sineFaultBends[bindingIndex];
        const double faultNormalCoordinateMeters = rawDipMeters * constants.sineFaultDip +
                                                   relativeElevationMeters * constants.cosineFaultDip +
                                                   strikeFaultBendMeters;
        const double faultCycles = faultNormalCoordinateMeters * inverseFaultSpacing;
        const double faultCellFraction = faultCycles - std::floor(faultCycles);
        const double axisFaultDisplacement = (0.5 - faultCellFraction) * effectiveFaultThrowMeters;
        faultDisplacementMetersInOut += axisWeight * axisFaultDisplacement;
        warpedOffsetMetersInOut += axisWeight * axisFaultDisplacement;
        const double distanceToFaultPlaneMeters =
            std::min(faultCellFraction, 1.0 - faultCellFraction) * constants.faultSpacingMeters;
        const double axisProximity =
            1.0 - evaluateHermiteSmoothStep(0.0, constants.faultDamageZoneWidthMeters, distanceToFaultPlaneMeters);
        faultPlaneProximityInOut = std::max(faultPlaneProximityInOut, axisWeight * axisProximity);
        if constexpr (ComputeGradient) {
            const double strikeFaultBendDerivative =
                0.08 * constants.faultSpacingMeters * constants.faultBendWaveNumber * std::cos(faultBendAngle);
            const double blockTiltSlope = -axisWeight * effectiveFaultThrowMeters * inverseFaultSpacing;
            stratigraphicGradientWorldInOut = core::addVectors(
                stratigraphicGradientWorldInOut,
                core::addVectors(
                    core::addVectors(core::scaleVector(dipAxis, blockTiltSlope * constants.sineFaultDip),
                                     core::scaleVector(radialUpUnit, blockTiltSlope * constants.cosineFaultDip)),
                    core::scaleVector(strikeAxis, blockTiltSlope * strikeFaultBendDerivative)));
        }
    }
}

} // namespace derivean::engine::terrainArchetypes::detail
