#pragma once

#include "terrain-archetypes/fn/InternalGeologicalHighwayMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"

#include <array>
#include <cstddef>

namespace derivean::engine::terrainArchetypes::detail {

struct StratigraphicWarpTrigOutputs {
    alignas(32) std::array<double, 4U> sineLimbs{};
    alignas(32) std::array<double, 4U> sineStrikeLimbs{};
    alignas(32) std::array<double, 4U> sinePlunges{};
    alignas(32) std::array<double, 4U> sineFaultBends{};
    alignas(32) std::array<double, 4U> rawFoldAngles{};
    alignas(32) std::array<double, 4U> sineRawFolds{};
    alignas(32) std::array<double, 4U> skewedFoldAngles{};
    alignas(32) std::array<double, 4U> sineSkewedFolds{};
    alignas(32) std::array<double, 4U> cosineSkewedFolds{};
};

// Packs up to 12 independent stratigraphic axis angles into 4-wide Google Highway SIMD batches with zero wasted lanes.
[[nodiscard]] inline StratigraphicWarpTrigOutputs evaluateStratigraphicWarpTrigHighway(
    std::size_t activeAxisCount, bool needLimbSines, bool hasFolds, bool hasFaults, double relativeElevationMeters,
    const std::array<double, 4U>& rawDipMeters, const std::array<double, 4U>& limbAngles,
    const std::array<double, 4U>& strikeLimbAngles, const std::array<double, 4U>& plungeAngles,
    const std::array<double, 4U>& faultBendAngles, const PreparedGeologicalRecipeConstants& constants) noexcept {
    StratigraphicWarpTrigOutputs outputs{};
    if (activeAxisCount == 1U) {
        alignas(32) const std::array<double, 4U> packedAngles{
            needLimbSines ? limbAngles[0U] : 0.0,
            strikeLimbAngles[0U],
            hasFolds ? plungeAngles[0U] : 0.0,
            hasFaults ? faultBendAngles[0U] : 0.0,
        };
        alignas(32) std::array<double, 4U> packedSines{};
        evaluateQuadSineHighway(packedAngles.data(), packedSines.data());
        outputs.sineLimbs[0U] = packedSines[0U];
        outputs.sineStrikeLimbs[0U] = packedSines[1U];
        outputs.sinePlunges[0U] = packedSines[2U];
        outputs.sineFaultBends[0U] = packedSines[3U];
        if (hasFolds) {
            const double strikePlungeMeters = 0.22 * constants.foldWavelengthMeters * outputs.sinePlunges[0U];
            outputs.rawFoldAngles[0U] =
                constants.foldWaveNumber *
                (rawDipMeters[0U] + strikePlungeMeters + constants.axialShearCoefficient * relativeElevationMeters);
            outputs.sineRawFolds[0U] = evaluateSingleSineHighway(outputs.rawFoldAngles[0U]);
            outputs.skewedFoldAngles[0U] =
                outputs.rawFoldAngles[0U] + constants.asymmetryFactor * outputs.sineRawFolds[0U];
            double unusedSine = 0.0;
            double unusedCosine = 0.0;
            evaluatePairSinCosHighway(outputs.skewedFoldAngles[0U], 0.0, outputs.sineSkewedFolds[0U], unusedSine,
                                      outputs.cosineSkewedFolds[0U], unusedCosine);
        }
        return outputs;
    }

    if (!needLimbSines && !hasFolds && !hasFaults) {
        evaluateQuadSineHighway(strikeLimbAngles.data(), outputs.sineStrikeLimbs.data());
        return outputs;
    }

    alignas(32) const std::array<double, 4U> firstBatch{limbAngles[0U], limbAngles[1U], limbAngles[2U],
                                                        strikeLimbAngles[0U]};
    alignas(32) std::array<double, 4U> firstSines{};
    evaluateQuadSineHighway(firstBatch.data(), firstSines.data());
    outputs.sineLimbs[0U] = firstSines[0U];
    outputs.sineLimbs[1U] = firstSines[1U];
    outputs.sineLimbs[2U] = firstSines[2U];
    outputs.sineStrikeLimbs[0U] = firstSines[3U];

    alignas(32) const std::array<double, 4U> secondBatch{
        strikeLimbAngles[1U],
        strikeLimbAngles[2U],
        hasFolds ? plungeAngles[0U] : (hasFaults ? faultBendAngles[0U] : 0.0),
        hasFolds ? plungeAngles[1U] : (hasFaults ? faultBendAngles[1U] : 0.0),
    };
    alignas(32) std::array<double, 4U> secondSines{};
    evaluateQuadSineHighway(secondBatch.data(), secondSines.data());
    outputs.sineStrikeLimbs[1U] = secondSines[0U];
    outputs.sineStrikeLimbs[2U] = secondSines[1U];
    if (hasFolds && hasFaults) {
        outputs.sinePlunges[0U] = secondSines[2U];
        outputs.sinePlunges[1U] = secondSines[3U];
        alignas(32) const std::array<double, 4U> thirdBatch{plungeAngles[2U], faultBendAngles[0U], faultBendAngles[1U],
                                                            faultBendAngles[2U]};
        alignas(32) std::array<double, 4U> thirdSines{};
        evaluateQuadSineHighway(thirdBatch.data(), thirdSines.data());
        outputs.sinePlunges[2U] = thirdSines[0U];
        outputs.sineFaultBends[0U] = thirdSines[1U];
        outputs.sineFaultBends[1U] = thirdSines[2U];
        outputs.sineFaultBends[2U] = thirdSines[3U];
    } else if (hasFolds) {
        outputs.sinePlunges[0U] = secondSines[2U];
        outputs.sinePlunges[1U] = secondSines[3U];
        outputs.sinePlunges[2U] = evaluateSingleSineHighway(plungeAngles[2U]);
    } else if (hasFaults) {
        outputs.sineFaultBends[0U] = secondSines[2U];
        outputs.sineFaultBends[1U] = secondSines[3U];
        outputs.sineFaultBends[2U] = evaluateSingleSineHighway(faultBendAngles[2U]);
    }

    if (hasFolds) {
        for (std::size_t bindingIndex = 0U; bindingIndex < activeAxisCount; ++bindingIndex) {
            const double strikePlungeMeters = 0.22 * constants.foldWavelengthMeters * outputs.sinePlunges[bindingIndex];
            outputs.rawFoldAngles[bindingIndex] =
                constants.foldWaveNumber * (rawDipMeters[bindingIndex] + strikePlungeMeters +
                                            constants.axialShearCoefficient * relativeElevationMeters);
        }
        evaluateQuadSineHighway(outputs.rawFoldAngles.data(), outputs.sineRawFolds.data());
        for (std::size_t bindingIndex = 0U; bindingIndex < activeAxisCount; ++bindingIndex) {
            outputs.skewedFoldAngles[bindingIndex] =
                outputs.rawFoldAngles[bindingIndex] + constants.asymmetryFactor * outputs.sineRawFolds[bindingIndex];
        }
        evaluateQuadSinCosHighway(outputs.skewedFoldAngles.data(), outputs.sineSkewedFolds.data(),
                                  outputs.cosineSkewedFolds.data());
    }
    return outputs;
}

} // namespace derivean::engine::terrainArchetypes::detail
