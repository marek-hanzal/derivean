#pragma once

#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceExplorer::detail {

struct TectonicComponentContribution {
    double elevationMeters = 0.0;
    glm::dvec2 gradientEastNorth{0.0, 0.0};
    double activity = 0.0;
};

struct TectonicLocalFrame {
    SphericalTangentVector worldPoint{};
    SphericalTangentVector strikeAxis{};
    SphericalTangentVector polarityVector{};
    SphericalTangentVector macroSlopeDirection{};
    double effectiveCoherence = 1.0;
    glm::dvec2 effectiveCoherenceGradient{0.0, 0.0};
    std::uint64_t seed = tectonicDefaultSeedSalt;
};

[[nodiscard]] inline TectonicComponentContribution evaluateOrogenicFoldBelt(const TectonicLocalFrame& frame,
                                                                            double glacierSharpening,
                                                                            double subaerialAlpine,
                                                                            double felsicCompetence) noexcept {
    const double sharpness = tectonicOrogenBaseRidgeSharpness + tectonicOrogenGlacierSharpnessBoost * glacierSharpening;
    const double ridgeMean = tectonicOrogenBaseRidgeMean - tectonicOrogenGlacierRidgeMeanShift * glacierSharpening;
    const auto& primary = tectonicOrogenOctaves[0U];
    const ScalarTangentGradient baseZero = evaluateStrikeAlignedNoise(
        frame.worldPoint, primary.wavelengthMeters, primary.inverseWavelengthMeters, frame.strikeAxis,
        frame.effectiveCoherence, frame.effectiveCoherenceGradient, frame.seed ^ primary.seedSalt);
    const ScalarTangentGradient ridgeZero = evaluateSmoothRidge(baseZero, sharpness);
    const double centeredZero = ridgeZero.value - ridgeMean;
    const double primaryAmplitude = primary.amplitudeMeters * felsicCompetence;
    TectonicComponentContribution output{primaryAmplitude * centeredZero,
                                         primaryAmplitude * ridgeZero.gradientEastNorth, 0.0};

    for (std::size_t index = 1U; index < tectonicOrogenOctaves.size(); ++index) {
        const auto& octave = tectonicOrogenOctaves[index];
        const double warpScale = octave.polarityWarpRatio * octave.wavelengthMeters;
        const double slopeWarp = index == 1U ? (0.16 * octave.wavelengthMeters) : 0.0;
        SphericalTangentVector position = offsetSpatialPoint(
            frame.worldPoint, frame.polarityVector, warpScale * centeredZero, warpScale * ridgeZero.gradientEastNorth);
        if (slopeWarp > 0.0) {
            position = offsetSpatialPoint(position, frame.macroSlopeDirection, slopeWarp * baseZero.value,
                                          slopeWarp * baseZero.gradientEastNorth);
        }
        const ScalarTangentGradient signal =
            evaluateProjectedQuinticNoise(position, octave.inverseWavelengthMeters, frame.seed ^ octave.seedSalt);
        const ScalarTangentGradient ridge = evaluateSmoothRidge(signal, sharpness);
        const double centered = ridge.value - ridgeMean;
        const double amplitude =
            octave.amplitudeMeters * felsicCompetence * (index == 3U ? (0.35 + 0.65 * subaerialAlpine) : 1.0);
        const double modulation = octave.modulationBase + octave.modulationGain * ridgeZero.value;
        output.elevationMeters += amplitude * modulation * centered;
        output.gradientEastNorth += amplitude * (modulation * ridge.gradientEastNorth +
                                                 (octave.modulationGain * centered) * ridgeZero.gradientEastNorth);
        output.activity += index < 3U ? (0.5 * ridge.value) : 0.0;
    }
    return output;
}

[[nodiscard]] inline TectonicComponentContribution evaluateSteppedScarpPair(
    const TectonicLocalFrame& frame, const TectonicSteppedScarpDescriptor& descriptor) noexcept {
    const auto evaluateStep = [](const ScalarTangentGradient& input, double steepness) noexcept {
        const double scaled = steepness * input.value;
        const double inverseMagnitude = 1.0 / std::sqrt(1.0 + scaled * scaled);
        const double activity = inverseMagnitude * inverseMagnitude;
        return TectonicComponentContribution{
            scaled * inverseMagnitude, (steepness * activity * inverseMagnitude) * input.gradientEastNorth, activity};
    };
    const ScalarTangentGradient signalZero = evaluateStrikeAlignedNoise(
        frame.worldPoint, descriptor.primaryWavelengthMeters, descriptor.primaryInverseWavelengthMeters,
        frame.strikeAxis, frame.effectiveCoherence, frame.effectiveCoherenceGradient,
        frame.seed ^ descriptor.primarySeedSalt);
    const TectonicComponentContribution stepZero = evaluateStep(signalZero, descriptor.primaryStepSteepness);
    const double warpScale = descriptor.secondaryWarpRatio * descriptor.secondaryWavelengthMeters;
    const SphericalTangentVector positionOne =
        offsetSpatialPoint(frame.worldPoint, frame.polarityVector, warpScale * stepZero.elevationMeters,
                           warpScale * stepZero.gradientEastNorth);
    const ScalarTangentGradient signalOne = evaluateProjectedQuinticNoise(
        positionOne, descriptor.secondaryInverseWavelengthMeters, frame.seed ^ descriptor.secondarySeedSalt);
    TectonicComponentContribution secondary = evaluateStep(signalOne, descriptor.secondaryStepSteepness);
    if (descriptor.secondaryRidgeWeight > 0.0) {
        const ScalarTangentGradient ridge = evaluateSmoothRidge(signalOne, tectonicFaultShearRidgeSharpness);
        const double weight = descriptor.secondaryRidgeWeight;
        secondary.elevationMeters =
            (1.0 - weight) * secondary.elevationMeters + weight * (ridge.value - tectonicFaultShearRidgeMean);
        secondary.gradientEastNorth = (1.0 - weight) * secondary.gradientEastNorth + weight * ridge.gradientEastNorth;
    }
    const double primaryGain = descriptor.primaryAmplitudeMeters;
    const double secondaryGain = descriptor.secondaryAmplitudeMeters;
    const double tilt = descriptor.primaryTiltSlope;
    return {primaryGain * (stepZero.elevationMeters - tilt * signalZero.value) +
                secondaryGain * secondary.elevationMeters,
            primaryGain * (stepZero.gradientEastNorth - tilt * signalZero.gradientEastNorth) +
                secondaryGain * secondary.gradientEastNorth,
            std::max(stepZero.activity, descriptor.secondaryActivityWeight * secondary.activity)};
}

[[nodiscard]] inline TectonicComponentContribution evaluateAngularRockCrags(const SphericalTangentVector& worldPoint,
                                                                            double amplitudeMeters,
                                                                            std::uint64_t seed) noexcept {
    const ScalarTangentGradient signal =
        evaluateProjectedQuinticNoise(worldPoint, tectonicCragInverseWavelengthMeters, seed ^ tectonicCragSeedSalt);
    const double creaseRoot = std::sqrt(signal.value * signal.value + tectonicCragCreaseFloorSquared);
    const double creaseValue = (1.0 - creaseRoot) - tectonicCragMeanOffset;
    const double creaseSlope = -signal.value / creaseRoot;
    const double bevelDenominator = 1.0 + 4.0 * signal.value * signal.value;
    const double inverseBevelRoot = 1.0 / std::sqrt(bevelDenominator);
    const double bevelValue = tectonicCragFacetBevelWeight * signal.value * inverseBevelRoot;
    const double bevelSlope = tectonicCragFacetBevelWeight * inverseBevelRoot / bevelDenominator;
    return {amplitudeMeters * (creaseValue + bevelValue),
            (amplitudeMeters * (creaseSlope + bevelSlope)) * signal.gradientEastNorth,
            clampTectonicUnit(1.0 - creaseRoot)};
}

} // namespace derivean::engine::surfaceExplorer::detail
