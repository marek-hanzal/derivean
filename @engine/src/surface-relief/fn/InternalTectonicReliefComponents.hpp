#pragma once

#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceExplorer::detail {

struct TectonicComponentContribution {
    double elevationMeters = 0.0;
    double basinFloorOffsetMeters = 0.0;
    glm::dvec2 gradientEastNorth{0.0, 0.0};
    double activity = 0.0;
    ScalarTangentGradient activityMask{};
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
    const double zeroMeanOffsetMeters =
        felsicCompetence * (tectonicOrogenBaseMeanMeters - tectonicOrogenGlacierMeanShiftMeters * glacierSharpening +
                            (subaerialAlpine - 1.0) * tectonicOrogenSubaerialMeanShiftMeters);
    const ScalarTangentGradient massifSignal = evaluateStrikeAlignedNoise(
        frame.worldPoint, tectonicMassifEnvelopeWavelengthMeters, tectonicMassifEnvelopeInverseWavelengthMeters,
        frame.strikeAxis, frame.effectiveCoherence, frame.effectiveCoherenceGradient,
        frame.seed ^ tectonicMassifEnvelopeSeedSalt);
    const TectonicRampValueAndSlope massifRamp =
        evaluateTectonicRampWithSlope(tectonicMassifEnvelopeBounds, massifSignal.value);
    const ScalarTangentGradient massifEnvelope{massifRamp.value, massifRamp.slope * massifSignal.gradientEastNorth};
    if (!(massifEnvelope.value > 0.0)) {
        return {.elevationMeters = -zeroMeanOffsetMeters,
                .basinFloorOffsetMeters = -zeroMeanOffsetMeters,
                .gradientEastNorth = {0.0, 0.0},
                .activity = 0.0,
                .activityMask = massifEnvelope};
    }

    const double sharpness = tectonicOrogenBaseRidgeSharpness + tectonicOrogenGlacierSharpnessBoost * glacierSharpening;
    const double decayRate = tectonicRidgeExponentialScale * std::sqrt(sharpness);
    const auto& primary = tectonicOrogenOctaves[0U];
    const ScalarTangentGradient baseZero = evaluateStrikeAlignedNoise(
        frame.worldPoint, primary.wavelengthMeters, primary.inverseWavelengthMeters, frame.strikeAxis,
        frame.effectiveCoherence, frame.effectiveCoherenceGradient, frame.seed ^ primary.seedSalt);
    const ScalarTangentGradient ridgeZero = evaluateSmoothRidge(baseZero, sharpness, decayRate);
    const double primaryAmplitude = primary.amplitudeMeters * felsicCompetence;
    double massifHeightMeters = primaryAmplitude * ridgeZero.value;
    glm::dvec2 massifHeightGradient = primaryAmplitude * ridgeZero.gradientEastNorth;
    double ridgeActivity = 0.0;

    for (std::size_t index = 1U; index < tectonicOrogenOctaves.size(); ++index) {
        const auto& octave = tectonicOrogenOctaves[index];
        const double warpScale = octave.polarityWarpRatio * octave.wavelengthMeters;
        const double slopeWarp = index == 1U ? (0.16 * octave.wavelengthMeters) : 0.0;
        SphericalTangentVector position =
            offsetSpatialPoint(frame.worldPoint, frame.polarityVector, warpScale * (ridgeZero.value - 0.40),
                               warpScale * ridgeZero.gradientEastNorth);
        if (slopeWarp > 0.0) {
            position = offsetSpatialPoint(position, frame.macroSlopeDirection, slopeWarp * baseZero.value,
                                          slopeWarp * baseZero.gradientEastNorth);
        }
        const ScalarTangentGradient signal =
            evaluateProjectedQuinticNoise(position, octave.inverseWavelengthMeters, frame.seed ^ octave.seedSalt);
        const ScalarTangentGradient ridge = evaluateSmoothRidge(signal, sharpness, decayRate);
        const double amplitude =
            octave.amplitudeMeters * felsicCompetence * (index == 3U ? (0.35 + 0.65 * subaerialAlpine) : 1.0);
        const double modulation = octave.modulationBase + octave.modulationGain * ridgeZero.value;
        massifHeightMeters += amplitude * modulation * ridge.value;
        massifHeightGradient += amplitude * (modulation * ridge.gradientEastNorth +
                                             (octave.modulationGain * ridge.value) * ridgeZero.gradientEastNorth);
        ridgeActivity += index < 3U ? (0.5 * ridge.value) : 0.0;
    }
    return {.elevationMeters = massifEnvelope.value * massifHeightMeters - zeroMeanOffsetMeters,
            .basinFloorOffsetMeters = -zeroMeanOffsetMeters,
            .gradientEastNorth =
                massifEnvelope.value * massifHeightGradient + massifHeightMeters * massifEnvelope.gradientEastNorth,
            .activity = massifEnvelope.value * ridgeActivity,
            .activityMask = massifEnvelope};
}

[[nodiscard]] inline TectonicComponentContribution evaluateSteppedScarpPair(
    const TectonicLocalFrame& frame, const TectonicSteppedScarpDescriptor& descriptor) noexcept {
    const auto evaluateStep = [](const ScalarTangentGradient& input, double steepness) noexcept {
        const double scaled = steepness * input.value;
        const double inverseMagnitude = 1.0 / std::sqrt(1.0 + scaled * scaled);
        const double activity = inverseMagnitude * inverseMagnitude;
        const glm::dvec2 activityGradient = (-2.0 * steepness * scaled * activity * activity) * input.gradientEastNorth;
        return TectonicComponentContribution{.elevationMeters = scaled * inverseMagnitude,
                                             .gradientEastNorth =
                                                 (steepness * activity * inverseMagnitude) * input.gradientEastNorth,
                                             .activity = activity,
                                             .activityMask = {activity, activityGradient}};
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
        const double faultDecayRate = tectonicRidgeExponentialScale * std::sqrt(tectonicFaultShearRidgeSharpness);
        const ScalarTangentGradient ridge =
            evaluateSmoothRidge(signalOne, tectonicFaultShearRidgeSharpness, faultDecayRate);
        const double weight = descriptor.secondaryRidgeWeight;
        secondary.elevationMeters =
            (1.0 - weight) * secondary.elevationMeters + weight * (ridge.value - tectonicFaultShearRidgeMean);
        secondary.gradientEastNorth = (1.0 - weight) * secondary.gradientEastNorth + weight * ridge.gradientEastNorth;
    }
    const double secondaryGateValue = 0.15 + 0.85 * stepZero.activityMask.value;
    const glm::dvec2 secondaryGateGradient = 0.85 * stepZero.activityMask.gradientEastNorth;
    const double primaryGain = descriptor.primaryAmplitudeMeters;
    const double secondaryGain = descriptor.secondaryAmplitudeMeters;
    const double tilt = descriptor.primaryTiltSlope;
    return {.elevationMeters = primaryGain * (stepZero.elevationMeters - tilt * signalZero.value) +
                               secondaryGain * secondaryGateValue * secondary.elevationMeters,
            .gradientEastNorth = primaryGain * (stepZero.gradientEastNorth - tilt * signalZero.gradientEastNorth) +
                                 secondaryGain * (secondaryGateValue * secondary.gradientEastNorth +
                                                  secondary.elevationMeters * secondaryGateGradient),
            .activity = std::max(stepZero.activity, descriptor.secondaryActivityWeight * secondary.activity),
            .activityMask = stepZero.activityMask};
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
    return {.elevationMeters = amplitudeMeters * (creaseValue + bevelValue),
            .gradientEastNorth = (amplitudeMeters * (creaseSlope + bevelSlope)) * signal.gradientEastNorth,
            .activity = clampTectonicUnit(1.0 - creaseRoot)};
}

} // namespace derivean::engine::surfaceExplorer::detail
