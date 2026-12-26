#pragma once

#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"
#include "surface-relief/fn/EvaluateVegetatedHillslopeRelief.hpp"
#include "surface-relief/fn/InternalTectonicLocalFrame.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceExplorer::detail {

struct TectonicComponentContribution {
    double elevationMeters = 0.0;
    double basinFloorOffsetMeters = 0.0;
    glm::dvec2 basinFloorOffsetGradientEastNorth{0.0, 0.0};
    glm::dvec2 gradientEastNorth{0.0, 0.0};
    double activity = 0.0;
    ScalarTangentGradient activityMask{};
};

[[nodiscard]] inline double evaluateBiotCrustalWavelengthScale(double crustalThicknessMeters) noexcept {
    const double safeThickness = std::isfinite(crustalThicknessMeters) ? crustalThicknessMeters : 7'000.0;
    return std::clamp(
        tectonicBiotWavelengthBaseScale +
            tectonicBiotWavelengthSpanScale * evaluateTectonicRamp(tectonicBiotCrustalThicknessMeters, safeThickness),
        tectonicBiotWavelengthBaseScale, tectonicBiotWavelengthBaseScale + tectonicBiotWavelengthSpanScale);
}

[[nodiscard]] inline ScalarTangentGradient evaluateRegionalProvinceAmplitudeScale(
    const SphericalTangentVector& worldPoint, std::uint64_t seed) noexcept {
    const ScalarTangentGradient provinceNoise = evaluateProjectedQuinticNoise(
        worldPoint, tectonicProvinceModulationInverseWavelengthMeters, seed ^ tectonicProvinceModulationSeedSalt);
    const TectonicRampValueAndSlope provinceRamp =
        evaluateTectonicRampWithSlope(tectonicProvinceModulationNoiseBounds, provinceNoise.value);
    return {tectonicProvinceAmplitudeMinimumScale + tectonicProvinceAmplitudeSpanScale * provinceRamp.value,
            (tectonicProvinceAmplitudeSpanScale * provinceRamp.slope) * provinceNoise.gradientEastNorth};
}

[[nodiscard]] inline TectonicComponentContribution evaluateOrogenicFoldBelt(
    const TectonicLocalFrame& frame, double glacierSharpening, double subaerialAlpine, double felsicCompetence,
    double wavelengthScale, const ScalarTangentGradient& provinceScale,
    const VegetatedHillslopeSmoothingContext& hillslope = {}) noexcept {
    const double inverseWavelengthScale = 1.0 / wavelengthScale;
    const double effectiveCompetence = felsicCompetence * wavelengthScale;
    const double zeroMeanOffsetMeters =
        effectiveCompetence * (tectonicOrogenBaseMeanMeters - tectonicOrogenGlacierMeanShiftMeters * glacierSharpening +
                               (subaerialAlpine - 1.0) * tectonicOrogenSubaerialMeanShiftMeters);
    const ScalarTangentGradient massifSignal = evaluateStrikeAlignedNoise(
        frame.worldPoint, tectonicMassifEnvelopeWavelengthMeters, tectonicMassifEnvelopeInverseWavelengthMeters,
        frame.strikeAxis, frame.effectiveCoherence, frame.effectiveCoherenceGradient,
        frame.seed ^ tectonicMassifEnvelopeSeedSalt);
    const TectonicRampValueAndSlope massifRamp =
        evaluateTectonicRampWithSlope(tectonicMassifEnvelopeBounds, massifSignal.value);
    const ScalarTangentGradient massifEnvelope{massifRamp.value, massifRamp.slope * massifSignal.gradientEastNorth};
    const double scaledBasinOffset = -provinceScale.value * zeroMeanOffsetMeters;
    const glm::dvec2 scaledBasinGradient = (-zeroMeanOffsetMeters) * provinceScale.gradientEastNorth;
    if (!(massifEnvelope.value > 0.0)) {
        return {.elevationMeters = scaledBasinOffset,
                .basinFloorOffsetMeters = scaledBasinOffset,
                .basinFloorOffsetGradientEastNorth = scaledBasinGradient,
                .gradientEastNorth = scaledBasinGradient,
                .activity = 0.0,
                .activityMask = massifEnvelope};
    }

    const double baseSharpness = hillslope.soilMantleSmoothingWeight > 0.0
                                     ? (tectonicOrogenBaseRidgeSharpness * hillslope.orogenRidgeSharpnessScale)
                                     : tectonicOrogenBaseRidgeSharpness;
    const double sharpness = baseSharpness + tectonicOrogenGlacierSharpnessBoost * glacierSharpening;
    const double angularWeight = hillslope.soilMantleSmoothingWeight > 0.0
                                     ? (tectonicRidgeAngularWeight * hillslope.orogenRidgeAngularBlendScale)
                                     : tectonicRidgeAngularWeight;
    // Tighter C-infinity ridge crease on bare un-vegetated / glaciated bedrock; rounded on soil-mantled rolling hills.
    const double bareCreaseFloor =
        tectonicRidgeBareCreaseFloor - tectonicRidgeGlacierCreaseTightening * glacierSharpening;
    const double ridgeCreaseFloor =
        hillslope.soilMantleSmoothingWeight > 0.0
            ? (bareCreaseFloor + (tectonicRidgeCreaseFloor - bareCreaseFloor) * hillslope.soilMantleSmoothingWeight)
            : bareCreaseFloor;
    const double decayRate = tectonicRidgeExponentialScale * std::sqrt(sharpness);
    const auto& primary = tectonicOrogenOctaves[0U];
    const ScalarTangentGradient baseZero = evaluateStrikeAlignedNoise(
        frame.worldPoint, primary.wavelengthMeters * wavelengthScale,
        primary.inverseWavelengthMeters * inverseWavelengthScale, frame.strikeAxis, frame.effectiveCoherence,
        frame.effectiveCoherenceGradient, frame.seed ^ primary.seedSalt);
    const ScalarTangentGradient ridgeZero =
        evaluateSmoothRidge(baseZero, sharpness, decayRate, angularWeight, ridgeCreaseFloor);
    const double primaryAmplitude = primary.amplitudeMeters * effectiveCompetence;
    double massifHeightMeters = primaryAmplitude * ridgeZero.value;
    glm::dvec2 massifHeightGradient = primaryAmplitude * ridgeZero.gradientEastNorth;
    double ridgeActivity = 0.0;

    for (std::size_t index = 1U; index < tectonicOrogenOctaves.size(); ++index) {
        const auto& octave = tectonicOrogenOctaves[index];
        // Biot (1961) lithospheric thickness controls macro/meso fold wavelengths; sub-km ridges retain rock-mechanics
        // scale.
        const double octaveScale =
            index == 1U ? wavelengthScale : (index == 2U ? (0.50 + 0.50 * wavelengthScale) : 1.0);
        const double scaledWavelength = octave.wavelengthMeters * octaveScale;
        const double scaledInverseWavelength = octave.inverseWavelengthMeters / octaveScale;
        const double warpScale = octave.polarityWarpRatio * scaledWavelength;
        const double slopeWarp = index == 1U ? (0.16 * scaledWavelength) : 0.0;
        SphericalTangentVector position =
            offsetSpatialPoint(frame.worldPoint, frame.polarityVector, warpScale * (ridgeZero.value - 0.40),
                               warpScale * ridgeZero.gradientEastNorth);
        if (slopeWarp > 0.0) {
            position = offsetSpatialPoint(position, frame.macroSlopeDirection, slopeWarp * baseZero.value,
                                          slopeWarp * baseZero.gradientEastNorth);
        }
        const ScalarTangentGradient signal =
            index == 1U
                ? evaluateTwoTapStrikeAlignedNoise(position, scaledWavelength, scaledInverseWavelength,
                                                   frame.strikeAxis, frame.effectiveCoherence,
                                                   frame.effectiveCoherenceGradient, frame.seed ^ octave.seedSalt)
                : evaluateProjectedQuinticNoise(position, scaledInverseWavelength, frame.seed ^ octave.seedSalt);
        const ScalarTangentGradient ridge =
            evaluateSmoothRidge(signal, sharpness, decayRate, angularWeight, ridgeCreaseFloor);
        const double hillslopeRetention = index == 1U ? hillslope.orogenMesoSubRidgeRetention
                                                      : (index == 2U ? hillslope.orogenMediumSubRidgeRetention
                                                                     : hillslope.orogenFineSubRidgeRetention);
        const double rawAmplitude =
            octave.amplitudeMeters * effectiveCompetence * (index == 3U ? (0.35 + 0.65 * subaerialAlpine) : 1.0);
        const double amplitude =
            hillslope.soilMantleSmoothingWeight > 0.0 ? (rawAmplitude * hillslopeRetention) : rawAmplitude;
        const double modulation = octave.modulationBase + octave.modulationGain * ridgeZero.value;
        massifHeightMeters += amplitude * modulation * ridge.value;
        massifHeightGradient += amplitude * (modulation * ridge.gradientEastNorth +
                                             (octave.modulationGain * ridge.value) * ridgeZero.gradientEastNorth);
        ridgeActivity += index < 3U ? (0.5 * ridge.value) : 0.0;
    }
    const double rawElevation = massifEnvelope.value * massifHeightMeters - zeroMeanOffsetMeters;
    const glm::dvec2 rawGradient =
        massifEnvelope.value * massifHeightGradient + massifHeightMeters * massifEnvelope.gradientEastNorth;
    return {.elevationMeters = provinceScale.value * rawElevation,
            .basinFloorOffsetMeters = scaledBasinOffset,
            .basinFloorOffsetGradientEastNorth = scaledBasinGradient,
            .gradientEastNorth = provinceScale.value * rawGradient + rawElevation * provinceScale.gradientEastNorth,
            .activity = massifEnvelope.value * ridgeActivity,
            .activityMask = massifEnvelope};
}

[[nodiscard]] inline TectonicComponentContribution evaluateSteppedScarpPair(
    const TectonicLocalFrame& frame, const TectonicSteppedScarpDescriptor& descriptor,
    double secondaryScarpRetention = 1.0) noexcept {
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
    const ScalarTangentGradient signalZero =
        descriptor.useFourTapPrimaryStrike
            ? evaluateStrikeAlignedNoise(frame.worldPoint, descriptor.primaryWavelengthMeters,
                                         descriptor.primaryInverseWavelengthMeters, frame.strikeAxis,
                                         frame.effectiveCoherence, frame.effectiveCoherenceGradient,
                                         frame.seed ^ descriptor.primarySeedSalt)
            : evaluateTwoTapStrikeAlignedNoise(frame.worldPoint, descriptor.primaryWavelengthMeters,
                                               descriptor.primaryInverseWavelengthMeters, frame.strikeAxis,
                                               frame.effectiveCoherence, frame.effectiveCoherenceGradient,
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
    const double secondaryGain = secondaryScarpRetention < 1.0
                                     ? (descriptor.secondaryAmplitudeMeters * secondaryScarpRetention)
                                     : descriptor.secondaryAmplitudeMeters;
    const double tilt = descriptor.primaryTiltSlope;
    return {.elevationMeters = primaryGain * (stepZero.elevationMeters - tilt * signalZero.value) +
                               secondaryGain * secondaryGateValue * secondary.elevationMeters,
            .gradientEastNorth = primaryGain * (stepZero.gradientEastNorth - tilt * signalZero.gradientEastNorth) +
                                 secondaryGain * (secondaryGateValue * secondary.gradientEastNorth +
                                                  secondary.elevationMeters * secondaryGateGradient),
            .activity = std::max(stepZero.activity, descriptor.secondaryActivityWeight * secondary.activity),
            .activityMask = stepZero.activityMask};
}

[[nodiscard]] inline TectonicComponentContribution evaluateSecondaryStrikeFracturedCragRib(
    const TectonicLocalFrame& frame, const ScalarTangentGradient& primarySignal,
    double secondaryAmplitudeMeters) noexcept {
    const double cuestaWarpMeters = tectonicSecondaryCragPolarityWarpRatio * tectonicSecondaryCragWavelengthMeters;
    const SphericalTangentVector ribPosition =
        offsetSpatialPoint(frame.worldPoint, frame.polarityVector, cuestaWarpMeters * primarySignal.value,
                           cuestaWarpMeters * primarySignal.gradientEastNorth);
    const ScalarTangentGradient signal = evaluateTwoTapStrikeAlignedNoise(
        ribPosition, tectonicSecondaryCragWavelengthMeters, tectonicSecondaryCragInverseWavelengthMeters,
        frame.strikeAxis, frame.effectiveCoherence, frame.effectiveCoherenceGradient,
        frame.seed ^ tectonicSecondaryCragSeedSalt);
    const double creaseRoot = std::sqrt(signal.value * signal.value + tectonicSecondaryCragCreaseFloorSquared);
    const double creaseValue = (1.0 - creaseRoot) - tectonicSecondaryCragMeanOffset;
    const double creaseSlope = -signal.value / creaseRoot;
    const double bevelDenominator = 1.0 + 5.0 * signal.value * signal.value;
    const double inverseBevelRoot = 1.0 / std::sqrt(bevelDenominator);
    const double bevelValue = tectonicSecondaryCragCuestaBevelWeight * signal.value * inverseBevelRoot;
    const double bevelSlope = tectonicSecondaryCragCuestaBevelWeight * inverseBevelRoot / bevelDenominator;
    return {.elevationMeters = secondaryAmplitudeMeters * (creaseValue + bevelValue),
            .gradientEastNorth = (secondaryAmplitudeMeters * (creaseSlope + bevelSlope)) * signal.gradientEastNorth,
            .activity = clampTectonicUnit(1.0 - creaseRoot)};
}

[[nodiscard]] inline TectonicComponentContribution evaluateAngularRockCrags(
    const TectonicLocalFrame& frame, double primaryAmplitudeMeters, double secondaryAmplitudeMeters,
    double secondaryRibGateValue, glm::dvec2 secondaryRibGateGradient) noexcept {
    const ScalarTangentGradient signal = evaluateProjectedQuinticNoise(
        frame.worldPoint, tectonicCragInverseWavelengthMeters, frame.seed ^ tectonicCragSeedSalt);
    const double creaseRoot = std::sqrt(signal.value * signal.value + tectonicCragCreaseFloorSquared);
    const double creaseValue = (1.0 - creaseRoot) - tectonicCragMeanOffset;
    const double creaseSlope = -signal.value / creaseRoot;
    const double bevelDenominator = 1.0 + 4.0 * signal.value * signal.value;
    const double inverseBevelRoot = 1.0 / std::sqrt(bevelDenominator);
    const double bevelValue = tectonicCragFacetBevelWeight * signal.value * inverseBevelRoot;
    const double bevelSlope = tectonicCragFacetBevelWeight * inverseBevelRoot / bevelDenominator;
    double elevationMeters = primaryAmplitudeMeters * (creaseValue + bevelValue);
    glm::dvec2 gradientEastNorth = (primaryAmplitudeMeters * (creaseSlope + bevelSlope)) * signal.gradientEastNorth;
    double activity = clampTectonicUnit(1.0 - creaseRoot);
    if (secondaryRibGateValue > 0.0 && secondaryAmplitudeMeters > 0.0) {
        const TectonicComponentContribution rib =
            evaluateSecondaryStrikeFracturedCragRib(frame, signal, secondaryAmplitudeMeters);
        elevationMeters += secondaryRibGateValue * rib.elevationMeters;
        gradientEastNorth +=
            secondaryRibGateValue * rib.gradientEastNorth + rib.elevationMeters * secondaryRibGateGradient;
        activity = std::max(activity, secondaryRibGateValue * rib.activity);
    }
    return {.elevationMeters = elevationMeters, .gradientEastNorth = gradientEastNorth, .activity = activity};
}

} // namespace derivean::engine::surfaceExplorer::detail
