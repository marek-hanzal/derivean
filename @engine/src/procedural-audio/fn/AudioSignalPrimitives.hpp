#pragma once

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/schema/AudioFilterState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <utility>

namespace derivean::engine::proceduralAudio {

// Deterministic SplitMix64 mixing step yielding uniform floating-point samples in [0.0, 1.0).
[[nodiscard]] inline double nextUniformRandomUnit(AudioNoiseGeneratorState& state) noexcept {
    state.randomState += 0x9E3779B97F4A7C15ULL;
    std::uint64_t mixed = state.randomState;
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    mixed = mixed ^ (mixed >> 31U);
    return static_cast<double>(mixed >> 11U) * (1.0 / 9007199254740992.0);
}

[[nodiscard]] inline float nextWhiteNoiseSample(AudioNoiseGeneratorState& state) noexcept {
    return static_cast<float>(nextUniformRandomUnit(state) * 2.0 - 1.0);
}

// Paul Kellet (1999) 7-pole pink-noise shaping filter (-3 dB/octave, +-0.05 dB over 10 Hz .. 20 kHz; docs/credits.md).
[[nodiscard]] inline float nextPinkNoiseSample(AudioNoiseGeneratorState& state) noexcept {
    const float white = nextWhiteNoiseSample(state);
    state.pinkStageZero = 0.99886f * state.pinkStageZero + white * 0.0555179f;
    state.pinkStageOne = 0.99332f * state.pinkStageOne + white * 0.0750759f;
    state.pinkStageTwo = 0.96900f * state.pinkStageTwo + white * 0.1538520f;
    state.pinkStageThree = 0.86650f * state.pinkStageThree + white * 0.3104856f;
    state.pinkStageFour = 0.55000f * state.pinkStageFour + white * 0.5329522f;
    state.pinkStageFive = -0.7616f * state.pinkStageFive - white * 0.0168980f;
    const float pink = (state.pinkStageZero + state.pinkStageOne + state.pinkStageTwo + state.pinkStageThree +
                        state.pinkStageFour + state.pinkStageFive + state.pinkStageSix + white * 0.5362f) *
                       0.11f;
    state.pinkStageSix = white * 0.115926f;
    return pink;
}

// Leaky Brownian (red, -6 dB/octave) noise sample with DC bleed preventing unbounded random-walk drift.
[[nodiscard]] inline float nextBrownianNoiseSample(AudioNoiseGeneratorState& state) noexcept {
    const float white = nextWhiteNoiseSample(state);
    state.brownianAccumulator = std::clamp(state.brownianAccumulator * 0.992f + white * 0.085f, -1.5f, 1.5f);
    return state.brownianAccumulator;
}

// Simper / Cytomic (2013) & Zavalishin (2018) Topology-Preserving Transform zero-delay-feedback State-Variable Filter
// (docs/credits.md). Remains unconditionally stable during continuous real-time cutoff and quality-factor modulation.
[[nodiscard]] inline StateVariableFilterOutputs stepStateVariableFilter(StateVariableFilterState& filterState,
                                                                        float inputSample, float cutoffFrequencyHertz,
                                                                        float qualityFactor,
                                                                        float sampleRateHertz) noexcept {
    const float safeSampleRate = std::max(sampleRateHertz, 8'000.0f);
    const float clampedCutoff = std::clamp(cutoffFrequencyHertz, 12.0f, 0.44f * safeSampleRate);
    const float clampedQuality = std::clamp(qualityFactor, 0.5f, 24.0f);
    const float tangentGain = std::tan(std::numbers::pi_v<float> * clampedCutoff / safeSampleRate);
    const float dampingCoefficient = 1.0f / clampedQuality;
    const float denominatorInverse = 1.0f / (1.0f + tangentGain * (tangentGain + dampingCoefficient));
    const float coefficientTwo = tangentGain * denominatorInverse;
    const float coefficientThree = tangentGain * coefficientTwo;

    const float stageThree = inputSample - filterState.integratorTwo;
    const float bandpassSample = denominatorInverse * filterState.integratorOne + coefficientTwo * stageThree;
    const float lowpassSample =
        filterState.integratorTwo + coefficientTwo * filterState.integratorOne + coefficientThree * stageThree;
    filterState.integratorOne = 2.0f * bandpassSample - filterState.integratorOne;
    filterState.integratorTwo = 2.0f * lowpassSample - filterState.integratorTwo;
    const float highpassSample = inputSample - dampingCoefficient * bandpassSample - lowpassSample;
    return StateVariableFilterOutputs{
        .lowpass = lowpassSample,
        .bandpass = bandpassSample,
        .normalizedBandpass = dampingCoefficient * bandpassSample,
        .highpass = highpassSample,
    };
}

// Constant-power equal-loudness stereo panning gains for pan in [-1.0 (left), +1.0 (right)].
[[nodiscard]] inline std::pair<float, float> computeConstantPowerStereoGains(double stereoPan) noexcept {
    const double clampedPan = std::isfinite(stereoPan) ? std::clamp(stereoPan, -1.0, 1.0) : 0.0;
    const double angleRadians = (clampedPan + 1.0) * (0.25 * std::numbers::pi);
    return {static_cast<float>(std::cos(angleRadians)), static_cast<float>(std::sin(angleRadians))};
}

// Minnaert (1933) natural radial pulsation frequency f = (1 / (2 pi r)) * sqrt(3 * gamma * p_A / rho) [Hz].
[[nodiscard]] inline double computeMinnaertBubbleFrequencyHertz(
    double bubbleRadiusMeters, double ambientPressurePascals = standardAtmosphericPressurePascals,
    double liquidDensityKilogramsPerCubicMeter = referenceLiquidDensityKilogramsPerCubicMeter) noexcept {
    const double safeRadius = std::clamp(bubbleRadiusMeters, 1.0e-4, 0.1);
    const double safePressure = std::max(ambientPressurePascals, 100.0);
    const double safeDensity = std::max(liquidDensityKilogramsPerCubicMeter, 100.0);
    return (1.0 / (2.0 * std::numbers::pi * safeRadius)) *
           std::sqrt((3.0 * bubbleGasPolytropicExponent * safePressure) / safeDensity);
}

// van den Doel (2005) empirical thermal + viscous + radiative bubble decay rate d(r) = 0.13/r + 0.0072*r^(-3/2) [1/s].
[[nodiscard]] inline double computeVanDenDoelBubbleDampingPerSecond(double bubbleRadiusMeters) noexcept {
    const double safeRadius = std::clamp(bubbleRadiusMeters, 1.5e-4, 0.1);
    return (vanDenDoelBubbleLinearDampingConstantMetersPerSecond / safeRadius) +
           (vanDenDoelBubbleThermalDampingConstant * std::pow(safeRadius, -1.5));
}

// Smooth cubic saturation limiter keeping master stereo output strictly bounded inside (-0.985, +0.985).
[[nodiscard]] inline float applySoftPeakLimiter(float sample) noexcept {
    if (!std::isfinite(sample)) {
        return 0.0f;
    }
    return 0.98f * std::tanh(sample * (1.0f / 0.98f));
}

} // namespace derivean::engine::proceduralAudio
