#include "procedural-audio/fn/SynthesizeAerodynamicWind.hpp"

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/fn/AudioSignalPrimitives.hpp"
#include "surface-acoustics/fn/EvaluateAcousticSurfaceProperties.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::proceduralAudio {

void initializeAerodynamicWindState(AerodynamicWindState& state, std::uint64_t seed) noexcept {
    state = {};
    state.leftNoise.randomState = seed ^ 0xA0761D6478BD642FULL;
    state.rightNoise.randomState = seed ^ 0xE7037ED1A0B428DBULL;
    state.gustNoise.randomState = seed ^ 0x8EBC6AF09C88C6E3ULL;
}

StereoAudioSample synthesizeAerodynamicWindSample(AerodynamicWindState& state,
                                                  const ProceduralAudioSceneParameters& parameters,
                                                  float sampleRateHertz) noexcept {
    const float safeSampleRate = std::max(sampleRateHertz, 8'000.0f);
    const float targetAtmosphericGain = static_cast<float>(
        surfaceAcoustics::computeAtmosphericAcousticTransmissionGain(parameters.atmosphericPressureScale));
    const double sanitizedShelteredWind = (std::isfinite(parameters.shelteredWindSpeedMetersPerSecond) &&
                                           parameters.shelteredWindSpeedMetersPerSecond > 0.0)
                                              ? parameters.shelteredWindSpeedMetersPerSecond
                                              : 0.0;
    const double sanitizedFlightAirSpeed =
        (std::isfinite(parameters.listenerAirSpeedMetersPerSecond) && parameters.listenerAirSpeedMetersPerSecond > 0.0)
            ? parameters.listenerAirSpeedMetersPerSecond * (parameters.listenerFlying ? 0.55 : 0.20)
            : 0.0;
    const float targetEffectiveWindSpeed =
        static_cast<float>(std::min(sanitizedShelteredWind + sanitizedFlightAirSpeed, 45.0));
    const float targetExposure = static_cast<float>(std::clamp(parameters.upwindWindExposureFraction, 0.0, 1.0));

    // Smooth control transitions at ~120 ms time constant to prevent zipper artifacts across overhangs.
    const float controlSmoothingAlpha = 1.0f - std::exp(-1.0f / (0.12f * safeSampleRate));
    state.smoothedAtmosphericGain += (targetAtmosphericGain - state.smoothedAtmosphericGain) * controlSmoothingAlpha;
    state.smoothedWindSpeedMetersPerSecond +=
        (targetEffectiveWindSpeed - state.smoothedWindSpeedMetersPerSecond) * controlSmoothingAlpha;
    state.smoothedExposureFraction += (targetExposure - state.smoothedExposureFraction) * controlSmoothingAlpha;

    if (state.smoothedAtmosphericGain <= 1.0e-5f || state.smoothedWindSpeedMetersPerSecond <= 0.05f) {
        return {};
    }

    // Three incommensurate low-frequency filtered random walks create natural multi-second gusts and lulls.
    const float gustDrive = nextWhiteNoiseSample(state.gustNoise);
    const float slowAlpha = 1.0f - std::exp(-2.0f * 3.14159265f * 0.11f / safeSampleRate);
    const float mediumAlpha = 1.0f - std::exp(-2.0f * 3.14159265f * 0.29f / safeSampleRate);
    const float fastAlpha = 1.0f - std::exp(-2.0f * 3.14159265f * 0.73f / safeSampleRate);
    state.gustSlowState += (gustDrive - state.gustSlowState) * slowAlpha;
    state.gustMediumState += (gustDrive - state.gustMediumState) * mediumAlpha;
    state.gustFastState += (gustDrive - state.gustFastState) * fastAlpha;

    const float rawGust =
        0.58f + 3.20f * state.gustSlowState + 2.10f * state.gustMediumState + 0.85f * state.gustFastState;
    const float gustEnvelope = std::clamp(rawGust, 0.18f, 1.55f);
    const float windNormalized = std::clamp(state.smoothedWindSpeedMetersPerSecond / 15.0f, 0.0f, 1.6f);
    const float gustedWind = windNormalized * (0.58f + 0.56f * gustEnvelope);

    // Independent stereo pink + Brownian noise sources provide wide, non-fatiguing outdoor immersion.
    const float leftPink = nextPinkNoiseSample(state.leftNoise);
    const float rightPink = nextPinkNoiseSample(state.rightNoise);
    const float leftRed = nextBrownianNoiseSample(state.leftNoise);
    const float rightRed = nextBrownianNoiseSample(state.rightNoise);

    // Layer 1: Warm low atmospheric pressure bed (70..230 Hz); survives softly even in sheltered lee.
    const float pressureCutoffHertz = 80.0f + 145.0f * std::min(gustedWind, 1.2f);
    const float leftPressureBed =
        stepStateVariableFilter(state.leftPressureBedFilter, leftRed * 0.26f + leftPink * 0.74f, pressureCutoffHertz,
                                0.76f, safeSampleRate)
            .lowpass;
    const float rightPressureBed =
        stepStateVariableFilter(state.rightPressureBedFilter, rightRed * 0.26f + rightPink * 0.74f, pressureCutoffHertz,
                                0.76f, safeSampleRate)
            .lowpass;
    const float pressureBedGain =
        (0.25f + 0.44f * std::min(gustedWind, 1.2f)) * (0.28f + 0.72f * state.smoothedExposureFraction);

    // Layer 2: Mid-band aerodynamic shear whoosh (180..720 Hz) brightening organically during gusts.
    const float exposureBrightness = 0.28f + 0.72f * state.smoothedExposureFraction;
    const float lowerShearCutoffHertz = (175.0f + 460.0f * std::min(gustedWind, 1.35f)) * exposureBrightness;
    const float leftLowerShear =
        stepStateVariableFilter(state.leftLowerShearFilter, leftPink, lowerShearCutoffHertz, 1.20f, safeSampleRate)
            .bandpass;
    const float rightLowerShear = stepStateVariableFilter(state.rightLowerShearFilter, rightPink,
                                                          lowerShearCutoffHertz * 1.09f, 1.20f, safeSampleRate)
                                      .bandpass;
    const float lowerShearGain = 0.62f * std::pow(std::min(gustedWind, 1.35f), 1.15f) * state.smoothedExposureFraction;

    // Layer 3: Upper airy rush and terrain/canopy turbulence (560..1950 Hz), strongly damped inside wind shadows.
    const float upperShearCutoffHertz = (560.0f + 1320.0f * std::min(gustedWind, 1.35f)) * exposureBrightness;
    const float leftUpperShear =
        stepStateVariableFilter(state.leftUpperShearFilter, leftPink, upperShearCutoffHertz, 1.35f, safeSampleRate)
            .bandpass;
    const float rightUpperShear = stepStateVariableFilter(state.rightUpperShearFilter, rightPink,
                                                          upperShearCutoffHertz * 0.92f, 1.35f, safeSampleRate)
                                      .bandpass;
    const float upperShearGain = 0.27f * std::pow(std::min(gustedWind, 1.35f), 1.45f) * state.smoothedExposureFraction *
                                 state.smoothedExposureFraction;

    // Layer 4: Subtle Strouhal (1878) Aeolian vortex-shedding whistle engaging smoothly above 6.5 m/s on exposed
    // ridges.
    const float aeolianActivation = std::clamp((state.smoothedWindSpeedMetersPerSecond - 6.5f) / 10.0f, 0.0f, 1.0f) *
                                    state.smoothedExposureFraction * std::clamp(gustEnvelope - 0.30f, 0.0f, 1.0f);
    float leftAeolian = 0.0f;
    float rightAeolian = 0.0f;
    if (aeolianActivation > 1.0e-4f) {
        const float strouhalFrequencyHertz =
            std::clamp(static_cast<float>(strouhalVortexSheddingNumber *
                                          (static_cast<double>(state.smoothedWindSpeedMetersPerSecond) *
                                           static_cast<double>(0.85f + 0.25f * gustEnvelope)) /
                                          referenceWindEdgeCharacteristicLengthMeters),
                       260.0f, 1150.0f);
        leftAeolian =
            stepStateVariableFilter(state.leftAeolianResonator, leftPink, strouhalFrequencyHertz, 8.5f, safeSampleRate)
                .normalizedBandpass *
            (0.24f * aeolianActivation);
        rightAeolian = stepStateVariableFilter(state.rightAeolianResonator, rightPink, strouhalFrequencyHertz * 1.13f,
                                               9.2f, safeSampleRate)
                           .normalizedBandpass *
                       (0.24f * aeolianActivation);
    }

    const float combinedLeft = (leftPressureBed * pressureBedGain + leftLowerShear * lowerShearGain +
                                leftUpperShear * upperShearGain + leftAeolian) *
                               state.smoothedAtmosphericGain;
    const float combinedRight = (rightPressureBed * pressureBedGain + rightLowerShear * lowerShearGain +
                                 rightUpperShear * upperShearGain + rightAeolian) *
                                state.smoothedAtmosphericGain;

    // Gentle mid-side cohesion prevents detached left/right noise ears while preserving natural stereo width.
    const float midSample = 0.5f * (combinedLeft + combinedRight);
    const float sideSample = 0.5f * (combinedLeft - combinedRight) * 0.72f;
    return StereoAudioSample{
        .left = midSample + sideSample,
        .right = midSample - sideSample,
    };
}

} // namespace derivean::engine::proceduralAudio
