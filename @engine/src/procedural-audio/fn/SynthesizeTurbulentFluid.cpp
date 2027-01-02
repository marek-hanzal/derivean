#include "procedural-audio/fn/SynthesizeTurbulentFluid.hpp"

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/fn/AudioSignalPrimitives.hpp"
#include "surface-acoustics/fn/EvaluateAcousticSurfaceProperties.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::proceduralAudio {

void initializeTurbulentFluidState(TurbulentFluidState& state, std::uint64_t seed) noexcept {
    state = {};
    state.leftFlowNoise.randomState = seed ^ 0x243F6A8885A308D3ULL;
    state.rightFlowNoise.randomState = seed ^ 0x13198A2E03707344ULL;
    state.bubbleSpawnNoise.randomState = seed ^ 0xA4093822299F31D0ULL;
}

void spawnMinnaertBubbleVoice(TurbulentFluidState& state, double bubbleRadiusMeters, double ambientPressurePascals,
                              double liquidDensityKilogramsPerCubicMeter, double amplitudeGain, double stereoPan,
                              float sampleRateHertz) noexcept {
    const float safeSampleRate = std::max(sampleRateHertz, 8'000.0f);
    const double clampedRadiusMeters =
        std::clamp(bubbleRadiusMeters, minimumBubbleRadiusMeters, maximumBubbleRadiusMeters);
    const double fundamentalHertz = computeMinnaertBubbleFrequencyHertz(clampedRadiusMeters, ambientPressurePascals,
                                                                        liquidDensityKilogramsPerCubicMeter);
    if (!std::isfinite(fundamentalHertz) || fundamentalHertz < 120.0 ||
        fundamentalHertz > 0.42 * static_cast<double>(safeSampleRate)) {
        return;
    }

    // Select an inactive slot or steal the quietest active bubble voice for bounded polyphony.
    std::size_t chosenSlot = 0U;
    float quietestEnvelope = 1.0e9f;
    for (std::size_t voiceIndex = 0U; voiceIndex < state.bubbleVoices.size(); ++voiceIndex) {
        if (!state.bubbleVoices[voiceIndex].active) {
            chosenSlot = voiceIndex;
            break;
        }
        if (state.bubbleVoices[voiceIndex].envelope < quietestEnvelope) {
            quietestEnvelope = state.bubbleVoices[voiceIndex].envelope;
            chosenSlot = voiceIndex;
        }
    }

    const double dampingPerSecond = computeVanDenDoelBubbleDampingPerSecond(clampedRadiusMeters);
    const double twoPiOverRate = (2.0 * std::numbers::pi) / static_cast<double>(safeSampleRate);
    const double baseAngularFrequency = fundamentalHertz * twoPiOverRate;
    const double chirpSlope = baseAngularFrequency * (vanDenDoelBubblePitchChirpFactor * dampingPerSecond /
                                                      static_cast<double>(safeSampleRate));
    const double decayMultiplier = std::exp(-dampingPerSecond / static_cast<double>(safeSampleRate));
    const auto [leftPanGain, rightPanGain] = computeConstantPowerStereoGains(stereoPan);
    const float safeAmplitude = static_cast<float>(std::clamp(amplitudeGain, 0.0, 1.0));
    const float attackSamples = std::max(safeSampleRate * 0.00045f, 4.0f);

    state.bubbleVoices[chosenSlot] = MinnaertBubbleVoice{
        .active = true,
        .phaseRadians = 0.0f,
        .baseAngularFrequencyRadiansPerSample = static_cast<float>(baseAngularFrequency),
        .chirpSlopeRadiansPerSampleSquared = static_cast<float>(chirpSlope),
        .elapsedSamples = 0.0f,
        .envelope = safeAmplitude,
        .decayMultiplierPerSample = static_cast<float>(decayMultiplier),
        .attackSamplesRemaining = attackSamples,
        .attackDurationSamples = attackSamples,
        .leftGain = leftPanGain,
        .rightGain = rightPanGain,
    };
}

StereoAudioSample synthesizeTurbulentFluidSample(TurbulentFluidState& state,
                                                 const ProceduralAudioSceneParameters& parameters,
                                                 float sampleRateHertz) noexcept {
    const float safeSampleRate = std::max(sampleRateHertz, 8'000.0f);
    const double atmosphericGain =
        surfaceAcoustics::computeAtmosphericAcousticTransmissionGain(parameters.atmosphericPressureScale);
    const double discharge = (std::isfinite(parameters.fluidDischargeCubicMetersPerSecond) &&
                              parameters.fluidDischargeCubicMetersPerSecond > 0.0)
                                 ? parameters.fluidDischargeCubicMetersPerSecond
                                 : 0.0;
    const double flowSpeed = (std::isfinite(parameters.fluidSurfaceSpeedMetersPerSecond) &&
                              parameters.fluidSurfaceSpeedMetersPerSecond > 0.0)
                                 ? parameters.fluidSurfaceSpeedMetersPerSecond
                                 : 0.0;
    const double foamFraction = std::isfinite(parameters.fluidBreakingFoamFraction)
                                    ? std::clamp(parameters.fluidBreakingFoamFraction, 0.0, 1.0)
                                    : 0.0;
    const double waveExposure = std::isfinite(parameters.fluidWaveExposureFraction)
                                    ? std::clamp(parameters.fluidWaveExposureFraction, 0.0, 1.0)
                                    : 0.0;
    const double distanceMeters =
        (std::isfinite(parameters.fluidSourceDistanceMeters) && parameters.fluidSourceDistanceMeters >= 0.0)
            ? parameters.fluidSourceDistanceMeters
            : 12.0;

    // Distance spreading and continuous turbulence activity from discharge Q, speed, and breaking foam.
    const double distanceAttenuation = 5.5 / (5.5 + distanceMeters);
    const double dischargeActivity = std::clamp(std::log1p(discharge * 1.4) / 3.8, 0.0, 1.25);
    const double speedActivity = std::clamp(flowSpeed / 3.8, 0.0, 1.25);
    const double surfActivity = std::clamp(foamFraction * 1.15 + waveExposure * 0.30, 0.0, 1.25);
    const double combinedFluidActivity =
        std::clamp(std::max({dischargeActivity, speedActivity, surfActivity}), 0.0, 1.35);
    const float targetFlowGain = static_cast<float>(atmosphericGain * distanceAttenuation * combinedFluidActivity);

    const float smoothingAlpha = 1.0f - std::exp(-1.0f / (0.08f * safeSampleRate));
    state.smoothedFlowGain += (targetFlowGain - state.smoothedFlowGain) * smoothingAlpha;
    state.smoothedFoamFraction += (static_cast<float>(foamFraction) - state.smoothedFoamFraction) * smoothingAlpha;

    // Stochastically spawn physical Minnaert gas bubbles proportional to local turbulent agitation.
    if (state.smoothedFlowGain > 1.0e-4f) {
        const double bubblesPerSecond =
            std::clamp(65.0 + 210.0 * combinedFluidActivity + 140.0 * foamFraction, 0.0, 360.0);
        state.bubbleSpawnAccumulator += static_cast<float>(bubblesPerSecond / static_cast<double>(safeSampleRate));
        const double ambientPressurePascals =
            std::max(parameters.atmosphericPressureScale, 0.01) * standardAtmosphericPressurePascals;
        const double liquidDensity = (std::isfinite(parameters.fluidDensityKilogramsPerCubicMeter) &&
                                      parameters.fluidDensityKilogramsPerCubicMeter > 100.0)
                                         ? parameters.fluidDensityKilogramsPerCubicMeter
                                         : referenceLiquidDensityKilogramsPerCubicMeter;

        while (state.bubbleSpawnAccumulator >= 1.0f) {
            state.bubbleSpawnAccumulator -= 1.0f;
            // Power-law bubble radius distribution favors sparkling 1..5 mm brook bubbles with occasional larger glugs.
            const double radiusUniform = nextUniformRandomUnit(state.bubbleSpawnNoise);
            const double radiusBias = std::pow(radiusUniform, 2.1);
            const double maximumRadiusForRegime =
                minimumBubbleRadiusMeters + (maximumBubbleRadiusMeters - minimumBubbleRadiusMeters) *
                                                (0.42 + 0.58 * std::min(dischargeActivity, 1.0));
            const double radiusMeters =
                minimumBubbleRadiusMeters + (maximumRadiusForRegime - minimumBubbleRadiusMeters) * radiusBias;
            const double normalizedRadius = radiusMeters / maximumBubbleRadiusMeters;
            const double bubbleAmplitude = state.smoothedFlowGain * (0.22 + 0.44 * std::pow(normalizedRadius, 1.10)) *
                                           (0.70 + 0.60 * nextUniformRandomUnit(state.bubbleSpawnNoise));
            const double spreadPan = std::clamp(parameters.fluidSourceStereoPan +
                                                    (nextUniformRandomUnit(state.bubbleSpawnNoise) * 2.0 - 1.0) * 0.55,
                                                -1.0, 1.0);
            spawnMinnaertBubbleVoice(state, radiusMeters, ambientPressurePascals, liquidDensity, bubbleAmplitude,
                                     spreadPan, safeSampleRate);
        }
    }

    // Sum all active Minnaert bubble oscillators (including any recently spawned splash bubbles).
    float bubbleLeft = 0.0f;
    float bubbleRight = 0.0f;
    for (MinnaertBubbleVoice& voice : state.bubbleVoices) {
        if (!voice.active) {
            continue;
        }
        const float instantaneousAngularFrequency =
            voice.baseAngularFrequencyRadiansPerSample + voice.chirpSlopeRadiansPerSampleSquared * voice.elapsedSamples;
        voice.phaseRadians += instantaneousAngularFrequency;
        if (voice.phaseRadians > 6.28318530718f) {
            voice.phaseRadians -= 6.28318530718f;
        }
        float attackGain = 1.0f;
        if (voice.attackSamplesRemaining > 0.0f) {
            const float attackProgress = 1.0f - (voice.attackSamplesRemaining / voice.attackDurationSamples);
            attackGain = 0.5f - 0.5f * std::cos(std::numbers::pi_v<float> * std::clamp(attackProgress, 0.0f, 1.0f));
            voice.attackSamplesRemaining -= 1.0f;
        }
        const float sample = std::sin(voice.phaseRadians) * voice.envelope * attackGain;
        bubbleLeft += sample * voice.leftGain;
        bubbleRight += sample * voice.rightGain;

        voice.elapsedSamples += 1.0f;
        voice.envelope *= voice.decayMultiplierPerSample;
        if (voice.envelope < 1.0e-4f || instantaneousAngularFrequency > 2.8f) {
            voice.active = false;
        }
    }

    if (state.smoothedFlowGain <= 1.0e-5f) {
        return StereoAudioSample{.left = bubbleLeft, .right = bubbleRight};
    }

    // Slow breaking-surf wave-period modulation (0.14 Hz + 0.23 Hz incommensurate swells when waveExposure > 0).
    state.waveSwellPhaseRadians += (2.0f * std::numbers::pi_v<float> * 0.145f) / safeSampleRate;
    state.secondaryWaveSwellPhaseRadians += (2.0f * std::numbers::pi_v<float> * 0.237f) / safeSampleRate;
    if (state.waveSwellPhaseRadians > 6.28318530718f) {
        state.waveSwellPhaseRadians -= 6.28318530718f;
    }
    if (state.secondaryWaveSwellPhaseRadians > 6.28318530718f) {
        state.secondaryWaveSwellPhaseRadians -= 6.28318530718f;
    }
    const float rawWaveSwell =
        0.55f + 0.30f * std::sin(state.waveSwellPhaseRadians) + 0.15f * std::sin(state.secondaryWaveSwellPhaseRadians);
    const float surfEnvelope = 1.0f + static_cast<float>(waveExposure) * (rawWaveSwell * 1.15f - 0.55f);

    const float leftPink = nextPinkNoiseSample(state.leftFlowNoise);
    const float rightPink = nextPinkNoiseSample(state.rightFlowNoise);
    const float leftRed = nextBrownianNoiseSample(state.leftFlowNoise);
    const float rightRed = nextBrownianNoiseSample(state.rightFlowNoise);

    // Layer 1: Bulk discharge / waterfall / crashing surf roar (110..290 Hz), light on small brooks, weighty on surf.
    const float roarCutoffHertz = 120.0f + 170.0f * std::min(state.smoothedFlowGain, 1.0f);
    const float leftRoar = stepStateVariableFilter(state.leftSubRoarFilter, leftRed * 0.30f + leftPink * 0.70f,
                                                   roarCutoffHertz, 0.75f, safeSampleRate)
                               .lowpass;
    const float rightRoar = stepStateVariableFilter(state.rightSubRoarFilter, rightRed * 0.30f + rightPink * 0.70f,
                                                    roarCutoffHertz, 0.75f, safeSampleRate)
                                .lowpass;
    const float heavyFlowScale =
        static_cast<float>(std::clamp(dischargeActivity * 0.55 + foamFraction * 0.65, 0.0, 1.15));
    const float roarWeight = (0.25f + 1.10f * heavyFlowScale) * surfEnvelope;

    // Layer 2: Mid turbulent current rush (440..1550 Hz).
    const float rushCutoffHertz =
        440.0f + 980.0f * std::clamp(static_cast<float>(speedActivity * 0.60 + foamFraction * 0.55), 0.0f, 1.0f);
    const float leftRush =
        stepStateVariableFilter(state.leftMidRushFilter, leftPink, rushCutoffHertz, 1.00f, safeSampleRate).bandpass;
    const float rightRush =
        stepStateVariableFilter(state.rightMidRushFilter, rightPink, rushCutoffHertz * 1.08f, 1.00f, safeSampleRate)
            .bandpass;
    const float rushWeight = (0.48f + 0.38f * state.smoothedFoamFraction) * surfEnvelope;

    // Layer 3: High-frequency aerated spray / foam hiss (2.0..5.2 kHz), gated by breaking foam and fast flow.
    const float sprayActivation = std::clamp(
        state.smoothedFoamFraction * 0.92f + static_cast<float>(std::max(flowSpeed - 0.8, 0.0) * 0.18), 0.0f, 1.0f);
    const float sprayCutoffHertz = 2200.0f + 2200.0f * sprayActivation;
    const float leftSpray =
        stepStateVariableFilter(state.leftFoamSprayFilter, leftPink, sprayCutoffHertz, 1.15f, safeSampleRate).bandpass *
        (0.58f * sprayActivation * surfEnvelope);
    const float rightSpray =
        stepStateVariableFilter(state.rightFoamSprayFilter, rightPink, sprayCutoffHertz * 0.94f, 1.15f, safeSampleRate)
            .bandpass *
        (0.58f * sprayActivation * surfEnvelope);

    const auto [sourceLeftPan, sourceRightPan] =
        computeConstantPowerStereoGains(parameters.fluidSourceStereoPan * 0.65);
    const float bedLeft = (leftRoar * roarWeight + leftRush * rushWeight + leftSpray) * state.smoothedFlowGain;
    const float bedRight = (rightRoar * roarWeight + rightRush * rushWeight + rightSpray) * state.smoothedFlowGain;

    return StereoAudioSample{
        .left = bubbleLeft + bedLeft * (0.55f + 0.65f * sourceLeftPan),
        .right = bubbleRight + bedRight * (0.55f + 0.65f * sourceRightPan),
    };
}

} // namespace derivean::engine::proceduralAudio
