#include "procedural-audio/fn/SynthesizeAtmosphericShockWave.hpp"

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/fn/AudioSignalPrimitives.hpp"
#include "surface-acoustics/fn/EvaluateAcousticSurfaceProperties.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::proceduralAudio {

void initializeAtmosphericShockWaveState(AtmosphericShockWaveState& state) noexcept {
    state = {};
}

void triggerAtmosphericShockWave(AtmosphericShockWaveState& state, const AtmosphericShockWaveEvent& event,
                                 float sampleRateHertz) noexcept {
    const float safeSampleRate = std::max(sampleRateHertz, 8'000.0f);
    const double atmosphericGain =
        surfaceAcoustics::computeAtmosphericAcousticTransmissionGain(event.atmosphericPressureScale);
    if (atmosphericGain <= 1.0e-5 || !(event.blastEnergyJoules > 0.0)) {
        return;
    }

    // Select an inactive voice or replace the oldest active voice.
    std::size_t chosenSlot = 0U;
    float largestElapsed = -1.0f;
    for (std::size_t voiceIndex = 0U; voiceIndex < state.voices.size(); ++voiceIndex) {
        if (!state.voices[voiceIndex].active) {
            chosenSlot = voiceIndex;
            break;
        }
        if (state.voices[voiceIndex].elapsedSeconds > largestElapsed) {
            largestElapsed = state.voices[voiceIndex].elapsedSeconds;
            chosenSlot = voiceIndex;
        }
    }

    ActiveShockWaveVoice& voice = state.voices[chosenSlot];
    voice = {};
    voice.noise.randomState = event.eventSeed * 0xBF58476D1CE4E5B9ULL + 0x94D049BB133111EBULL;

    const double distanceMeters = std::max(event.propagationDistanceMeters, 15.0);
    const double speedOfSound = std::clamp(event.speedOfSoundMetersPerSecond, 120.0, 900.0);
    const double channelLengthMeters = std::clamp(event.channelLengthMeters, 25.0, 4'000.0);

    // Acoustic pressure scales as cube-root of blast energy (Sachs/Hopkinson scaling) and decays smoothly with
    // distance.
    const double energyFactor = std::clamp(std::cbrt(event.blastEnergyJoules / 1.0e7), 0.35, 2.4);
    const double distanceSpreadGain = std::clamp(220.0 / (220.0 + distanceMeters), 0.14, 1.0);
    const double highAirAbsorption = surfaceAcoustics::computeAtmosphericIntensityAbsorptionPerMeter(
        surfaceAcoustics::atmosphericIntensityAbsorptionHighFrequencyPerMeter, event.atmosphericPressureScale);
    const double airHighTransmission =
        surfaceAcoustics::computeAirAmplitudeTransmission(distanceMeters, highAirAbsorption);

    const auto [leftPanGain, rightPanGain] = computeConstantPowerStereoGains(event.stereoPan);
    voice.directLeftGain = leftPanGain;
    voice.directRightGain = rightPanGain;
    voice.rumbleLeftGain = leftPanGain;
    voice.rumbleRightGain = rightPanGain;

    // Close blasts / discharges carry a sharp supersonic N-wave crack whose bandwidth narrows with distance.
    const double baseOverallGain = atmosphericGain * energyFactor * distanceSpreadGain;
    voice.directCrackDurationSeconds = static_cast<float>(std::clamp(0.015 + 0.00004 * distanceMeters, 0.015, 0.085));
    voice.directCrackGain = event.includeSupersonicCrack
                                ? static_cast<float>(baseOverallGain * 1.15 * std::sqrt(airHighTransmission))
                                : 0.0f;
    voice.directCrackCutoffHertz =
        static_cast<float>(std::clamp(3'800.0 * airHighTransmission + 220.0, 220.0, 4'000.0));

    // Sub-to-low pressure wave (42..72 Hz) carrying audible chest-thump body even on compact speakers.
    const double subFrequencyHertz = std::clamp(68.0 - 0.012 * std::min(distanceMeters, 2'000.0), 42.0, 72.0);
    voice.subPressureAngularStepRadians =
        static_cast<float>((2.0 * std::numbers::pi * subFrequencyHertz) / static_cast<double>(safeSampleRate));
    voice.subPressureEnvelope = static_cast<float>(baseOverallGain * 0.72);
    voice.subPressureDecayPerSample = static_cast<float>(std::exp(-2.4 / static_cast<double>(safeSampleRate)));

    // Ribner & Roy (1982) tortuous multi-segment arrival schedule: acoustic peals from segments facing perpendicular
    // to the listener followed by overlapping dispersed rolling thunder across the channel length.
    const std::uint32_t segmentCount = static_cast<std::uint32_t>(
        std::clamp(6.0 + channelLengthMeters / 90.0, 6.0, static_cast<double>(maximumShockWaveSegments)));
    const double channelArrivalSpanSeconds = std::clamp(channelLengthMeters / speedOfSound, 0.12, 4.5);
    double latestArrivalSeconds = 0.0;

    for (std::uint32_t segmentIndex = 0U; segmentIndex < segmentCount; ++segmentIndex) {
        const double progress =
            static_cast<double>(segmentIndex) / static_cast<double>(std::max(segmentCount - 1U, 1U));
        const double jitter = (nextUniformRandomUnit(voice.noise) - 0.5) * (0.65 / static_cast<double>(segmentCount));
        const double arrivalSeconds =
            std::max(0.0, (progress * progress * 0.65 + progress * 0.35 + jitter) * channelArrivalSpanSeconds);
        const double segmentDistanceMeters = distanceMeters + arrivalSeconds * speedOfSound;
        const double segmentAirHigh =
            surfaceAcoustics::computeAirAmplitudeTransmission(segmentDistanceMeters, highAirAbsorption);

        // Random tortuous orientation causes distinct strong claps/peals interspersed with deep rolling troughs.
        const double orientationFactor = 0.32 + 1.15 * std::pow(nextUniformRandomUnit(voice.noise), 1.5);
        const double segmentSpread = 220.0 / (220.0 + segmentDistanceMeters);
        const double segmentEnergy = atmosphericGain * energyFactor * segmentSpread * orientationFactor * 1.15;
        const double segmentCutoffHertz = std::clamp(1'600.0 * segmentAirHigh + 210.0, 210.0, 1'850.0);
        const double segmentPan =
            std::clamp(event.stereoPan + (nextUniformRandomUnit(voice.noise) * 2.0 - 1.0) * 0.72, -1.0, 1.0);
        const float polarity = nextUniformRandomUnit(voice.noise) >= 0.5 ? 1.0f : -1.0f;

        voice.segments[segmentIndex] = ShockWaveArrivalSegment{
            .arrivalTimeSeconds = static_cast<float>(arrivalSeconds),
            .segmentEnergy = static_cast<float>(segmentEnergy),
            .lowpassCutoffHertz = static_cast<float>(segmentCutoffHertz),
            .stereoPan = static_cast<float>(segmentPan),
            .polarity = polarity,
            .triggered = false,
        };
        latestArrivalSeconds = std::max(latestArrivalSeconds, arrivalSeconds);
    }

    voice.segmentCount = segmentCount;
    voice.rumbleCutoffHertz = static_cast<float>(std::clamp(680.0 * airHighTransmission + 220.0, 220.0, 900.0));
    voice.rumbleDecayPerSample = static_cast<float>(std::exp(-2.15 / static_cast<double>(safeSampleRate)));
    voice.maximumDurationSeconds = static_cast<float>(latestArrivalSeconds + 2.4);
    voice.active = true;
}

StereoAudioSample synthesizeAtmosphericShockWaveSample(AtmosphericShockWaveState& state,
                                                       float sampleRateHertz) noexcept {
    const float safeSampleRate = std::max(sampleRateHertz, 8'000.0f);
    const float sampleDeltaSeconds = 1.0f / safeSampleRate;

    float outputLeft = 0.0f;
    float outputRight = 0.0f;
    for (ActiveShockWaveVoice& voice : state.voices) {
        if (!voice.active) {
            continue;
        }

        // Trigger arriving tortuous shock segments.
        for (std::uint32_t segmentIndex = 0U; segmentIndex < voice.segmentCount; ++segmentIndex) {
            ShockWaveArrivalSegment& segment = voice.segments[segmentIndex];
            if (!segment.triggered && voice.elapsedSeconds >= segment.arrivalTimeSeconds) {
                segment.triggered = true;
                voice.rumbleEnvelope = std::min(voice.rumbleEnvelope + segment.segmentEnergy, 1.35f);
                voice.subPressureEnvelope = std::min(voice.subPressureEnvelope + segment.segmentEnergy * 0.42f, 1.15f);
                voice.rumbleCutoffHertz = 0.55f * voice.rumbleCutoffHertz + 0.45f * segment.lowpassCutoffHertz;
                const auto [segmentLeft, segmentRight] = computeConstantPowerStereoGains(segment.stereoPan);
                voice.rumbleLeftGain = 0.42f * voice.rumbleLeftGain + 0.58f * segmentLeft;
                voice.rumbleRightGain = 0.42f * voice.rumbleRightGain + 0.58f * segmentRight;
            }
        }

        // 1. Asymmetric N-wave supersonic shock crack (steep overpressure peak followed by negative rarefaction tail).
        float crackSample = 0.0f;
        if (voice.directCrackGain > 1.0e-4f && voice.elapsedSeconds < voice.directCrackDurationSeconds) {
            const float normalizedTime = voice.elapsedSeconds / std::max(voice.directCrackDurationSeconds, 1.0e-4f);
            const float nWaveProfile =
                (1.0f - 2.0f * normalizedTime) * std::sin(std::numbers::pi_v<float> * normalizedTime);
            const float texturedCrack =
                nWaveProfile * 0.72f + nextWhiteNoiseSample(voice.noise) * (1.0f - normalizedTime) * 0.55f;
            crackSample = stepStateVariableFilter(voice.directCrackFilter, texturedCrack, voice.directCrackCutoffHertz,
                                                  0.78f, safeSampleRate)
                              .lowpass *
                          voice.directCrackGain;
        }

        // 2. Sub-bass pressure wave.
        voice.subPressurePhaseRadians += voice.subPressureAngularStepRadians;
        if (voice.subPressurePhaseRadians > 6.28318530718f) {
            voice.subPressurePhaseRadians -= 6.28318530718f;
        }
        const float subSample = std::sin(voice.subPressurePhaseRadians) * voice.subPressureEnvelope * 0.28f;
        voice.subPressureEnvelope *= voice.subPressureDecayPerSample;

        // 3. Dispersed rolling thunder body (cascaded lowpass + warm low-mid resonance over pink + Brownian noise).
        float rumbleSample = 0.0f;
        if (voice.rumbleEnvelope > 1.0e-4f) {
            const float rawRumble =
                nextBrownianNoiseSample(voice.noise) * 0.24f + nextPinkNoiseSample(voice.noise) * 0.96f;
            const float filteredLow = stepStateVariableFilter(voice.rumbleLowpassFilter, rawRumble,
                                                              voice.rumbleCutoffHertz, 0.85f, safeSampleRate)
                                          .lowpass;
            const float resonantBody =
                stepStateVariableFilter(voice.rumbleBodyFilter, filteredLow,
                                        std::clamp(voice.rumbleCutoffHertz * 0.72f, 95.0f, 260.0f), 1.25f,
                                        safeSampleRate)
                    .lowpass;
            rumbleSample = (filteredLow * 0.85f + resonantBody * 0.65f) * voice.rumbleEnvelope;
            voice.rumbleEnvelope *= voice.rumbleDecayPerSample;
        }

        outputLeft += crackSample * voice.directLeftGain + (subSample + rumbleSample) * voice.rumbleLeftGain;
        outputRight += crackSample * voice.directRightGain + (subSample + rumbleSample) * voice.rumbleRightGain;

        voice.elapsedSeconds += sampleDeltaSeconds;
        if (voice.elapsedSeconds >= voice.maximumDurationSeconds && voice.rumbleEnvelope < 1.0e-4f &&
            voice.subPressureEnvelope < 1.0e-4f) {
            voice.active = false;
        }
    }

    return StereoAudioSample{.left = outputLeft, .right = outputRight};
}

} // namespace derivean::engine::proceduralAudio
