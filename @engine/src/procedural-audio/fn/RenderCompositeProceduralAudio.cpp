#include "procedural-audio/fn/RenderCompositeProceduralAudio.hpp"

#include "procedural-audio/fn/AudioSignalPrimitives.hpp"
#include "procedural-audio/fn/ProcessSpatialAcousticReverb.hpp"
#include "procedural-audio/fn/SynthesizeAerodynamicWind.hpp"
#include "procedural-audio/fn/SynthesizeAtmosphericShockWave.hpp"
#include "procedural-audio/fn/SynthesizeModalImpactsAndSteps.hpp"
#include "procedural-audio/fn/SynthesizeTurbulentFluid.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::proceduralAudio {

void initializeCompositeProceduralAudioState(CompositeProceduralAudioState& state, std::uint32_t sampleRateHertz,
                                             std::uint64_t seed) {
    const std::uint32_t clampedSampleRate =
        std::clamp(sampleRateHertz, minimumAudioSampleRateHertz, maximumAudioSampleRateHertz);
    state.sampleRateHertz = clampedSampleRate;
    initializeAerodynamicWindState(state.aerodynamicWind, seed ^ 0x1111111111111111ULL);
    initializeTurbulentFluidState(state.turbulentFluid, seed ^ 0x2222222222222222ULL);
    initializeModalImpactAndFootstepState(state.modalImpactsAndSteps, seed ^ 0x3333333333333333ULL);
    initializeAtmosphericShockWaveState(state.atmosphericShockWaves);
    initializeSpatialAcousticReverbState(state.spatialReverb, clampedSampleRate);
    state.directCurrentBlockerPreviousInputLeft = 0.0f;
    state.directCurrentBlockerPreviousOutputLeft = 0.0f;
    state.directCurrentBlockerPreviousInputRight = 0.0f;
    state.directCurrentBlockerPreviousOutputRight = 0.0f;
    state.initialized = true;
}

void silenceCompositeProceduralAudioState(CompositeProceduralAudioState& state) noexcept {
    if (!state.initialized) {
        return;
    }

    auto& wind = state.aerodynamicWind;
    wind.leftPressureBedFilter = {};
    wind.rightPressureBedFilter = {};
    wind.leftLowerShearFilter = {};
    wind.rightLowerShearFilter = {};
    wind.leftUpperShearFilter = {};
    wind.rightUpperShearFilter = {};
    wind.leftAeolianResonator = {};
    wind.rightAeolianResonator = {};
    wind.smoothedWindSpeedMetersPerSecond = 0.0f;
    wind.smoothedAtmosphericGain = 0.0f;

    auto& fluid = state.turbulentFluid;
    fluid.leftSubRoarFilter = {};
    fluid.rightSubRoarFilter = {};
    fluid.leftMidRushFilter = {};
    fluid.rightMidRushFilter = {};
    fluid.leftFoamSprayFilter = {};
    fluid.rightFoamSprayFilter = {};
    fluid.bubbleSpawnAccumulator = 0.0f;
    fluid.smoothedFlowGain = 0.0f;
    fluid.smoothedFoamFraction = 0.0f;
    for (auto& bubble : fluid.bubbleVoices) {
        bubble.active = false;
    }

    auto& impacts = state.modalImpactsAndSteps;
    for (auto& voice : impacts.impactVoices) {
        voice.active = false;
    }
    impacts.hasPendingToePushOff = false;
    impacts.pendingToePushOffDelaySeconds = 0.0;
    impacts.stridePhaseAccumulator = 0.0;

    for (auto& shockVoice : state.atmosphericShockWaves.voices) {
        shockVoice.active = false;
    }

    auto& reverb = state.spatialReverb;
    std::ranges::fill(reverb.earlyLeftDelayLine, 0.0f);
    std::ranges::fill(reverb.earlyRightDelayLine, 0.0f);
    std::ranges::fill(reverb.preDelayLeftLine, 0.0f);
    std::ranges::fill(reverb.preDelayRightLine, 0.0f);
    for (auto& line : reverb.leftDiffuserLines) {
        std::ranges::fill(line, 0.0f);
    }
    for (auto& line : reverb.rightDiffuserLines) {
        std::ranges::fill(line, 0.0f);
    }
    for (auto& line : reverb.feedbackDelayLines) {
        std::ranges::fill(line, 0.0f);
    }
    reverb.channelDampingStates.fill(0.0f);
    reverb.earlyHighFrequencyFilterLeftState = 0.0f;
    reverb.earlyHighFrequencyFilterRightState = 0.0f;
    reverb.smoothedLateWetGain = 0.0f;
    reverb.smoothedEarlyWetGain = 0.0f;

    state.directCurrentBlockerPreviousInputLeft = 0.0f;
    state.directCurrentBlockerPreviousOutputLeft = 0.0f;
    state.directCurrentBlockerPreviousInputRight = 0.0f;
    state.directCurrentBlockerPreviousOutputRight = 0.0f;
}

void triggerCompositeSolidImpactEvent(CompositeProceduralAudioState& state, const SolidImpactEvent& event,
                                      double atmosphericPressureScale) noexcept {
    if (!state.initialized) {
        return;
    }
    triggerModalSolidImpact(state.modalImpactsAndSteps, &state.turbulentFluid, event, atmosphericPressureScale,
                            static_cast<float>(state.sampleRateHertz));
}

void triggerCompositeAtmosphericShockWaveEvent(CompositeProceduralAudioState& state,
                                               const AtmosphericShockWaveEvent& event) noexcept {
    if (!state.initialized) {
        return;
    }
    triggerAtmosphericShockWave(state.atmosphericShockWaves, event, static_cast<float>(state.sampleRateHertz));
}

void renderCompositeProceduralAudioBlock(CompositeProceduralAudioState& state,
                                         const ProceduralAudioSceneParameters& parameters,
                                         std::span<float> interleavedStereoOutput, std::size_t frameCount) noexcept {
    const std::size_t writableFrameCount =
        std::min(frameCount, interleavedStereoOutput.size() / audioStereoChannelCount);
    if (writableFrameCount == 0U) {
        return;
    }
    if (!state.initialized) {
        std::fill_n(interleavedStereoOutput.data(), writableFrameCount * audioStereoChannelCount, 0.0f);
        return;
    }

    const float sampleRateFloat = static_cast<float>(state.sampleRateHertz);
    const float masterGain = static_cast<float>(
        std::isfinite(parameters.masterVolumeGain) ? std::clamp(parameters.masterVolumeGain, 0.0, 2.0) : 0.0);
    // First-order direct-current-blocking pole around ~14 Hz: R = exp(-2 * pi * 14 / sampleRate).
    const float directCurrentBlockerPole = std::exp(-2.0f * 3.14159265f * 14.0f / sampleRateFloat);

    for (std::size_t frameIndex = 0U; frameIndex < writableFrameCount; ++frameIndex) {
        const StereoAudioSample windSample =
            synthesizeAerodynamicWindSample(state.aerodynamicWind, parameters, sampleRateFloat);
        const StereoAudioSample fluidSample =
            synthesizeTurbulentFluidSample(state.turbulentFluid, parameters, sampleRateFloat);
        const StereoAudioSample impactAndStepSample = synthesizeModalImpactsAndStepsSample(
            state.modalImpactsAndSteps, &state.turbulentFluid, parameters, sampleRateFloat);
        const StereoAudioSample shockWaveSample =
            synthesizeAtmosphericShockWaveSample(state.atmosphericShockWaves, sampleRateFloat);

        // Route reflective acoustic sources (fluid, footsteps, impacts, shock waves, plus a small fraction of wind)
        // through the 3D SDF Early Reflections + Auto-RT60 Hadamard FDN reverberator (#809).
        const StereoAudioSample reverbSend{
            .left =
                windSample.left * 0.22f + fluidSample.left * 0.65f + impactAndStepSample.left + shockWaveSample.left,
            .right = windSample.right * 0.22f + fluidSample.right * 0.65f + impactAndStepSample.right +
                     shockWaveSample.right,
        };
        const StereoAudioSample spatialized =
            processSpatialAcousticReverbSample(state.spatialReverb, reverbSend, parameters.acousticEnvironment);

        // Add back the non-sent direct wind and direct fluid presence without duplicating reverb-send dry energy.
        const float rawLeft = (spatialized.left + windSample.left * 0.78f + fluidSample.left * 0.35f) * masterGain;
        const float rawRight = (spatialized.right + windSample.right * 0.78f + fluidSample.right * 0.35f) * masterGain;

        const float blockedLeft = rawLeft - state.directCurrentBlockerPreviousInputLeft +
                                  directCurrentBlockerPole * state.directCurrentBlockerPreviousOutputLeft;
        const float blockedRight = rawRight - state.directCurrentBlockerPreviousInputRight +
                                   directCurrentBlockerPole * state.directCurrentBlockerPreviousOutputRight;
        state.directCurrentBlockerPreviousInputLeft = rawLeft;
        state.directCurrentBlockerPreviousOutputLeft = blockedLeft;
        state.directCurrentBlockerPreviousInputRight = rawRight;
        state.directCurrentBlockerPreviousOutputRight = blockedRight;

        interleavedStereoOutput[frameIndex * audioStereoChannelCount] = applySoftPeakLimiter(blockedLeft);
        interleavedStereoOutput[frameIndex * audioStereoChannelCount + 1U] = applySoftPeakLimiter(blockedRight);
    }
}

} // namespace derivean::engine::proceduralAudio
