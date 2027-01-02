#pragma once

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/schema/AudioFilterState.hpp"
#include "procedural-audio/schema/SolidImpactEvent.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::proceduralAudio {

// Single damped complex-rotator modal resonator (zero per-sample trigonometry; van den Doel, Kry & Pai 2001).
struct DampedModalResonator {
    float realState = 0.0f;
    float imaginaryState = 0.0f;
    float rotationCosineDamped = 0.0f;
    float rotationSineDamped = 0.0f;
    float amplitudeGain = 0.0f;
};

struct ModalImpactVoice {
    bool active = false;
    float remainingSeconds = 0.0f;
    float elapsedSeconds = 0.0f;
    float transientDurationSeconds = 0.002f;
    float transientAmplitude = 0.0f;
    float subThudPhaseRadians = 0.0f;
    float subThudAngularStepRadians = 0.0f;
    float subThudEnvelope = 0.0f;
    float subThudDecayPerSample = 0.0f;
    float granularScuffRemainingSeconds = 0.0f;
    float granularScuffDurationSeconds = 0.0f;
    float granularScuffGain = 0.0f;
    float granularScuffCutoffHertz = 1400.0f;
    float granularScuffQualityFactor = 1.6f;
    float grainImpulseRatePerSecond = 180.0f;
    float grainImpulseAccumulator = 0.0f;
    float leftGain = 0.0f;
    float rightGain = 0.0f;
    AudioNoiseGeneratorState voiceNoise{};
    StateVariableFilterState scuffFilter{};
    std::array<DampedModalResonator, maximumModalResonatorsPerImpact> resonators{};
    std::uint32_t activeResonatorCount = 0U;
};

// Tracks grounded walking/sprinting stride phase and dual-phase heel-strike / toe-push-off footsteps.
struct ModalImpactAndFootstepState {
    std::array<ModalImpactVoice, maximumActiveModalImpactVoices> impactVoices{};
    double strideDistanceAccumulatorMeters = 0.0;
    double pendingToePushOffDelaySeconds = 0.0;
    bool hasPendingToePushOff = false;
    SolidImpactEvent pendingToePushOffEvent{};
    bool nextFootIsRight = false;
    std::uint64_t stepSequenceCounter = 1U;
};

} // namespace derivean::engine::proceduralAudio
