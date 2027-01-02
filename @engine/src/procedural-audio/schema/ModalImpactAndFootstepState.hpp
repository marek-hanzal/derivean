#pragma once

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/schema/AudioFilterState.hpp"
#include "procedural-audio/schema/SolidImpactEvent.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::proceduralAudio {

// Single heavily radiation-damped complex-rotator mineral micro-resonator (van den Doel, Kry & Pai 2001).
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

    // Layer 1: Critically damped broadband ground-coupled weight / low thump (zero sine-wave drum oscillator).
    float lowThumpAttackSeconds = 0.004f;
    float lowThumpEnvelope = 0.0f;
    float lowThumpDecayPerSample = 0.0f;
    float lowThumpStartCutoffHertz = 180.0f;
    float lowThumpEndCutoffHertz = 68.0f;
    float lowThumpSweepRatePerSecond = 24.0f;

    // Layer 2: Broadband contact strike (mid solid body + crisp upper fracture/sole crack).
    float strikeAttackSeconds = 0.0015f;
    float midStrikeEnvelope = 0.0f;
    float midStrikeDecayPerSample = 0.0f;
    float midStrikeCutoffHertz = 620.0f;
    float upperCrackEnvelope = 0.0f;
    float upperCrackDecayPerSample = 0.0f;
    float upperCrackCutoffHertz = 2600.0f;

    // Layer 4: Cook (1997) PhISM stochastic granular crunch, sole friction, and post-impact debris scatter.
    float granularDurationSeconds = 0.0f;
    float granularRemainingSeconds = 0.0f;
    float granularBaseGain = 0.0f;
    float granularHighGain = 0.0f;
    float granularLowCutoffHertz = 720.0f;
    float granularHighCutoffHertz = 2900.0f;
    float voiceWarmthCutoffHertz = 4800.0f;
    float grainImpulseRatePerSecond = 180.0f;
    float grainImpulseAccumulator = 0.0f;
    float grainDecayBias = 0.0f;
    float grainBurstEnvelope = 0.0f;

    // Layer 5: Sweeping shallow-fluid splash slosh & droplet spray when wading or striking wet substrates.
    float splashDurationSeconds = 0.0f;
    float splashRemainingSeconds = 0.0f;
    float splashGain = 0.0f;
    float splashStartCutoffHertz = 380.0f;
    float splashEndCutoffHertz = 1850.0f;

    float leftGain = 0.0f;
    float rightGain = 0.0f;
    AudioNoiseGeneratorState voiceNoise{};
    StateVariableFilterState lowThumpFilter{};
    StateVariableFilterState midStrikeFilter{};
    StateVariableFilterState upperCrackFilter{};
    StateVariableFilterState granularLowFilter{};
    StateVariableFilterState granularHighFilter{};
    StateVariableFilterState splashSloshFilter{};
    StateVariableFilterState voiceWarmthFilter{};
    std::array<DampedModalResonator, maximumModalResonatorsPerImpact> resonators{};
    std::uint32_t activeResonatorCount = 0U;
};

// Tracks grounded bipedal walking/sprinting cadence and natural heel-strike + toe-roll footsteps.
struct ModalImpactAndFootstepState {
    std::array<ModalImpactVoice, maximumActiveModalImpactVoices> impactVoices{};
    double stridePhaseAccumulator = 0.0;
    double pendingToePushOffDelaySeconds = 0.0;
    bool hasPendingToePushOff = false;
    SolidImpactEvent pendingToePushOffEvent{};
    bool nextFootIsRight = false;
    std::uint64_t stepSequenceCounter = 1U;
};

} // namespace derivean::engine::proceduralAudio
