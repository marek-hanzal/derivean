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
    float excitationPolarity = 1.0f;
};

struct ModalImpactVoice {
    bool active = false;
    bool isFootstepContact = false;
    bool isSmallFragment = false;
    float remainingSeconds = 0.0f;
    float elapsedSeconds = 0.0f;
    float stereoPan = 0.0f;

    // Layer 0: Hertz (1882) elastic contact force pulse & Akay & Hodgson (1978) acceleration-noise pressure crack.
    float hertzContactDurationSeconds = 0.0005f;
    float accelerationPulseDurationSeconds = 0.0008f;
    float accelerationPulseGain = 0.0f;

    // Layer 1: Critically damped broadband ground weight swell (cushioned cosine rise for footsteps, dry/tight for
    // hard solid impacts).
    float lowThumpAttackSeconds = 0.024f;
    float lowThumpEnvelope = 0.0f;
    float lowThumpDecayPerSample = 0.0f;
    float lowThumpStartCutoffHertz = 145.0f;
    float lowThumpEndCutoffHertz = 62.0f;
    float lowThumpSweepRatePerSecond = 18.0f;
    float lowThumpLowpassMix = 0.0f;
    float seismicRecoilEnvelope = 0.0f;
    float seismicRecoilDecayPerSample = 0.0f;
    float seismicRecoilPhaseRadians = 0.0f;
    float seismicRecoilStartFrequencyHertz = 135.0f;
    float seismicRecoilEndFrequencyHertz = 70.0f;

    // Layer 2: Broadband contact body & surface strike (soft and restrained on footsteps, crisp on solid impacts).
    float strikeAttackSeconds = 0.018f;
    float midStrikeEnvelope = 0.0f;
    float midStrikeDecayPerSample = 0.0f;
    float midStrikeCutoffHertz = 620.0f;
    float upperCrackEnvelope = 0.0f;
    float upperCrackDecayPerSample = 0.0f;
    float upperCrackCutoffHertz = 2400.0f;

    // Layer 4: Cook (1997) PhISM stochastic substrate material friction / crunch / contact dust puff.
    float granularDurationSeconds = 0.0f;
    float granularRemainingSeconds = 0.0f;
    float granularBaseGain = 0.0f;
    float granularHighGain = 0.0f;
    float granularLowCutoffHertz = 720.0f;
    float granularHighCutoffHertz = 2600.0f;
    float voiceWarmthCutoffHertz = 4200.0f;
    float grainImpulseRatePerSecond = 180.0f;
    float grainImpulseAccumulator = 0.0f;
    float granularDecayPerSecond = 140.0f;
    bool useSmoothCosineAttack = false;
    bool useExponentialGranularDecay = false;

    // Layer 5: Sweeping shallow-fluid splash slosh & water-parting sound when wading or striking wet substrates.
    float splashDurationSeconds = 0.0f;
    float splashRemainingSeconds = 0.0f;
    float splashGain = 0.0f;
    float splashStartCutoffHertz = 340.0f;
    float splashEndCutoffHertz = 1750.0f;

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

// Purely event-driven bounded voice pool for solid contact impacts and grounded bipedal footsteps.
// Near-simultaneous same-direction impacts coalesce via RMS energy summation to protect real-time voice budgets.
struct ModalImpactAndFootstepState {
    std::array<ModalImpactVoice, maximumActiveModalImpactVoices> impactVoices{};
    double stridePhaseAccumulator = 0.0;
    double pendingToePushOffDelaySeconds = 0.0;
    bool hasPendingToePushOff = false;
    SolidImpactEvent pendingToePushOffEvent{};
    bool nextFootIsRight = false;
    std::uint64_t stepSequenceCounter = 1U;
    std::uint64_t coalescedImpactCount = 0U;
};

} // namespace derivean::engine::proceduralAudio
