#pragma once

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/schema/AudioFilterState.hpp"

#include <array>

namespace derivean::engine::proceduralAudio {

// Single physical oscillating gas bubble (Minnaert 1933; van den Doel 2005 rising pitch chirp).
struct MinnaertBubbleVoice {
    bool active = false;
    float phaseRadians = 0.0f;
    float baseAngularFrequencyRadiansPerSample = 0.0f;
    float chirpSlopeRadiansPerSampleSquared = 0.0f;
    float elapsedSamples = 0.0f;
    float envelope = 0.0f;
    float decayMultiplierPerSample = 0.0f;
    float attackSamplesRemaining = 0.0f;
    float attackDurationSamples = 1.0f;
    float leftGain = 0.0f;
    float rightGain = 0.0f;
};

// Continuous DSP state for Minnaert granular bubble populations and multi-band turbulent liquid flow / surf beds.
struct TurbulentFluidState {
    AudioNoiseGeneratorState leftFlowNoise{};
    AudioNoiseGeneratorState rightFlowNoise{};
    AudioNoiseGeneratorState bubbleSpawnNoise{};

    StateVariableFilterState leftSubRoarFilter{};
    StateVariableFilterState rightSubRoarFilter{};
    StateVariableFilterState leftMidRushFilter{};
    StateVariableFilterState rightMidRushFilter{};
    StateVariableFilterState leftFoamSprayFilter{};
    StateVariableFilterState rightFoamSprayFilter{};

    float waveSwellPhaseRadians = 0.0f;
    float secondaryWaveSwellPhaseRadians = 0.0f;
    float bubbleSpawnAccumulator = 0.0f;
    float smoothedFlowGain = 0.0f;
    float smoothedFoamFraction = 0.0f;

    std::array<MinnaertBubbleVoice, maximumActiveBubbleVoices> bubbleVoices{};
};

} // namespace derivean::engine::proceduralAudio
