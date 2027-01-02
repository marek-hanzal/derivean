#pragma once

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/schema/AudioFilterState.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::proceduralAudio {

// Single tortuous shock segment arriving along a distributed discharge or blast path (Ribner & Roy 1982).
struct ShockWaveArrivalSegment {
    float arrivalTimeSeconds = 0.0f;
    float segmentEnergy = 0.0f;
    float lowpassCutoffHertz = 300.0f;
    float stereoPan = 0.0f;
    float polarity = 1.0f;
    bool triggered = false;
};

struct ActiveShockWaveVoice {
    bool active = false;
    float elapsedSeconds = 0.0f;
    float maximumDurationSeconds = 0.0f;
    float directCrackDurationSeconds = 0.0f;
    float directCrackGain = 0.0f;
    float directCrackCutoffHertz = 1800.0f;
    float directLeftGain = 0.0f;
    float directRightGain = 0.0f;
    float subPressureEnvelope = 0.0f;
    float subPressureDecayPerSample = 0.0f;
    float subPressurePhaseRadians = 0.0f;
    float subPressureAngularStepRadians = 0.0f;
    float rumbleEnvelope = 0.0f;
    float rumbleDecayPerSample = 0.0f;
    float rumbleCutoffHertz = 240.0f;
    float rumbleLeftGain = 0.0f;
    float rumbleRightGain = 0.0f;
    AudioNoiseGeneratorState noise{};
    StateVariableFilterState directCrackFilter{};
    StateVariableFilterState rumbleLowpassFilter{};
    StateVariableFilterState rumbleBodyFilter{};
    std::array<ShockWaveArrivalSegment, maximumShockWaveSegments> segments{};
    std::uint32_t segmentCount = 0U;
};

struct AtmosphericShockWaveState {
    std::array<ActiveShockWaveVoice, maximumActiveShockWaveVoices> voices{};
};

} // namespace derivean::engine::proceduralAudio
