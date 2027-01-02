#pragma once

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::engine::proceduralAudio {

// Pre-allocated tapped stereo early-reflection delay line + Jot & Chaigne (1991) 8-channel unitary Hadamard Feedback
// Delay Network late reverberator (zero allocations during real-time block rendering).
struct SpatialAcousticReverbState {
    std::uint32_t sampleRateHertz = defaultAudioSampleRateHertz;
    std::vector<float> earlyLeftDelayLine;
    std::vector<float> earlyRightDelayLine;
    std::uint32_t earlyWriteIndex = 0U;

    std::vector<float> preDelayLeftLine;
    std::vector<float> preDelayRightLine;
    std::uint32_t preDelayWriteIndex = 0U;

    // Two-stage stereo Schroeder (1962) unity-gain allpass input diffusers removing early FDN metallic flutter.
    std::array<std::vector<float>, 2U> leftDiffuserLines{};
    std::array<std::vector<float>, 2U> rightDiffuserLines{};
    std::array<std::uint32_t, 2U> leftDiffuserIndices{};
    std::array<std::uint32_t, 2U> rightDiffuserIndices{};

    std::array<std::vector<float>, feedbackDelayNetworkChannelCount> feedbackDelayLines{};
    std::array<std::uint32_t, feedbackDelayNetworkChannelCount> feedbackWriteIndices{};
    std::array<float, feedbackDelayNetworkChannelCount> channelDampingStates{};
    std::array<float, feedbackDelayNetworkChannelCount> cachedDirectCurrentGains{};
    std::array<float, feedbackDelayNetworkChannelCount> cachedLowpassPoles{};

    float earlyHighFrequencyFilterLeftState = 0.0f;
    float earlyHighFrequencyFilterRightState = 0.0f;
    float smoothedLowReverberationSeconds = 0.08f;
    float smoothedHighReverberationSeconds = 0.06f;
    float cachedLowReverberationSeconds = -1.0f;
    float cachedHighReverberationSeconds = -1.0f;
    float smoothedLateWetGain = 0.0f;
    float smoothedEarlyWetGain = 0.0f;
    std::uint32_t coefficientUpdateCountdown = 0U;
    bool initialized = false;
};

} // namespace derivean::engine::proceduralAudio
