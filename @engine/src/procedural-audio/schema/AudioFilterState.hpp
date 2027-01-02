#pragma once

#include <cstdint>

namespace derivean::engine::proceduralAudio {

// Deterministic pseudo-random noise state with Paul Kellet 7-pole pink (-3 dB/octave) and leaky red (-6 dB/octave)
// noise shaping filters (zero dynamic memory allocation).
struct AudioNoiseGeneratorState {
    std::uint64_t randomState = 0x9E3779B97F4A7C15ULL;
    float pinkStageZero = 0.0f;
    float pinkStageOne = 0.0f;
    float pinkStageTwo = 0.0f;
    float pinkStageThree = 0.0f;
    float pinkStageFour = 0.0f;
    float pinkStageFive = 0.0f;
    float pinkStageSix = 0.0f;
    float brownianAccumulator = 0.0f;
};

// Zero-delay-feedback Topology-Preserving Transform State-Variable Filter (unconditionally stable under fast cutoff
// modulation for gusts, footsteps, and atmospheric dispersion).
struct StateVariableFilterState {
    float integratorOne = 0.0f;
    float integratorTwo = 0.0f;
};

struct StateVariableFilterOutputs {
    float lowpass = 0.0f;
    float bandpass = 0.0f;
    float normalizedBandpass = 0.0f;
    float highpass = 0.0f;
};

} // namespace derivean::engine::proceduralAudio
