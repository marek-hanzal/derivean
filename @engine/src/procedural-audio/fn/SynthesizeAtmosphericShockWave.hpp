#pragma once

#include "procedural-audio/schema/AtmosphericShockWaveEvent.hpp"
#include "procedural-audio/schema/AtmosphericShockWaveState.hpp"
#include "procedural-audio/schema/StereoAudioSample.hpp"

namespace derivean::engine::proceduralAudio {

void initializeAtmosphericShockWaveState(AtmosphericShockWaveState& state) noexcept;

// Triggers an atmospheric pressure shock wave (thunder, detonation, or bolide airburst) using a Ribner & Roy (1982)
// multi-segment tortuous arrival train with ISO 9613-1 distance dispersion and sub-bass pressure pulse (#721).
void triggerAtmosphericShockWave(AtmosphericShockWaveState& state, const AtmosphericShockWaveEvent& event,
                                 float sampleRateHertz) noexcept;

[[nodiscard]] StereoAudioSample synthesizeAtmosphericShockWaveSample(AtmosphericShockWaveState& state,
                                                                     float sampleRateHertz) noexcept;

} // namespace derivean::engine::proceduralAudio
