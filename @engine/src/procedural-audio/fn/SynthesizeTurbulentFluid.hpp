#pragma once

#include "procedural-audio/schema/ProceduralAudioSceneParameters.hpp"
#include "procedural-audio/schema/StereoAudioSample.hpp"
#include "procedural-audio/schema/TurbulentFluidState.hpp"

#include <cstdint>

namespace derivean::engine::proceduralAudio {

void initializeTurbulentFluidState(TurbulentFluidState& state, std::uint64_t seed = 0x464C5549ULL) noexcept;

// Spawns a single physical Minnaert (1933) / van den Doel (2005) chirping gas bubble into the granular bubble pool.
void spawnMinnaertBubbleVoice(TurbulentFluidState& state, double bubbleRadiusMeters, double ambientPressurePascals,
                              double liquidDensityKilogramsPerCubicMeter, double amplitudeGain, double stereoPan,
                              float sampleRateHertz) noexcept;

// Synthesizes one stereo sample of turbulent liquid flow, cascades, and surf from physical discharge Q, surface flow
// speed, breaking foam fraction, and Minnaert granular bubble populations (#721).
[[nodiscard]] StereoAudioSample synthesizeTurbulentFluidSample(TurbulentFluidState& state,
                                                               const ProceduralAudioSceneParameters& parameters,
                                                               float sampleRateHertz) noexcept;

} // namespace derivean::engine::proceduralAudio
