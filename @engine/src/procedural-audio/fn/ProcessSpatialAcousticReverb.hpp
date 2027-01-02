#pragma once

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/schema/SpatialAcousticReverbState.hpp"
#include "procedural-audio/schema/StereoAudioSample.hpp"
#include "surface-acoustics/schema/AcousticEnvironmentSnapshot.hpp"

#include <cstdint>

namespace derivean::engine::proceduralAudio {

// Pre-allocates all tapped early-reflection and 8-channel Feedback Delay Network buffers once (zero runtime
// allocation).
void initializeSpatialAcousticReverbState(SpatialAcousticReverbState& state,
                                          std::uint32_t sampleRateHertz = defaultAudioSampleRateHertz);

void resetSpatialAcousticReverbDelayLines(SpatialAcousticReverbState& state) noexcept;

// Processes one stereo input sample through directional 3D SDF early reflections (up to 16 taps) and the Jot & Chaigne
// (1991) 8-channel unitary Hadamard Feedback Delay Network driven directly by #809 Eyring Auto-RT60.
[[nodiscard]] StereoAudioSample processSpatialAcousticReverbSample(
    SpatialAcousticReverbState& state, StereoAudioSample dryInput,
    const surfaceAcoustics::AcousticEnvironmentSnapshot& environment) noexcept;

} // namespace derivean::engine::proceduralAudio
