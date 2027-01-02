#pragma once

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/schema/AtmosphericShockWaveEvent.hpp"
#include "procedural-audio/schema/CompositeProceduralAudioState.hpp"
#include "procedural-audio/schema/ProceduralAudioSceneParameters.hpp"
#include "procedural-audio/schema/SolidImpactEvent.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::proceduralAudio {

// Initializes all composite procedural physical audio generators and pre-allocates spatial reverb delay lines.
void initializeCompositeProceduralAudioState(CompositeProceduralAudioState& state,
                                             std::uint32_t sampleRateHertz = defaultAudioSampleRateHertz,
                                             std::uint64_t seed = 0x444552495645414EULL);

// Silences all active voices, filter states, and spatial reverb delay lines in-place with zero heap allocations.
void silenceCompositeProceduralAudioState(CompositeProceduralAudioState& state) noexcept;

void triggerCompositeSolidImpactEvent(CompositeProceduralAudioState& state, const SolidImpactEvent& event,
                                      double atmosphericPressureScale = 1.0) noexcept;

void triggerCompositeAtmosphericShockWaveEvent(CompositeProceduralAudioState& state,
                                               const AtmosphericShockWaveEvent& event) noexcept;

// Renders frameCount interleaved stereo float frames (2 * frameCount floats) into interleavedStereoOutput with
// zero dynamic allocations, integrating wind, turbulent fluid, modal impacts/footsteps, shock waves, 3D SDF early
// reflections, Hadamard FDN late reverb, DC blocking, and soft peak limiting (#721).
void renderCompositeProceduralAudioBlock(CompositeProceduralAudioState& state,
                                         const ProceduralAudioSceneParameters& parameters,
                                         std::span<float> interleavedStereoOutput, std::size_t frameCount) noexcept;

} // namespace derivean::engine::proceduralAudio
