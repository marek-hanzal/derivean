#pragma once

#include "procedural-audio/schema/AerodynamicWindState.hpp"
#include "procedural-audio/schema/ProceduralAudioSceneParameters.hpp"
#include "procedural-audio/schema/StereoAudioSample.hpp"

#include <cstdint>

namespace derivean::engine::proceduralAudio {

void initializeAerodynamicWindState(AerodynamicWindState& state, std::uint64_t seed = 0x57494E44ULL) noexcept;

// Synthesizes one stereo sample of multi-layer physical aerodynamic wind: slow multi-octave gust turbulence,
// warm atmospheric pressure bed, gust-brightening terrain shear rush, and Strouhal (1878) Aeolian edge resonance,
// physically attenuated by 3D signed-distance wind shadowing (#708, #721).
[[nodiscard]] StereoAudioSample synthesizeAerodynamicWindSample(AerodynamicWindState& state,
                                                                const ProceduralAudioSceneParameters& parameters,
                                                                float sampleRateHertz) noexcept;

} // namespace derivean::engine::proceduralAudio
