#pragma once

#include "procedural-audio/schema/ModalImpactAndFootstepState.hpp"
#include "procedural-audio/schema/ProceduralAudioSceneParameters.hpp"
#include "procedural-audio/schema/SolidImpactEvent.hpp"
#include "procedural-audio/schema/StereoAudioSample.hpp"
#include "procedural-audio/schema/TurbulentFluidState.hpp"

#include <cstdint>

namespace derivean::engine::proceduralAudio {

void initializeModalImpactAndFootstepState(ModalImpactAndFootstepState& state,
                                           std::uint64_t seed = 0x4D4F4441ULL) noexcept;

// Triggers a physical modal solid impact or footstep contact parameterized continuously by density, yield strength,
// porosity, moisture, object radius, impulse, distance, and Doppler pitch ratio (van den Doel, Kry & Pai 2001).
void triggerModalSolidImpact(ModalImpactAndFootstepState& state, TurbulentFluidState* optionalFluidState,
                             const SolidImpactEvent& event, double atmosphericPressureScale,
                             float sampleRateHertz) noexcept;

// Advances grounded stride cadence (dual-phase heel-strike + toe push-off) and synthesizes one stereo sample across
// all active modal solid impact and footstep voices (#721).
[[nodiscard]] StereoAudioSample synthesizeModalImpactsAndStepsSample(ModalImpactAndFootstepState& state,
                                                                     TurbulentFluidState* optionalFluidState,
                                                                     const ProceduralAudioSceneParameters& parameters,
                                                                     float sampleRateHertz) noexcept;

} // namespace derivean::engine::proceduralAudio
