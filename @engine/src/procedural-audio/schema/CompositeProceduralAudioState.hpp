#pragma once

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/schema/AerodynamicWindState.hpp"
#include "procedural-audio/schema/AtmosphericShockWaveState.hpp"
#include "procedural-audio/schema/ModalImpactAndFootstepState.hpp"
#include "procedural-audio/schema/SpatialAcousticReverbState.hpp"
#include "procedural-audio/schema/TurbulentFluidState.hpp"

#include <cstdint>

namespace derivean::engine::proceduralAudio {

// Complete real-time composite procedural physical audio engine state (#721): combines aerodynamic wind, Minnaert
// turbulent liquid flow, modal solid impacts/footsteps, atmospheric shock waves/thunder, and 3D SDF early reflections
// plus Hadamard FDN late reverberation with DC blocking and soft peak limiting.
struct CompositeProceduralAudioState {
    std::uint32_t sampleRateHertz = defaultAudioSampleRateHertz;
    AerodynamicWindState aerodynamicWind{};
    TurbulentFluidState turbulentFluid{};
    ModalImpactAndFootstepState modalImpactsAndSteps{};
    AtmosphericShockWaveState atmosphericShockWaves{};
    SpatialAcousticReverbState spatialReverb{};

    // First-order 14 Hz direct-current-blocking high-pass filter states on master stereo output.
    float directCurrentBlockerPreviousInputLeft = 0.0f;
    float directCurrentBlockerPreviousOutputLeft = 0.0f;
    float directCurrentBlockerPreviousInputRight = 0.0f;
    float directCurrentBlockerPreviousOutputRight = 0.0f;
    float limiterEnvelope = 1.0f;
    bool initialized = false;
};

} // namespace derivean::engine::proceduralAudio
