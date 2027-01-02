#pragma once

#include "procedural-audio/schema/AudioFilterState.hpp"

namespace derivean::engine::proceduralAudio {

// Continuous real-time DSP state for multi-layer aerodynamic wind, gusts, and Strouhal Aeolian edge resonance.
struct AerodynamicWindState {
    AudioNoiseGeneratorState leftNoise{};
    AudioNoiseGeneratorState rightNoise{};
    AudioNoiseGeneratorState gustNoise{};

    // Three incommensurate slow turbulence envelope smoothers driving organic multi-second wind swells.
    float gustSlowState = 0.35f;
    float gustMediumState = 0.25f;
    float gustFastState = 0.15f;

    // Stereo-decorrelated filter banks: sub-pressure bed, lower shear band, upper shear band, and Aeolian edge tone.
    StateVariableFilterState leftPressureBedFilter{};
    StateVariableFilterState rightPressureBedFilter{};
    StateVariableFilterState leftLowerShearFilter{};
    StateVariableFilterState rightLowerShearFilter{};
    StateVariableFilterState leftUpperShearFilter{};
    StateVariableFilterState rightUpperShearFilter{};
    StateVariableFilterState leftAeolianResonator{};
    StateVariableFilterState rightAeolianResonator{};

    float smoothedWindSpeedMetersPerSecond = 0.0f;
    float smoothedExposureFraction = 1.0f;
    float smoothedAtmosphericGain = 0.0f;
};

} // namespace derivean::engine::proceduralAudio
