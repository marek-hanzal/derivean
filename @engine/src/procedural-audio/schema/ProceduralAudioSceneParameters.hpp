#pragma once

#include "surface-acoustics/schema/AcousticEnvironmentSnapshot.hpp"

namespace derivean::engine::proceduralAudio {

// Continuous physical scene parameters driving the composite procedural audio synthesizer every frame (#721).
// All generators respond strictly to continuous physical properties (zero hardcoded material branches).
struct ProceduralAudioSceneParameters {
    double atmosphericPressureScale = 1.0;
    double atmosphericTemperatureKelvin = 293.15;

    // Aerodynamic flow and 3D signed-distance wind-shadowing (#708).
    double unoccludedWindSpeedMetersPerSecond = 0.0;
    double shelteredWindSpeedMetersPerSecond = 0.0;
    double upwindWindExposureFraction = 1.0;
    double enclosureFraction = 0.0;
    double listenerAirSpeedMetersPerSecond = 0.0;

    // Turbulent surface fluid flow and wave forcing (#683 / LocalSurfaceFlowSnapshot).
    double fluidDischargeCubicMetersPerSecond = 0.0;
    double fluidSurfaceSpeedMetersPerSecond = 0.0;
    double fluidDepthMeters = 0.0;
    double fluidBreakingFoamFraction = 0.0;
    double fluidWaveExposureFraction = 0.0;
    double fluidSourceDistanceMeters = 12.0;
    double fluidSourceStereoPan = 0.0;
    double fluidDensityKilogramsPerCubicMeter = 1'000.0;

    // Grounded stride locomotion and continuous substrate contact properties.
    double groundedStrideSpeedMetersPerSecond = 0.0;
    bool listenerGrounded = false;
    bool listenerFlying = false;
    double substrateDensityKilogramsPerCubicMeter = 2'650.0;
    double substrateYieldStrengthPascals = 8.0e7;
    double substratePorosityFraction = 0.12;
    double substrateMoistureFraction = 0.0;
    double substrateShallowFluidDepthMeters = 0.0;

    // Master output gain and real-time 3D signed-distance acoustic environment (#809).
    double masterVolumeGain = 0.85;
    surfaceAcoustics::AcousticEnvironmentSnapshot acousticEnvironment{};
};

} // namespace derivean::engine::proceduralAudio
