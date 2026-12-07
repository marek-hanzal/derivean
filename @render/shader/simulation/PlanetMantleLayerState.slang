#pragma once

// Keep the six 16-byte rows in sync with GpuPlanetMantleLayerState.hpp.
struct PlanetMantleLayerState {
    float4 lowerAndBroadState;
    float2 chemicalCrustAndFelsicFraction;
    uint crustAgeWholeSecondsHigh;
    float lithosphereThicknessMeters;
    float4 densityViscosityAndTopography;
    float4 massConservationState;
    float4 meltDepletionAndReplenishmentState;
    float2 replenishedMeltDepletionState;
    uint2 crustAgeLowWords; // x = lower whole seconds word, y = fractional seconds word
};
