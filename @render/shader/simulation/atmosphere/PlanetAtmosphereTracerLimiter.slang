#pragma once

// Keep the 16-byte layout in sync with @engine/src/gpu/type/GpuPlanetAtmosphereTracerLimiter.hpp.
struct PlanetAtmosphereTracerLimiter {
    // x = lowerPositiveAntidiffusiveFactor, y = lowerNegativeAntidiffusiveFactor,
    // z = upperPositiveAntidiffusiveFactor, w = upperNegativeAntidiffusiveFactor
    float4 layerAntidiffusiveAdmissibilityFactors;
};
