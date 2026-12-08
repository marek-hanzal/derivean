#pragma once

// Keep the 16-byte layout in sync with @engine/src/gpu/type/GpuPlanetAtmosphereTracerEdgeFlux.hpp.
struct PlanetAtmosphereTracerEdgeFlux {
    // x = lowerLowOrderMassFlux [kg/s], y = lowerAntidiffusiveMassFlux [kg/s],
    // z = upperLowOrderMassFlux [kg/s], w = upperAntidiffusiveMassFlux [kg/s]
    float4 layerLowOrderAndAntidiffusiveMassFluxes;
};
