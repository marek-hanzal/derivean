#pragma once

// Keep the two 16-byte rows in sync with @render/src/planet/type/PlanetAtmosphereTracerUniforms.hpp.
struct PlanetAtmosphereTracerUniforms {
    // x = tracerTransportEnabledFlag, y = lowerSedimentationTimescaleSeconds [s],
    // z = upperRemovalTimescaleSeconds [s], w = verticalTracerExchangeEnabledFlag
    float4 tracerFlagsAndTimescales;
    // x = lowerShortwaveExtinctionCrossSection [m^2/kg], y = upperShortwaveExtinctionCrossSection [m^2/kg],
    // z = minimumTracerMassRegularization [kg/m^2], w = maximumTracerOpticalDepth
    float4 tracerOpticsAndBounds;
};
