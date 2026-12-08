#pragma once

namespace derivean::simulation::planet {

// Instantaneous two-stream grey broadband radiative fluxes [W/m^2] for surface, lower atmosphere,
// upper atmosphere, and top-of-atmosphere boundaries (Pierrehumbert 2010 Ch. 3-4).
// Longwave stream anomalies are referenced to sigma * T_space^4 for cancellation-free equilibrium.
struct TwoLayerRadiativeFluxes {
    double surfaceAbsorbedShortwaveWattsPerSquareMeter = 0.0;
    double lowerLayerAbsorbedShortwaveWattsPerSquareMeter = 0.0;
    double upperLayerAbsorbedShortwaveWattsPerSquareMeter = 0.0;
    double topOfAtmosphereAbsorbedShortwaveWattsPerSquareMeter = 0.0;
    double topOfAtmosphereReflectedShortwaveWattsPerSquareMeter = 0.0;

    double surfaceNetLongwaveHeatingWattsPerSquareMeter = 0.0;
    double lowerLayerNetLongwaveHeatingWattsPerSquareMeter = 0.0;
    double upperLayerNetLongwaveHeatingWattsPerSquareMeter = 0.0;
    double topOfAtmosphereNetOutgoingLongwaveWattsPerSquareMeter = 0.0;

    double interfaceDownwardLongwaveAnomalyWattsPerSquareMeter = 0.0;
    double surfaceDownwardLongwaveAnomalyWattsPerSquareMeter = 0.0;
    double surfaceUpwardLongwaveAnomalyWattsPerSquareMeter = 0.0;
    double interfaceUpwardLongwaveAnomalyWattsPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::planet
