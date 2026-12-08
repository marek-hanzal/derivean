#pragma once

namespace derivean::simulation::planet {

// Closed-form analytic radiative equilibrium solution for the two-layer grey atmosphere
// with Kirchhoff surface reflection and optional atmospheric shortwave absorption (Pierrehumbert 2010 Ch. 3-4).
struct TwoLayerRadiativeEquilibrium {
    double surfaceTemperatureKelvin = 0.0;
    double lowerLayerTemperatureKelvin = 0.0;
    double upperLayerTemperatureKelvin = 0.0;
    double topOfAtmosphereNetOutgoingLongwaveWattsPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::planet
