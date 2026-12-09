#pragma once

namespace derivean::simulation::mixtureRadialCooling {

struct MixtureCoolingBoundary {
    double temperatureKelvin;
    double radiativeFluxWattsPerSquareMeter;
    double emittedJoulesPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::mixtureRadialCooling
