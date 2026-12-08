#pragma once

namespace derivean::simulation::radiativeCooling {

struct RadiativeCoolingState {
    double temperatureKelvin;
    double storedEnergyJoulesPerSquareMeter;
    double emittedEnergyJoulesPerSquareMeter;
    double radiativeFluxWattsPerSquareMeter;
};

} // namespace derivean::simulation::radiativeCooling
