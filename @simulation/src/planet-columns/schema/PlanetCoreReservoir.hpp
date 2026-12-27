#pragma once

namespace derivean::simulation::planetColumns {

// Global conserved metallic core thermal and mass reservoir.
struct PlanetCoreReservoir {
    double massKilograms = 0.0;
    double radiusMeters = 0.0;
    double temperatureKelvin = 0.0;
    double specificHeatCapacityJoulesPerKilogramKelvin = 0.0;
    double internalEnergyJoules = 0.0;
    double internalEnergyCompensationJoules = 0.0;
};

} // namespace derivean::simulation::planetColumns
