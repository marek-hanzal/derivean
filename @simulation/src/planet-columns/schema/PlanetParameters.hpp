#pragma once

#include <cstdint>

namespace derivean::simulation::planetColumns {

// Authoritative planetary initialization parameters and global geometric invariants.
struct PlanetParameters {
    std::uint64_t seed = 42U;
    std::uint32_t subdivisionLevel = 5U;
    double totalMassKilograms = 5.97217e24;
    double ironMassFraction = 0.30;
    double initialPotentialTemperatureKelvin = 2400.0;
    double mixingAmplitude = 0.05;
    double referenceRadiusMeters = 0.0;
    double surfaceGravityMetersPerSecondSquared = 0.0;
    double presentSolarConstantWattsPerSquareMeter = 1361.0;

    bool operator==(const PlanetParameters&) const = default;
};

} // namespace derivean::simulation::planetColumns
