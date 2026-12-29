#pragma once

#include "planet-run/schema/PlanetInitializationMode.hpp"

#include <cstdint>

namespace derivean::engine::planetRun {

struct Configuration {
    std::uint64_t seed = 42U;
    // Geodesic icosahedral subdivision level: 4 -> 2,562 cols, 5 -> 10,242 cols, 6 -> 40,962 cols (default).
    unsigned surfaceRefinements = 6U;
    // Deep Time spans 4 568 000 000 Julian years. Each default interval covers 1 000 000 Julian years.
    std::uint64_t stepCount = 4568U;
    std::uint64_t targetStep = 0U;
    double mixingAmplitude = 0.05;
    double massKilograms = 5.97217e24;
    double ironMassFraction = 0.30;
    double potentialTemperatureKelvin = 2400.0;
    bool enableAtmosphere = true;
    bool enableBiosphere = true;
    PlanetInitializationMode initializationMode = PlanetInitializationMode::DeepTimeFormation;

    bool operator==(const Configuration&) const = default;
};

} // namespace derivean::engine::planetRun
