#pragma once

#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"

#include <cstdint>

namespace derivean::simulation::planetInitialization {

inline constexpr std::uint32_t initializationAlgorithmVersion = 2U;

struct PlanetInitializationConfiguration {
    std::uint64_t seed = 42U;
    std::uint32_t subdivisionLevel = world::voronoiSphere::standardPlanetarySubdivisionLevel; // 4 -> 2,562 columns
    std::uint32_t radialLayerCount = 8U;
    double massKilograms = 5.97217e24;
    double ironMassFraction = 0.30;
    double silicateMassFraction = 0.70;
    double potentialTemperatureKelvin = 2400.0;
    double mixingAmplitude = 0.05;

    bool operator==(const PlanetInitializationConfiguration&) const noexcept = default;
};

} // namespace derivean::simulation::planetInitialization
