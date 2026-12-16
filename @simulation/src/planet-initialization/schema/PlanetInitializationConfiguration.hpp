#pragma once

#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"

#include <cstdint>

namespace derivean::simulation::planetInitialization {

inline constexpr std::uint32_t initializationAlgorithmVersion = 3U;
inline constexpr double defaultPlanetarySulfurMassFraction = 0.001;

struct PlanetInitializationConfiguration {
    std::uint64_t seed = 42U;
    std::uint32_t subdivisionLevel = world::voronoiSphere::highDetailPlanetarySubdivisionLevel; // 5 -> 10,242 columns
    std::uint32_t radialLayerCount = 8U;
    double massKilograms = 5.97217e24;
    double ironMassFraction = 0.30;
    double silicateMassFraction = 1.0 - 0.30 - defaultPlanetarySulfurMassFraction;
    double sulfurMassFraction = defaultPlanetarySulfurMassFraction;
    double potentialTemperatureKelvin = 2400.0;
    double mixingAmplitude = 0.05;

    bool operator==(const PlanetInitializationConfiguration&) const noexcept = default;
};

} // namespace derivean::simulation::planetInitialization
