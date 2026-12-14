#pragma once
#include <cstdint>

namespace derivean::application::test::initialPlanet {
struct Probe {
    std::uint32_t point;
    double distanceMeters;
    double temperatureKelvin;
    double pressurePascals;
    double densityKilogramsPerCubicMeter;
    double ironLiquidMassFraction;
    double silicateLiquidMassFraction;
};
} // namespace derivean::application::test::initialPlanet
