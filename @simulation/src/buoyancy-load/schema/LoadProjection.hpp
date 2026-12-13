#pragma once

namespace derivean::simulation::planet {

// Each depth integral includes its reference density, in kg/m².
// The mixed terms multiply the local lower to upper viscosity ratio.
struct LoadProjection {
    double freeDenominator{};
    double mixedDenominator{};
    double surface{};
    double base{};
    double mixedSurface{};
    double mixedBase{};
    double normal{};
};

} // namespace derivean::simulation::planet
