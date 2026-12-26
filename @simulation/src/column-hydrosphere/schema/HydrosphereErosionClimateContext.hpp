#pragma once

#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {

// Steady-state climate forcing exported by evolveColumnHydrosphere without redundant Helmholtz solves
// for coupled deep-time fluvial and coastal surface erosion.
struct HydrosphereErosionClimateContext {
    std::vector<std::uint8_t> subBoilingMask;
    std::vector<double> grossPrecipitationMetersPerSecond;
    std::vector<double> potentialEvaporationMetersPerSecond;
    std::vector<float> equilibriumSnowIceFraction;
    std::vector<float> equilibriumGlacierFraction;
    std::vector<double> snowfallMassBalanceMetersPerSecond;
    columnClimate::TwoDimensionalSurfaceWindField surfaceWindField{};
    bool valid = false;
};

} // namespace derivean::simulation::columnHydrosphere
