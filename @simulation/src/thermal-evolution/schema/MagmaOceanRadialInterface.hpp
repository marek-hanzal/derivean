#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::thermalEvolution {

// Radial super-adiabatic turbulent magma-ocean convective heat-transfer interface between two vertically adjacent
// cells (Priestley 1959; Solomatov 2000 Eq. 11; Lebrun et al. 2013 Eq. 4). Indexed directly by
// columnIndex * radialLayerCount + upperLayerIndex for O(1) deterministic column-local evaluation.
struct MagmaOceanRadialInterface {
    std::uint32_t lowerCellIndex = 0U;
    std::uint32_t upperCellIndex = 0U;
    std::size_t lowerToUpperEntryIndex = 0U;
    std::size_t upperToLowerEntryIndex = 0U;
    double adiabaticTemperatureRatio = 1.0;
    double turbulentConvectiveCoefficientWattsPerKelvinFourThirds = 0.0;
    double percolationThreshold = 0.40;
    double logSolidToLiquidViscosityContrast = 0.0;
    double radialDownConductanceWattsPerKelvin = 0.0;
    double upperCellHorizontalConductanceSumWattsPerKelvin = 0.0;
    bool valid = false;
};

} // namespace derivean::simulation::thermalEvolution
