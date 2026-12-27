#pragma once

#include <limits>

namespace derivean::simulation::columnThermal {

// Aggregated energy transfers, solid-angle-weighted surface state, and insolation-weighted bare Bond albedo.
struct ColumnThermalTotals {
    double radiatedEnergyJoules = 0.0;
    double solarInputEnergyJoules = 0.0;
    double radiogenicHeatJoules = 0.0;
    double coreHeatExtractedJoules = 0.0;
    double weightedSurfaceTemperature = 0.0;
    double weightedBareBondAlbedo = 0.0;
    double weightedLiquidFraction = 0.0;
    double minimumSurfaceTemperatureKelvin = std::numeric_limits<double>::infinity();
};

} // namespace derivean::simulation::columnThermal
