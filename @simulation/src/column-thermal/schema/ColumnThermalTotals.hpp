#pragma once

namespace derivean::simulation::columnThermal {

// Aggregated energy transfers and solid-angle-weighted surface temperature over a column or deterministic chunk.
struct ColumnThermalTotals {
    double radiatedEnergyJoules = 0.0;
    double solarInputEnergyJoules = 0.0;
    double radiogenicHeatJoules = 0.0;
    double coreHeatExtractedJoules = 0.0;
    double weightedSurfaceTemperature = 0.0;
};

} // namespace derivean::simulation::columnThermal
