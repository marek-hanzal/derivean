#pragma once

#include <vector>

namespace derivean::simulation::columnClimate {

// Full 2D planetary surface wind field (3-cell base + Matsuno-Gill thermal deflection + cross-ridge orographic
// blocking) paired with closed-form divergence-free atmospheric streamfunction and edge volume fluxes (SI).
struct TwoDimensionalSurfaceWindField {
    double meanSurfaceTemperatureKelvin = 0.0;
    double referenceLandWindSpeedMetersPerSecond = 0.0;
    double referenceOceanWindSpeedMetersPerSecond = 0.0;
    double surfaceAirDensityKilogramsPerCubicMeter = 0.0;
    std::vector<double> windEastMetersPerSecond;
    std::vector<double> windNorthMetersPerSecond;
    std::vector<double> windSpeedTenMetersPerSecond;
    std::vector<double> atmosphericStreamfunctionSquareMetersPerSecond;
    std::vector<double> atmosphericEdgeFluxCubicMetersPerSecond;
    std::vector<double> seaLevelReducedTemperatureKelvin;
};

} // namespace derivean::simulation::columnClimate
