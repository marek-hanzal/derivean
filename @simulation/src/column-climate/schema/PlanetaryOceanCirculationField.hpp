#pragma once

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnClimate {

// Steady-state spherical Stommel-Ekman wind-driven barotropic ocean circulation and coastal upwelling snapshot (SI).
struct PlanetaryOceanCirculationField {
    std::vector<std::uint8_t> activeOceanMask;
    std::vector<double> barotropicStreamfunctionCubicMetersPerSecond;
    std::vector<double> edgeVolumeFluxCubicMetersPerSecond;
    std::vector<double> oceanVelocityEastMetersPerSecond;
    std::vector<double> oceanVelocityNorthMetersPerSecond;
    std::vector<double> ekmanUpwellingVelocityMetersPerSecond;
    std::vector<double> oceanHeatConvergenceWattsPerSquareMeter;
    double peakGyreTransportSverdrups = 0.0;
    bool hasActiveOceanCirculation = false;
};

} // namespace derivean::simulation::columnClimate
