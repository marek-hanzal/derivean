#pragma once

#include <cstdint>
#include <vector>

namespace derivean::simulation::planet {

// Structure-of-Arrays authoritative global planetary state on the Spherical Centroidal Voronoi Tessellation grid.
struct PlanetState {
    double elapsedTimeSeconds = 0.0;
    std::uint64_t completedStepCount = 0;

    double initialTotalMagmaMassKilograms = 0.0;
    double initialTotalThermalEnergyJoules = 0.0;
    double lastCourantFriedrichsLewyNumber = 0.0;

    std::vector<double> magmaDepthMeters;
    std::vector<double> momentumComponentX;
    std::vector<double> momentumComponentY;
    std::vector<double> momentumComponentZ;
    std::vector<double> depthTemperatureProduct;
    std::vector<double> temperatureKelvin;

    // Cached per-step tendencies for live diagnostics inspection.
    std::vector<double> depthRateMetersPerSecond;
    std::vector<double> temperatureRateKelvinPerSecond;

    // Scratch buffers reused across substeps to avoid per-step heap allocations and redundant sqrt/divides.
    std::vector<double> scratchVelocityX;
    std::vector<double> scratchVelocityY;
    std::vector<double> scratchVelocityZ;
    std::vector<double> scratchWaveSpeedMetersPerSecond;
    std::vector<double> scratchHydrostaticPressure;
    std::vector<double> scratchDepthFluxAccumulator;
    std::vector<double> scratchEnthalpyFluxAccumulator;
    std::vector<double> scratchMomentumFluxX;
    std::vector<double> scratchMomentumFluxY;
    std::vector<double> scratchMomentumFluxZ;
};

} // namespace derivean::simulation::planet
