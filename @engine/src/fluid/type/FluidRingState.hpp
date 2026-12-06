#pragma once

#include <cstdint>
#include <vector>

namespace derivean::engine::fluid {

// Single level of the nested conservative finite-volume fluid cascade (64 x 64 columns).
struct FluidRingState {
    std::uint32_t ringLevel = 0U;
    std::uint32_t columnCountEast = 64U;
    std::uint32_t columnCountNorth = 64U;
    double columnSpacingMeters = 0.125;
    double referenceDepthMeters = 0.45;
    double referenceTemperatureKelvin = 2250.0;

    double accumulatedShiftEastMeters = 0.0;
    double accumulatedShiftNorthMeters = 0.0;

    double elapsedTimeSeconds = 0.0;
    std::uint64_t completedStepCount = 0ULL;
    double initialTotalVolumeCubicMeters = 0.0;
    double currentTotalVolumeCubicMeters = 0.0;
    double relativeVolumeDrift = 0.0;
    double lastCourantNumber = 0.0;

    // Structure-of-Arrays authoritative physical state.
    std::vector<double> fluidDepthMeters;
    std::vector<double> momentumEastMetersSquaredPerSecond;
    std::vector<double> momentumNorthMetersSquaredPerSecond;
    std::vector<double> depthTemperatureProduct;
    std::vector<double> temperatureKelvin;
    std::vector<double> depthRateMetersPerSecond;
    std::vector<double> temperatureRateKelvinPerSecond;

    // Reusable per-substep scratch buffers (zero heap allocation during stepping).
    std::vector<double> scratchVelocityEast;
    std::vector<double> scratchVelocityNorth;
    std::vector<double> scratchWaveSpeed;
    std::vector<double> scratchHydrostaticPressure;
    std::vector<double> scratchDepthFlux;
    std::vector<double> scratchEnthalpyFlux;
    std::vector<double> scratchMomentumEastFlux;
    std::vector<double> scratchMomentumNorthFlux;
    std::vector<double> scratchShiftBuffer;
};

} // namespace derivean::engine::fluid
