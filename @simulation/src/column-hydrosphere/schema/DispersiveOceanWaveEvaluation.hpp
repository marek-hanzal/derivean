#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::columnHydrosphere {

struct DispersiveOceanWaveQuery {
    core::Vector3Double surfaceDirectionUnit{0.0, 1.0, 0.0};
    double planetRadiusMeters = 6.371e6;
    double surfaceGravityMetersPerSecondSquared = 9.80665;
    double localWaterDepthMeters = 0.0;
    double significantWaveHeightMeters = 0.0;
    double peakWavePeriodSeconds = 0.0;
    core::Vector3Double dominantWaveDirectionUnit{1.0, 0.0, 0.0};
    double elapsedSeconds = 0.0;
    std::uint64_t planetSeed = 0U;
    double filterWidthMeters = 0.25;
    double seaIceConcentrationFraction = 0.0;
    double seaIceThicknessMeters = 0.0;
    double marginalIcePenetrationMeters = 0.0;
    double floatingFloeDiameterMeters = 0.0;
    bool suppressResolvedSwellScale = false;
    bool computeDirectionalWaveFlux = false;
};

struct DispersiveOceanWaveSample {
    double elevationDeltaMeters = 0.0;
    double breakingFraction = 0.0;
    double effectiveSignificantHeightMeters = 0.0;
    double breakingHeightLimitMeters = 0.0;
    // Sphere-tangent 2D multi-directional linear wave propagation flux [m] (multiply by shallow-water celerity for q).
    core::Vector3Double wavePropagationFluxWorldMeters{};
};

} // namespace derivean::simulation::columnHydrosphere
