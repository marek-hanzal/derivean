#pragma once

#include "material/type/MaterialIdentifier.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::voxel {

// Authoritative local 0.125 m voxel column field with 1/16 (7.8125 mm) vertical surface layer precision.
struct LocalVoxelPatch {
    std::uint32_t columnCountEast = 160U;
    std::uint32_t columnCountNorth = 160U;
    double columnSpacingMeters = 0.125;

    double referenceLocalDepthMeters = 2.0;
    double planetaryDatumOffsetMeters = 0.0;
    double planetaryReferenceTemperatureKelvin = 2250.0;

    double elapsedLocalTimeSeconds = 0.0;
    std::uint64_t completedLocalStepCount = 0;
    double initialTotalVolumeCubicMeters = 0.0;
    double currentTotalVolumeCubicMeters = 0.0;
    double relativeVolumeDrift = 0.0;
    double lastLocalCourantNumber = 0.0;

    // Structure-of-Arrays authoritative physical column state.
    std::vector<double> magmaDepthMeters;
    std::vector<double> momentumEastMetersSquaredPerSecond;
    std::vector<double> momentumNorthMetersSquaredPerSecond;
    std::vector<double> depthTemperatureProduct;
    std::vector<double> temperatureKelvin;
    std::vector<double> depthRateMetersPerSecond;
    std::vector<double> temperatureRateKelvinPerSecond;

    // Authoritative discrete voxel + 1/16 vertical surface layer representation.
    std::vector<std::int32_t> integerVoxelTopIndex;
    std::vector<std::uint8_t> surfaceLayerSixteenths;
    std::vector<simulation::material::MaterialIdentifier> materialIdentifiers;

    // Scratch buffers reused across substeps to avoid heap allocations and redundant sqrt/divides.
    std::vector<double> scratchVelocityEast;
    std::vector<double> scratchVelocityNorth;
    std::vector<double> scratchWaveSpeed;
    std::vector<double> scratchHydrostaticPressure;
    std::vector<double> scratchDepthFlux;
    std::vector<double> scratchEnthalpyFlux;
    std::vector<double> scratchMomentumEastFlux;
    std::vector<double> scratchMomentumNorthFlux;
    std::vector<float> scratchMeshedTopHeightMeters;
    std::vector<float> scratchMeshedFlowSpeed;
};

} // namespace derivean::engine::voxel
