#pragma once

#include "material/type/MaterialIdentifier.hpp"

#include <cstdint>

namespace derivean::engine::voxel {

struct VoxelColumnSample {
    bool hasValidHit = false;
    std::uint32_t columnEastIndex = 0;
    std::uint32_t columnNorthIndex = 0;

    double localEastMeters = 0.0;
    double localNorthMeters = 0.0;
    double quantizedSurfaceHeightMeters = 0.0;
    double continuousSurfaceHeightMeters = 0.0;

    std::int32_t integerVoxelTopIndex = 0;
    std::uint8_t surfaceLayerSixteenths = 0;
    double surfaceLayerMillimeters = 0.0;

    simulation::material::MaterialIdentifier materialIdentifier = simulation::material::MaterialIdentifier::Void;
    double magmaDepthMeters = 0.0;
    double temperatureKelvin = 0.0;
    double densityKilogramsPerCubicMeter = 0.0;
    double viscosityPascalSeconds = 0.0;
    double flowSpeedMetersPerSecond = 0.0;
    double flowEastMetersPerSecond = 0.0;
    double flowNorthMetersPerSecond = 0.0;
    double depthRateMetersPerSecond = 0.0;
    double temperatureRateKelvinPerSecond = 0.0;
};

} // namespace derivean::engine::voxel
