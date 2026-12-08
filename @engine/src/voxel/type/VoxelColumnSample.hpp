#pragma once

#include "material/type/MaterialIdentifier.hpp"

#include <cstdint>
#include <optional>

namespace derivean::engine::voxel {

struct VoxelColumnSample {
    bool hasValidHit = false;
    std::uint32_t columnEastIndex = 0U;
    std::uint32_t columnNorthIndex = 0U;

    double localEastMeters = 0.0;
    double localNorthMeters = 0.0;
    double quantizedSurfaceHeightMeters = 0.0;
    double continuousSurfaceHeightMeters = 0.0;

    std::int32_t integerVoxelTopIndex = 0;
    std::uint8_t surfaceLayerSixteenths = 0U;
    double surfaceLayerMillimeters = 0.0;

    simulation::material::MaterialIdentifier materialIdentifier = simulation::material::MaterialIdentifier::Air;
    double fluidDepthMeters = 0.0;
    double bedrockElevationMeters = 0.0;
    double temperatureKelvin = 0.0;
    double solidFraction = 0.0;
    double densityKilogramsPerCubicMeter = 0.0;
    double viscosityPascalSeconds = 0.0;
    double flowSpeedMetersPerSecond = 0.0;
    double flowEastMetersPerSecond = 0.0;
    double flowNorthMetersPerSecond = 0.0;
    std::optional<double> depthRateMetersPerSecond;
    std::optional<double> temperatureRateKelvinPerSecond;
    double outgoingLongwaveFluxWattsPerSquareMeter = 0.0;
};

} // namespace derivean::engine::voxel
