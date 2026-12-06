#pragma once

#include "math/type/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

struct PlanetCellSample {
    std::uint32_t cellIndex = 0U;
    std::uint8_t polygonVertexCount = 6U;

    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    math::Vector3Double unitDirection;
    double cellAreaSquareMeters = 0.0;

    double magmaDepthMeters = 0.0;
    double surfaceElevationOffsetMeters = 0.0;
    double temperatureKelvin = 0.0;
    double densityKilogramsPerCubicMeter = 0.0;
    double viscosityPascalSeconds = 0.0;

    double flowSpeedMetersPerSecond = 0.0;
    double flowEastMetersPerSecond = 0.0;
    double flowNorthMetersPerSecond = 0.0;

    double depthRateMetersPerSecond = 0.0;
    double temperatureRateKelvinPerSecond = 0.0;
};

} // namespace derivean::simulation::planet
