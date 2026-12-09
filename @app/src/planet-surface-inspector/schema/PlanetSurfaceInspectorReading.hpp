#pragma once

#include <glm/vec3.hpp>
#include <cstddef>
#include <optional>

namespace derivean::application {

struct PlanetSurfaceInspectorReading {
    glm::dvec3 playerDirection;
    std::size_t regionIndex;
    double regionalTemperatureKelvin;
    double regionalSolidDepthMeters;
    double groundElevationMeters;
    double altitudeMeters;
    double verticalMetersPerSecond;
    double cruiseMetersPerSecond;
    bool flying;
    std::optional<std::size_t> visibleSurfaceChunks;
};

} // namespace derivean::application
