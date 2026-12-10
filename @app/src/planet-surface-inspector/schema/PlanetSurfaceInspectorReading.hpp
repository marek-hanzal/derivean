#pragma once

#include <cstddef>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::application {

struct PlanetSurfaceInspectorReading {
    glm::dvec3 playerDirection;
    std::size_t cellIndex;
    double surfaceTemperatureKelvin;
    double lithosphereThicknessMeters;
    double groundElevationMeters;
    double altitudeMeters;
    double verticalMetersPerSecond;
    double cruiseMetersPerSecond;
    bool flying;
    std::optional<std::size_t> visibleSurfaceChunks;
};

} // namespace derivean::application
