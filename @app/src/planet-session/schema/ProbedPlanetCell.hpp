#pragma once

#include <cstddef>
#include <glm/vec3.hpp>

namespace derivean::application {

struct ProbedPlanetCell {
    glm::dvec3 unitDirection{1.0, 0.0, 0.0};
    std::size_t regionIndex = 0U;
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double surfaceTemperatureKelvin = 0.0;
    double solidDepthMeters = 0.0;
    double elevationMeters = 0.0;
    double localSolarSecondOfDay = 0.0;
    bool hasLocalSolarTime = false;
};

} // namespace derivean::application
