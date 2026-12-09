#pragma once

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

void appendRegionalSurfaceWall(std::vector<glm::vec4>& destination, glm::vec4 chunk,
    glm::dvec2 start, glm::dvec2 end, glm::dvec3 ownerPlane, double lowerElevationMeters,
    double upperElevationMeters, double radiusMeters);

} // namespace derivean::render::world
