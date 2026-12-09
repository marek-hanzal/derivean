#pragma once

#include <cmath>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Gnomonic chart in meters, with the origin on the sphere and local Y radially up.
// The rationalized sagitta avoids subtracting two Earth-scale radii near the observer.
[[nodiscard]] inline glm::dvec3 projectSurfaceChart(glm::dvec2 chartMeters, double radiusMeters) noexcept {
    const glm::dvec2 scaled = chartMeters / radiusMeters;
    const double squaredOffset = scaled.x * scaled.x + scaled.y * scaled.y;
    const double length = std::sqrt(1.0 + squaredOffset);
    return {chartMeters.x / length, -radiusMeters * squaredOffset / (length * (1.0 + length)),
        chartMeters.y / length};
}

} // namespace derivean::engine::surfaceExplorer
