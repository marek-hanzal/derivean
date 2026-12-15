#pragma once
#include "flight-coverage/schema/ProjectedRegion.hpp"
#include "flight-coverage/schema/ProjectedTriangle.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <cmath>
#include <span>

namespace derivean::render::flightCoverage {
inline double projectedDoubleArea(const ProjectedTriangle& triangle) {
    const auto& horizontal = triangle.horizontal;
    const auto& vertical = triangle.vertical;
    return std::abs((horizontal[1] - horizontal[0]) * (vertical[2] - vertical[0]) -
                    (vertical[1] - vertical[0]) * (horizontal[2] - horizontal[0]));
}

void classifySupport(const FlightTerrain& terrain, std::span<const ProjectedRegion> regions,
                     std::span<ProjectedTriangle> triangles);
} // namespace derivean::render::flightCoverage
