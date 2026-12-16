#pragma once

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <glm/vec4.hpp>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::render::world {

// Computes per-cell world-space tangent elevation gradients (xyz) and surface elevations in meters (w)
// from the authoritative Voronoi surfaceRadiusMeters field for strictly matte orbital relief hillshading
// (Horn 1981, see docs/credits.md). Zero relief yields strictly zero gradient.
[[nodiscard]] std::vector<glm::vec4> computeGlobeReliefGradients(
    const derivean::world::voronoiSphere::VoronoiSphereGrid& grid, double meanSurfaceRadiusMeters,
    std::span<const double> surfaceElevationsMeters, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::render::world
