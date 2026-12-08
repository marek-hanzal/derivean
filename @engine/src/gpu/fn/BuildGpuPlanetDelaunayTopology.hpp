#pragma once

#include "gpu/type/GpuPlanetDelaunayTriangleTopology.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <vector>

namespace derivean::engine::gpu {

// An empty result indicates unsupported or degenerate input topology.
std::vector<GpuPlanetDelaunayTriangleTopology> buildGpuPlanetDelaunayTopology(
    const simulation::sphere::VoronoiSphereGrid& grid
);

} // namespace derivean::engine::gpu
