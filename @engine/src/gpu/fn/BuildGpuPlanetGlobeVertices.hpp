#pragma once

#include "gpu/type/GpuPlanetGlobeVertex.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include <vector>

namespace derivean::engine::gpu {

// The first three vertices per grid triangle are shared by both projections.
// The trailing triangles close the two flat map edges at the poles.
std::vector<GpuPlanetGlobeVertex> buildGpuPlanetGlobeVertices(
    const simulation::sphere::VoronoiSphereGrid& planetGrid
);

} // namespace derivean::engine::gpu
