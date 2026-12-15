#pragma once

#include "sphere-bvh/schema/SphereBvh.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::world::sphereBvh {

// Builds a compact 4-ary Bounding-Sphere BVH bottom-up over Morton-ordered Voronoi surface columns.
[[nodiscard]] SphereBvh buildSphereBvh(const voronoiSphere::VoronoiSphereGrid& grid,
                                       std::span<const double> surfaceRadiusMeters);

} // namespace derivean::world::sphereBvh
