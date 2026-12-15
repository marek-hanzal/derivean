#pragma once

#include "sphere-bvh/schema/ColumnRayHit.hpp"
#include "sphere-bvh/schema/SphereBvh.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace derivean::world::sphereBvh {

// Intersects a ray against the 4-ary Bounding-Sphere BVH over Voronoi columns, returning the nearest
// hit on any column's spherical surface cap.
[[nodiscard]] std::optional<ColumnRayHit> traceSurfaceRay(const SphereBvh& bvh,
                                                          const voronoiSphere::VoronoiSphereGrid& grid,
                                                          std::span<const double> surfaceRadiusMeters,
                                                          std::uint32_t radialLayerCount,
                                                          const core::Vector3Double& originMeters,
                                                          const core::Vector3Double& unitDirection) noexcept;

// Returns all column indices whose surface bounding spheres intersect the query sphere.
[[nodiscard]] std::vector<std::uint32_t> queryColumnsInSphere(const SphereBvh& bvh,
                                                              const core::Vector3Double& centerMeters,
                                                              double radiusMeters);

} // namespace derivean::world::sphereBvh
