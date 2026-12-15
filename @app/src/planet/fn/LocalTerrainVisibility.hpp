#pragma once
#include "surface-height/schema/SurfaceCrossing.hpp"
#include "voxel-collision/schema/CollisionContact.hpp"
#include "voxel-view/schema/Ray.hpp"
#include <span>

namespace derivean::application {
struct LocalTerrainFrame;

[[nodiscard]] bool matchesFlightLayer(const LocalTerrainFrame& frame, const engine::voxelView::Ray& ray,
                                      const engine::voxelCollision::CollisionContact& contact,
                                      std::span<const world::SurfaceCrossing> crossings);
[[nodiscard]] bool opposesFlightEntry(const engine::voxelView::Ray& ray,
                                      const engine::voxelCollision::CollisionContact& contact,
                                      const world::SurfaceCrossing& first);
[[nodiscard]] bool blocksFlightDepth(const LocalTerrainFrame& frame, const engine::voxelView::Ray& ray, double distance,
                                     const engine::voxelCollision::CollisionContact& other,
                                     const world::SurfaceCrossing& first);
[[nodiscard]] bool coveredByFlightPage(const LocalTerrainFrame& frame, const engine::voxelView::Ray& ray,
                                       double distanceMeters, std::span<const world::SurfaceCrossing> crossings);
} // namespace derivean::application
