#pragma once
#include "planet/schema/LocalTerrainFrame.hpp"
#include "voxel-collision/fn/CollisionCoordinates.hpp"
#include "voxel-view/schema/Ray.hpp"
#include <algorithm>
#include <numbers>

namespace derivean::application {
// The native flight window surrounds the eye. Both its near plane and all loaded faces are inside the
// collision box. No segment within it exceeds the diagonal. Beyond coverage Jolt reports unavailable.
[[nodiscard]] inline engine::voxelView::Ray nativeSelectionRay(const LocalTerrainFrame& frame,
                                                               engine::voxelView::Ray ray) {
    using namespace engine::voxelCollision;
    constexpr double diagonalMeters = 2 * std::numbers::sqrt3 * MaximumShapeCoordinateMeters;
    static_assert(diagonalMeters + MaximumShapeCoordinateMeters < MaximumQueryCoordinateMeters);
    if (frame.flight) {
        ray.maximumDistanceMeters = std::min(ray.maximumDistanceMeters, diagonalMeters);
    }
    return ray;
}
} // namespace derivean::application
