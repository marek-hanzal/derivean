#pragma once
#include "surface-height/schema/SurfaceRayReading.hpp"
#include "voxel-collision/schema/CollisionReading.hpp"
#include <expected>
#include <string>

namespace derivean::application {
// All distances are measured from the displayed near plane, even when Jolt tests a shorter segment.
struct LocalTerrainRayReading {
    std::expected<world::SurfaceRayReading, std::string> matter;
    engine::voxelCollision::CollisionReading collision;
    engine::voxelCollision::CollisionReading support;
    engine::voxelCollision::CollisionReading selection;
    double nativeMinimumDistanceMeters = 0;
    double nativeMaximumDistanceMeters = 0;
};
} // namespace derivean::application
