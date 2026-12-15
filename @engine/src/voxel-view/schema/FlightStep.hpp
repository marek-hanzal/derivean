#pragma once
#include "camera/schema/FlightState.hpp"
#include "voxel-collision/schema/CollisionStatus.hpp"

namespace derivean::engine::voxelView {
struct FlightStep {
    camera::FlightState flight;
    voxelCollision::CollisionStatus status;
};
} // namespace derivean::engine::voxelView
