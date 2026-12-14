#pragma once

namespace derivean::engine::voxelCollision {
class CollisionSnapshot;
}

namespace derivean::render::device {
class GraphicsDevice;
}

#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::application::test::voxelTerrain {

void checkCurvedSphere(render::device::GraphicsDevice& graphics);
void checkRotation(render::device::GraphicsDevice& graphics);
void checkOverhangPassage(const world::MatterView& matter, const engine::voxelCollision::CollisionSnapshot& shapes,
                          double heightOffsetMeters, double imageGapMeters);

} // namespace derivean::application::test::voxelTerrain
