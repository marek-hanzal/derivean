#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"
#include "voxel-render/schema/VoxelLighting.hpp"
#include "voxel-view/schema/Projection.hpp"
#include <expected>
#include <string>

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::application {
[[nodiscard]] std::expected<bool, std::string> directLightOccluded(const world::MatterView& matter,
                                                                   const engine::voxelView::Projection& projection,
                                                                   world::Vector3Double towardStar);
[[nodiscard]] std::expected<render::VoxelLighting, std::string> localTerrainLighting(
    const engine::planetRun::Snapshot& snapshot, const engine::voxelView::Projection& projection, bool daylight);
} // namespace derivean::application
