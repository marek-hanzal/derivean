#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"
#include "voxel-render/schema/VoxelLighting.hpp"
#include "voxel-view/schema/Projection.hpp"
#include <expected>
#include <string>

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::render {
struct VoxelTerrain;
}

namespace derivean::application {
[[nodiscard]] std::expected<render::VoxelLighting, std::string> withDirectShadow(
    const world::MatterView& matter, const engine::voxelView::Projection& projection, render::VoxelLighting lighting,
    const render::VoxelTerrain* appearance);
[[nodiscard]] std::expected<render::VoxelLighting, std::string> localTerrainLighting(
    const engine::planetRun::Snapshot& snapshot, const engine::voxelView::Projection& projection, bool daylight,
    const render::VoxelTerrain* appearance);
} // namespace derivean::application
