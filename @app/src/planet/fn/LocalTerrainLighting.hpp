#pragma once
#include "voxel-render/schema/VoxelLighting.hpp"
#include <expected>
#include <string>

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::application {
[[nodiscard]] std::expected<render::VoxelLighting, std::string> localTerrainLighting(
    const engine::planetRun::Snapshot& snapshot, world::Vector3Double siteMeters, bool daylight);
} // namespace derivean::application
