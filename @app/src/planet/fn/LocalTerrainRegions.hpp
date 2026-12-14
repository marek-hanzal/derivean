#pragma once
#include "voxel-stream/schema/RegionCoordinate.hpp"
#include "voxel-view/schema/Projection.hpp"
#include <expected>
#include <string>
#include <vector>

namespace derivean::application {
[[nodiscard]] std::expected<std::vector<engine::voxelStream::RegionCoordinate>, std::string>
localTerrainRegions(const engine::voxelView::Projection& projection);
} // namespace derivean::application
