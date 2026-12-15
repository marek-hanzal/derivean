#pragma once
#include "terrain-detail/schema/Coverage.hpp"
#include "terrain-detail/schema/Selection.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::camera {
struct FlightView;
}

namespace derivean::engine::terrainDetail {
[[nodiscard]] std::expected<Selection, std::string> selectDetail(
    const Coverage& coverage, const camera::FlightView& view,
    std::span<const voxelStream::RegionCoordinate> previousNativeRegions = {});
} // namespace derivean::engine::terrainDetail
