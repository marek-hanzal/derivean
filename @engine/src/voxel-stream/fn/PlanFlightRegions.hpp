#pragma once
#include "voxel-stream/schema/RegionPlan.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::voxelStream {
// The visible set belongs to detail selection. Only its preparation order and speculative neighbours change.
[[nodiscard]] std::expected<RegionPlan, std::string> planFlightRegions(std::span<const RegionCoordinate> visible,
                                                                       world::Vector3Double eyeMeters,
                                                                       world::Vector3Double displacementMeters);
} // namespace derivean::engine::voxelStream
