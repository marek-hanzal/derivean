#pragma once
#include "matter-range/schema/RangeReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <string>

namespace derivean::world {
// Bounds all incident material traces on the closed query box. Zero-width axes are allowed.
[[nodiscard]] std::expected<RangeReading, std::string> readRange(const MatterView& view, SpaceBox box,
                                                                 RangeRequest request = {});
} // namespace derivean::world
