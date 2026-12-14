#pragma once
#include "flight-coverage/schema/FlightCoverageBudget.hpp"
#include "flight-coverage/schema/FlightCoveragePlan.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <expected>
#include <string>

namespace derivean::render {
// Refine only on top of a complete current base pass. An incomplete scan publishes no rectangles.
// Pass the preceding submitted plan to include departed footprints at the same camera pose.
[[nodiscard]] std::expected<FlightCoveragePlan, std::string> planFlightCoverage(
    const engine::camera::FlightView& view, const FlightTerrain& terrain, const FlightCoverageBudget& budget,
    const FlightCoveragePlan* previous = nullptr);
} // namespace derivean::render
