#pragma once
#include "flight-coverage/schema/FlightCoverageBudget.hpp"
#include "flight-coverage/schema/FlightCoveragePlan.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <expected>
#include <string>

namespace derivean::render {
// Resolve the complete S01 exterior before native composition. The native
// depth winner must be the final writer at every occupied pixel.
// Pass the last published plan to include departed footprints under the same projection.
[[nodiscard]] std::expected<FlightCoveragePlan, std::string> planFlightCoverage(
    const engine::camera::FlightView& view, const FlightTerrain& terrain, const FlightCoverageBudget& budget,
    const FlightCoveragePlan* previous = nullptr);
} // namespace derivean::render
