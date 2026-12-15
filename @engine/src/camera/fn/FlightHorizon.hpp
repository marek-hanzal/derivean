#pragma once
#include "camera/schema/FlightState.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <string>

namespace derivean::engine::camera {
// Use the original sight line from the cleared eye to the selected physical surface.
[[nodiscard]] std::expected<std::optional<FlightHorizon>, std::string> entryHorizon(const world::MatterView& matter,
                                                                                    world::Vector3Double centerMeters,
                                                                                    world::Vector3Double siteMeters,
                                                                                    const FlightState& targeted);
} // namespace derivean::engine::camera
