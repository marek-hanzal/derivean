#pragma once
#include "camera/schema/FlightMotion.hpp"
#include "camera/schema/FlightState.hpp"
#include "voxel-view/schema/View.hpp"
#include <expected>
#include <string>

namespace derivean::engine::camera {
// At 2^30 m a binary64 spacing is 2^-22 m, below 1/256 pixel one voxel away at 2160 rows.
inline constexpr double maximumFlightCoordinateMeters = 0x1p30;
inline constexpr double minimumFlightSpeedMetersPerSecond = 0.015625;
inline constexpr double maximumFlightSpeedMetersPerSecond = 1'048'576;

[[nodiscard]] bool validFlight(const FlightState& state);
[[nodiscard]] world::Vector3Double flightForward(const FlightState& state);
[[nodiscard]] std::expected<FlightState, std::string> beginFlight(const voxelView::View& site,
                                                                  world::Vector3Double centerOfMassMeters);
[[nodiscard]] std::expected<FlightState, std::string> moveFlight(const FlightState& state,
                                                                 world::Vector3Double centerOfMassMeters,
                                                                 const FlightMotion& motion);
} // namespace derivean::engine::camera
