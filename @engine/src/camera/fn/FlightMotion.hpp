#pragma once
#include "camera/schema/FlightMotion.hpp"
#include "camera/schema/FlightState.hpp"
#include "voxel-view/schema/View.hpp"
#include <expected>
#include <optional>
#include <string>
#include <utility>

namespace derivean::engine::camera {
inline constexpr double minimumFlightSpeedMetersPerSecond = 0.015625;
inline constexpr double playerFlightSpeedMetersPerSecond = 12.0;
inline constexpr double maximumFlightSpeedMetersPerSecond = 1'048'576;

// Tangent vector and radial fraction in the frame after turning, before the speed cap.
[[nodiscard]] std::pair<world::Vector3Double, double> flightAxes(const FlightState& turned, const FlightMotion& motion);
// Metres per input unit after capping the combined axes. Reject an unsupported path before any collision.
[[nodiscard]] std::optional<double> flightMotionScaleMeters(double commandedMeters, double inputLength);
[[nodiscard]] bool validFlight(const FlightState& state);
// Shortest rotation between non-opposing unit verticals, restricted to the source tangent plane.
[[nodiscard]] world::Vector3Double rotateHorizontal(world::Vector3Double horizontal, world::Vector3Double from,
                                                    world::Vector3Double to);
// Forward and right of the displayed view, including the player's local horizon.
[[nodiscard]] std::pair<world::Vector3Double, world::Vector3Double> flightSight(const FlightState& state);
[[nodiscard]] world::Vector3Double flightForward(const FlightState& state);
[[nodiscard]] std::expected<FlightState, std::string> beginFlight(const voxelView::View& site,
                                                                  world::Vector3Double centerOfMassMeters);
[[nodiscard]] std::expected<FlightState, std::string> moveFlight(const FlightState& state,
                                                                 world::Vector3Double centerOfMassMeters,
                                                                 const FlightMotion& motion);
} // namespace derivean::engine::camera
