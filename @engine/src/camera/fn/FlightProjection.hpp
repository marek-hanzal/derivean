#pragma once
#include "camera/schema/FlightState.hpp"
#include "camera/schema/FlightView.hpp"
#include "voxel-view/schema/Ray.hpp"
#include <expected>
#include <optional>
#include <string>

namespace derivean::engine::camera {
[[nodiscard]] std::expected<FlightView, std::string> projectFlight(
    const FlightState& state, const planetRun::Revision& revision, FlightViewport viewport,
    std::optional<world::Vector3Double> originMeters = std::nullopt);

// Resume the pose that was presented, including its heading at the pitch limits.
[[nodiscard]] FlightState flightState(const FlightView& view);

// Clip +Y up, reversed depth (1 near, 0 far). Points on or behind the eye plane have no image.
[[nodiscard]] std::optional<world::Vector3Double> clipPosition(const FlightView& view,
                                                               world::Vector3Double positionMeters);

// Top-left origin. Both rays start on the near plane and end on the far plane.
// Normalized coordinates are continuous. Integer coordinates are viewport-local drawable pixels.
[[nodiscard]] std::expected<voxelView::Ray, std::string> cameraRay(const FlightView& view, double horizontal,
                                                                   double vertical);
[[nodiscard]] std::expected<voxelView::Ray, std::string> pixelRay(const FlightView& view, std::uint32_t column,
                                                                  std::uint32_t row);
} // namespace derivean::engine::camera
