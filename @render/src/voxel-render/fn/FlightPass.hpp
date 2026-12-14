#pragma once
#include "camera/schema/FlightView.hpp"
#include "voxel-render/schema/FlightPassCamera.hpp"
#include <SDL3/SDL_rect.h>
#include <optional>

namespace derivean::render {
[[nodiscard]] std::optional<SDL_Rect> flightViewport(const engine::camera::FlightView& view, unsigned widthPixels,
                                                     unsigned heightPixels);
[[nodiscard]] std::optional<FlightPassCamera> flightPassCamera(const engine::camera::FlightView& view,
                                                               world::Vector3Double originMeters);
} // namespace derivean::render
