#pragma once
#include "planet-view/schema/Ray.hpp"
#include <optional>

namespace derivean::engine::planetView {
struct Selection {
    world::Vector3Double positionMeters;
    // Keep the ray for rechecking which side owns a rounded surface position. Never retain a point index.
    std::optional<Ray> surfaceRay{};
    world::Vector3Double centerDirection{0, 0, 1};
};
} // namespace derivean::engine::planetView
