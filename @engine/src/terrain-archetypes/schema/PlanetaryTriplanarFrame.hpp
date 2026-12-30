#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>

namespace derivean::engine::terrainArchetypes::detail {

// Sphere-safe cube-face triplanar projection coordinates, blend gates, and axis indices in planet-fixed meters.
struct PlanetaryTriplanarFrame {
    double planetRadiusMeters = 0.0;
    core::Vector3Double sphereSurfaceMeters{};
    std::array<double, 3U> faceGates{};
    std::array<std::array<double, 2U>, 3U> faceCoordinates{};
    std::array<std::array<std::size_t, 2U>, 3U> faceAxisIndices{{{1U, 2U}, {2U, 0U}, {0U, 1U}}};
};

} // namespace derivean::engine::terrainArchetypes::detail
