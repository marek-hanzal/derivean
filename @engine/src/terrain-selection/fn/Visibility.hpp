#pragma once
#include "camera/schema/FlightView.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "terrain-selection/schema/Visibility.hpp"
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::terrainDetail {
[[nodiscard]] std::expected<Visibility, std::string> visibility(const camera::FlightView& view);
[[nodiscard]] bool outside(VisibilityPlane plane, world::SpaceBox relative);
[[nodiscard]] bool visible(const Visibility& view, world::SpaceBox bounds);
[[nodiscard]] std::vector<world::Vector3Double> clipForSelection(std::vector<world::Vector3Double> polygon,
                                                                 std::span<const VisibilityPlane> planes);
} // namespace derivean::engine::terrainDetail
