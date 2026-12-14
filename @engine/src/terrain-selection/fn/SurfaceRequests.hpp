#pragma once
#include "terrain-detail/schema/Selection.hpp"
#include "terrain-selection/schema/Visibility.hpp"
#include <span>

namespace derivean::engine::terrainDetail {
void requestSurfaceTiles(Selection& selection, const Visibility& view, std::span<const world::Vector3Double> polygon);
void prioritizeTiles(Selection& selection, world::Vector3Double eyeMeters);
} // namespace derivean::engine::terrainDetail
