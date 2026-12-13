#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

namespace derivean::render::world {

// Empty means unavailable or invalid data. Even a quiet interval has a color for every cell.
[[nodiscard]] std::vector<glm::vec4> packMagmaMap(const PlanetSurfaceMap& map);

} // namespace derivean::render::world
