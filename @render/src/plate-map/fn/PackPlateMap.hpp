#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

namespace derivean::render::world {

// Empty means invalid geometry or motion. Zero speed and absent regions are valid readings.
[[nodiscard]] std::vector<glm::vec4> packPlateMap(const PlanetSurfaceMap& map);

} // namespace derivean::render::world
