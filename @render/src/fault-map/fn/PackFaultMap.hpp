#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

namespace derivean::render::world {

// Empty means an invalid survey. An intact planet still has one header per column.
[[nodiscard]] std::vector<glm::vec4> packFaultMap(const PlanetSurfaceMap& map);

} // namespace derivean::render::world
