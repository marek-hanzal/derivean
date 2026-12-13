#pragma once

#include "lava-map/schema/LavaMap.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <optional>

namespace derivean::render::world {

[[nodiscard]] std::optional<LavaMap> readLavaMap(const PlanetSurfaceMap& map);
[[nodiscard]] std::vector<glm::vec4> packLavaMap(const PlanetSurfaceMap& map);

} // namespace derivean::render::world
