#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

namespace derivean::render::world {

[[nodiscard]] double maximumBasalOffsetMeters(const ::derivean::world::MaterialInventory& inventory) noexcept;

[[nodiscard]] std::vector<glm::vec4> packReliefMap(const PlanetSurfaceMap& map);

} // namespace derivean::render::world
