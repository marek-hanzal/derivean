#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <span>

namespace derivean::render::world {

// Shared arrow plane for Plates and Relief. Entries retain the surface tangent and relative speed.
[[nodiscard]] bool packPlateMotion(const simulation::planet::PlateSurvey& survey, std::span<glm::vec4> arrows);

// Empty means invalid geometry or motion. Zero speed and absent regions are valid readings.
[[nodiscard]] std::vector<glm::vec4> packPlateMap(const PlanetSurfaceMap& map);

} // namespace derivean::render::world
