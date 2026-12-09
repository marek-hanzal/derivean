#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"

#include "planet-surface-map/schema/RegionalLidLoad.hpp"

#include <array>
#include <optional>
#include <glm/vec4.hpp>

namespace derivean::render::world {

inline constexpr std::size_t regionNeighborGroupsPerCell = 2U;

struct PlanetSurfaceMap {
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> directions;
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> emissionColors;
    PlanetSurfaceMapLayer temperature;
    PlanetSurfaceMapLayer elevation;
    PlanetSurfaceMapLayer lidLoad;
    std::array<std::optional<RegionalLidLoad>, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> strongestLidLoads;
    std::array<glm::uvec4, regionNeighborGroupsPerCell * ::derivean::simulation::postImpact::postImpactPlanetRegionCount> neighborGroups{};
};

} // namespace derivean::render::world
