#pragma once

#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"

#include <array>
#include <glm/vec4.hpp>

namespace derivean::render::world {

inline constexpr std::size_t regionNeighborGroupsPerCell = 2U;

struct PlanetTemperatureMap {
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> directions;
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> temperatureColors;
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> emissionColors;
    double minimumKelvin;
    double maximumKelvin;
    std::array<glm::uvec4, regionNeighborGroupsPerCell * ::derivean::simulation::postImpact::postImpactPlanetRegionCount> neighborGroups{};
};

} // namespace derivean::render::world
