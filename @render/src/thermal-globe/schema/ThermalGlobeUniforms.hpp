#pragma once

#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "planet-temperature-map/schema/PlanetTemperatureMap.hpp"

#include <array>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) ThermalGlobeUniforms {
    glm::mat4 inverseViewProjection;
    glm::vec4 cameraPositionAndRadius;
    glm::vec4 temperatureEmissivityAndMapCenter;
    glm::vec4 mapScaleAndVisibility;
    SpaceSkyLayout spaceSky;
    glm::vec4 flatMarkerLocationAndHeading;
    glm::vec4 globeMarkerNormalAndDepth;
    glm::vec4 globeMarkerHeadingAndProjectionScale;
    glm::vec4 projectedGlobeAxis;
    glm::vec4 regionalMapOptions;
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> regionalDirections;
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> regionalColors;
    std::array<glm::uvec4, regionNeighborGroupsPerCell * ::derivean::simulation::postImpact::postImpactPlanetRegionCount> regionalNeighborGroups;
};
static_assert(sizeof(ThermalGlobeUniforms) == 272U +
    (32U + 16U * regionNeighborGroupsPerCell) * ::derivean::simulation::postImpact::postImpactPlanetRegionCount);

} // namespace derivean::render::world
