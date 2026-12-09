#pragma once

#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"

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
    glm::vec4 surfaceLocationArrow;
    glm::vec4 regionalMapOptions;
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> regionalDirections;
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> regionalColors;
};
static_assert(sizeof(ThermalGlobeUniforms) == 224U + 32U * ::derivean::simulation::postImpact::postImpactPlanetRegionCount);

} // namespace derivean::render::world
