#pragma once

#include "space-sky/schema/SpaceSkyLayout.hpp"

#include <array>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches ThermalGlobeUniforms in ThermalGlobeUniforms.slang.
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
    glm::vec4 regionalMapOptionsAndMetersPerOrbitalUnit;
    glm::uvec4 regionalGridCountsAndFlags;
    std::array<glm::uvec4, 5U> rootHierarchyNodeIndices;
};

static_assert(sizeof(ThermalGlobeUniforms) == 608U);

} // namespace derivean::render::world
