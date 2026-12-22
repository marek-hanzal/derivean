#pragma once

#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <array>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches ThermalGlobeUniforms.slang byte-for-byte.
struct alignas(16) ThermalGlobeUniforms {
    glm::mat4 inverseViewProjection{1.0f};
    glm::vec4 cameraPositionAndRadius{0.0f};
    glm::vec4 temperatureEmissivityAndMapCenter{0.0f};
    glm::vec4 mapScaleAndVisibility{0.0f};
    SpaceSkyLayout spaceSky{};
    glm::vec4 flatMarkerLocationAndHeading{0.0f};
    glm::vec4 globeMarkerNormalAndDepth{0.0f};
    glm::vec4 globeMarkerHeadingAndProjectionScale{0.0f};
    glm::vec4 projectedNorthAxis{0.0f};
    glm::vec4 projectedSouthAxis{0.0f};
    glm::vec4 regionalMapOptionsAndMetersPerOrbitalUnit{0.0f};
    glm::vec4 atmosphericShellParameters{0.0f};
    glm::uvec4 regionalGridCountsAndFlags{0U};
    std::array<glm::uvec4, 5U> rootHierarchyNodeIndices{};
    // x: linear HDR radiance output (>0), y: scalar Elevation diagnostic layer (>0), zw: reserved.
    glm::uvec4 outputModeAndPadding{0U};
    AtmosphericOpticalUniforms atmosphericOptics{};
};

static_assert(sizeof(ThermalGlobeUniforms) == 1168U);

} // namespace derivean::render::world
