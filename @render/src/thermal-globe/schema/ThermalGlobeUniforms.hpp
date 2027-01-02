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
    // x: linear HDR radiance output (>0), y: scalar Elevation diagnostic layer (>0),
    // z: globe tile atlas ready (>0), w: topographic contours enabled (>0).
    glm::uvec4 outputModeAndPadding{0U};
    AtmosphericOpticalUniforms atmosphericOptics{};
    // Orthonormal camera basis + exact double-computed orbital altitude for cancellation-free deep-zoom rays.
    glm::vec4 cameraRightAndAspect{1.0f, 0.0f, 0.0f, 1.0f};
    glm::vec4 cameraUpAndTangentHalfFieldOfView{0.0f, 1.0f, 0.0f, 0.286745f};
    glm::vec4 cameraForwardAndAltitudeUnits{0.0f, 0.0f, -1.0f, 1.0f};
    // x: seaLevelReferenceMeters, y: elevationNegativeBoundMeters, z: elevationPositiveBoundMeters, w: reserved.
    glm::vec4 tileAtlasDatumAndElevationBounds{0.0f, -10000.0f, 10000.0f, 0.0f};
    // x: active DisplayOutputMode (0 = StandardDynamicRange, 1 = AppleExtendedDynamicRange, 2 = Hdr10PqRec2020),
    // y: paperWhiteLuminanceNits ([80, 500]), z: reserved, w: reserved.
    glm::vec4 displayOutputModeAndPaperWhiteNits{0.0f, 200.0f, 0.0f, 0.0f};
};

static_assert(sizeof(ThermalGlobeUniforms) == 1248U);

} // namespace derivean::render::world
