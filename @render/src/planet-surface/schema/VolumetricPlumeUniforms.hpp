#pragma once

#include "eclipse-light/schema/EclipseGeometry.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches VolumetricPlumeFrameUniforms in @render/shader/planet-surface/VolumetricPlumeCommon.slang (352 bytes).
struct alignas(16) VolumetricPlumeFrameUniforms {
    glm::mat4 viewProjection{1.0f};
    glm::vec4 cameraLookAndReserved{0.0f, 0.0f, -1.0f, 0.0f};
    glm::vec4 localSunDirectionAndIrradiance{0.0f, 1.0f, 0.0f, 1.0f};
    glm::vec4 projectionNearFarExposureDaylight{0.06f, 262'144.0f, 0.94f, 1.0f};
    glm::vec4 depthViewportOriginAndInverseSize{0.0f, 0.0f, 1.0f / 1440.0f, 1.0f / 900.0f};
    glm::vec4 atmosphereLunarAndHdrOutput{0.0f, 0.0f, 1.0f, 0.0f};
    // xyz: observer position relative to planet center in chart axes (m), w: solar angular radius (rad).
    glm::vec4 localObserverAndSolarRadiusRadians{0.0f, 6'371'000.0f, 0.0f, 0.00465f};
    // x: planetRadiusMeters, y: atmosphericScaleHeightMeters, z: lunar eclipse possible (>0.5), w: reserved.
    glm::vec4 planetRadiusScaleHeightAndEclipseFlag{6'371'000.0f, 8400.0f, 0.0f, 0.0f};
    EclipseGeometry localEclipseGeometry{};
    AtmosphericOpticalUniforms atmosphericOptics{};
};

static_assert(sizeof(VolumetricPlumeFrameUniforms) == 352U);

} // namespace derivean::render::world
