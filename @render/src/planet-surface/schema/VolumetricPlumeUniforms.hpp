#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches VolumetricPlumeFrameUniforms in @render/shader/planet-surface/VolumetricPlumeCommon.slang.
struct alignas(16) VolumetricPlumeFrameUniforms {
    glm::mat4 viewProjection{1.0f};
    glm::vec4 cameraLookAndReserved{0.0f, 0.0f, -1.0f, 0.0f};
    glm::vec4 localSunDirectionAndIrradiance{0.0f, 1.0f, 0.0f, 1.0f};
    glm::vec4 projectionNearFarExposureDaylight{0.06f, 262'144.0f, 0.94f, 1.0f};
    glm::vec4 depthViewportOriginAndInverseSize{0.0f, 0.0f, 1.0f / 1440.0f, 1.0f / 900.0f};
    glm::vec4 atmosphereLunarAndHdrOutput{0.0f, 0.0f, 1.0f, 0.0f};
};

static_assert(sizeof(VolumetricPlumeFrameUniforms) == 144U);

} // namespace derivean::render::world
