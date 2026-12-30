#pragma once

#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::temporalAntialiasing {

// 208-byte std140 uniform block shared bit-for-bit with TemporalAntialiasingCommon.slang.
struct alignas(16) TemporalAntialiasingFrameUniforms {
    glm::mat4 previousUnjitteredViewProjectionInCurrentChart{1.0f};
    glm::vec4 viewLookAndNearPlaneMeters{0.0f, 0.0f, -1.0f, 0.06f};
    glm::vec4 viewRightScaledAndFarPlaneMeters{1.0f, 0.0f, 0.0f, 2097152.0f};
    glm::vec4 viewUpScaledAndReserved{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 viewportOriginAndInverseSize{0.0f, 0.0f, 1.0f, 1.0f};
    glm::vec4 subPixelJitterNormalizedDeviceAndInverseTargetSize{0.0f, 0.0f, 1.0f, 1.0f};
    glm::uvec4 targetAndViewportDimensions{0U, 0U, 0U, 0U};
    glm::uvec4 viewportAndHalfResolutionDimensions{0U, 0U, 0U, 0U};
    glm::uvec4 temporalFlagsAndCounters{1U, 0U, 0U, 0U};
    glm::vec4 resolveTuningParameters{1.25f, 0.80f, 0.08f, 0.24f};
};

static_assert(sizeof(TemporalAntialiasingFrameUniforms) == 208U);
static_assert(alignof(TemporalAntialiasingFrameUniforms) == 16U);

} // namespace derivean::render::temporalAntialiasing
