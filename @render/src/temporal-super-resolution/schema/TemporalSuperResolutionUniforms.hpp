#pragma once

#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::temporalSuperResolution {

// Matches Slang TemporalMotionVectorUniforms (224 bytes, std140).
struct alignas(16) TemporalMotionVectorUniforms {
    glm::mat4 previousUnjitteredViewProjection{1.0f};
    glm::vec4 cameraDisplacementProjectedMetersAndHistoryFlag{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 unjitteredViewLookAndNearPlaneMeters{0.0f, 0.0f, -1.0f, 0.15f};
    glm::vec4 viewRightScaledAndFarPlaneMeters{1.0f, 0.0f, 0.0f, 100000.0f};
    glm::vec4 viewUpScaledAndReserved{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 previousCameraLookUnitAndReserved{0.0f, 0.0f, -1.0f, 0.0f};
    glm::vec4 jitterNormalizedDeviceAndViewportCoordinates{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 inverseInternalAndBackingSizes{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 previousInternalOriginAndExtentCoordinates{0.0f, 0.0f, 1.0f, 1.0f};
    glm::uvec4 internalViewportOriginAndExtent{0U, 0U, 1U, 1U};
    glm::uvec4 backingDimensionsAndPreviousInternalExtent{1U, 1U, 1U, 1U};
};

// Matches Slang TemporalResolveUniforms (96 bytes, std140).
struct alignas(16) TemporalResolveUniforms {
    glm::uvec4 displayViewportOriginAndExtent{0U, 0U, 1U, 1U};
    glm::uvec4 internalViewportOriginAndExtent{0U, 0U, 1U, 1U};
    glm::uvec4 backingDimensionsAndFlags{1U, 1U, 0U, 0U};
    glm::vec4 jitterPixelsAndRenderScale{0.0f, 0.0f, 1.0f, 1.0f};
    glm::vec4 inverseDisplayAndBackingSizes{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 displayBoundsCenterCoordinates{0.0f, 0.0f, 1.0f, 1.0f};
};

// Matches Slang TemporalSharpeningUniforms (48 bytes, std140).
struct alignas(16) TemporalSharpeningUniforms {
    glm::uvec4 displayViewportOriginAndExtent{0U, 0U, 1U, 1U};
    glm::uvec4 backingDimensionsAndFlags{1U, 1U, 1U, 0U};
    glm::vec4 sharpeningParameters{0.35f, 64000.0f, 0.0f, 0.0f};
};

static_assert(sizeof(TemporalMotionVectorUniforms) == 224U);
static_assert(sizeof(TemporalResolveUniforms) == 96U);
static_assert(sizeof(TemporalSharpeningUniforms) == 48U);

} // namespace derivean::render::temporalSuperResolution
