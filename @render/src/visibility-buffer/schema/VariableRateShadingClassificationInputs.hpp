#pragma once

#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::visibilityBuffer {

// Explicit per-frame inputs driving Motion- & Fog-Guided Variable Rate Shading (VRS) tile classification.
struct VariableRateShadingClassificationInputs {
    bool enableVariableRateShading = false;
    bool hasValidPreviousCamera = false;
    bool captureTelemetryCounters = false;
    glm::mat4 previousUnjitteredViewProjection{1.0f};
    glm::vec3 cameraDisplacementProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec2 currentJitterViewportCoordinates{0.0f, 0.0f};
    SDL_GPUTexture* aerialPerspectiveOpticalDepthTexture = nullptr;
    SDL_GPUTexture* contactShadowBentNormalTexture = nullptr;
    world::AtmosphereLookupSamplingUniforms atmosphereLookupUniforms{};
    float foveaNormalizedRadius = variableRateShadingDefaultFoveaNormalizedRadius;
    float motionThresholdPixels = variableRateShadingDefaultMotionThresholdPixels;
    float fogTransmittanceThreshold = variableRateShadingDefaultFogTransmittanceThreshold;
};

} // namespace derivean::render::visibilityBuffer
