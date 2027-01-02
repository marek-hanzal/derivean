#pragma once

#include "temporal-super-resolution/schema/TemporalResolutionMode.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::temporalSuperResolution {

// Computed per-frame execution plan linking internal-resolution 3D rendering to native-resolution TSR resolve.
struct TemporalSuperResolutionFramePlan {
    bool active = false;
    bool historyValid = false;
    TemporalResolutionMode mode = TemporalResolutionMode::Native;
    float activeRenderScale = 1.0f;
    float previousRenderScale = 1.0f;
    float sharpeningStrength = 0.35f;
    std::uint32_t backingWidthPixels = 0U;
    std::uint32_t backingHeightPixels = 0U;
    SDL_Rect displayViewport{0, 0, 0, 0};
    SDL_Rect internalViewport{0, 0, 0, 0};
    std::uint32_t previousInternalWidthPixels = 0U;
    std::uint32_t previousInternalHeightPixels = 0U;
    std::uint32_t jitterPhaseIndex = 0U;
    std::uint32_t jitterPhaseCount = 8U;
    std::uint32_t accumulatedFrameCount = 0U;
    glm::vec2 jitterPixels{0.0f, 0.0f};
    glm::vec2 jitterViewportCoordinates{0.0f, 0.0f};
    glm::vec2 jitterNormalizedDeviceCoordinates{0.0f, 0.0f};
    glm::mat4 unjitteredViewProjection{1.0f};
    glm::mat4 jitteredViewProjection{1.0f};
    glm::mat4 previousUnjitteredViewProjection{1.0f};
    glm::vec3 cameraDisplacementProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 unjitteredViewLookUnit{0.0f, 0.0f, -1.0f};
    glm::vec3 viewRightScaled{1.0f, 0.0f, 0.0f};
    glm::vec3 viewUpScaled{0.0f, 1.0f, 0.0f};
    glm::vec3 previousCameraLookUnit{0.0f, 0.0f, -1.0f};
    float nearPlaneMeters = 0.15f;
    float farPlaneMeters = 100000.0f;
    SDL_GPUTexture* internalSceneColorTarget = nullptr;
};

} // namespace derivean::render::temporalSuperResolution
