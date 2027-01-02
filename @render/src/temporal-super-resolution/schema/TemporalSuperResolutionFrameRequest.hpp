#pragma once

#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "temporal-super-resolution/schema/TemporalSuperResolutionSettings.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::render::temporalSuperResolution {

// Camera, viewport, and world continuity parameters supplied each frame to TemporalSuperResolutionPass::prepareFrame.
struct TemporalSuperResolutionFrameRequest {
    std::uint32_t backingWidthPixels = 0U;
    std::uint32_t backingHeightPixels = 0U;
    SDL_GPUTextureFormat internalSceneColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    std::optional<SDL_Rect> displayViewport{};
    glm::mat4 unjitteredViewProjection{1.0f};
    glm::vec3 eyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 cameraLookUnit{0.0f, 0.0f, -1.0f};
    glm::vec3 cameraRightUnit{1.0f, 0.0f, 0.0f};
    glm::vec3 cameraUpUnit{0.0f, 1.0f, 0.0f};
    glm::vec3 sunDirectionWorldUnit{0.0f, 1.0f, 0.0f};
    float verticalFieldOfViewRadians = 1.0f;
    float aspectRatio = 1.6f;
    float nearPlaneMeters = 0.15f;
    float farPlaneMeters = 100000.0f;
    world::SurfaceFrameIdentity surfaceFrameIdentity{};
    world::SurfaceFlashlightMode flashlightMode = world::SurfaceFlashlightMode::Off;
    bool clayGeometryMode = false;
    TemporalSuperResolutionSettings settings{};
    double observedGpuFrameMilliseconds = -1.0;
};

} // namespace derivean::render::temporalSuperResolution
