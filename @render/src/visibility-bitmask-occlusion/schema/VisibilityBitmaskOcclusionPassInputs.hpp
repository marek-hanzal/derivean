#pragma once

#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::visibilityBitmaskOcclusion {

// Non-owning frame inputs for recording Visibility Bitmask AO + 1-Bounce Micro-Bounce and its bilateral denoise pass.
struct VisibilityBitmaskOcclusionPassInputs {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    SDL_GPUBuffer* visibilityDepthBuffer = nullptr;
    SDL_GPUBuffer* resolvedSurfaceBuffer = nullptr;
    SDL_GPUTexture* hierarchicalDepthPyramidTexture = nullptr;
    std::uint32_t hierarchicalDepthPyramidMipCount = 0U;
    SDL_GPUTexture* previousSceneColorTexture = nullptr;
    const visibilityBuffer::VisibilityCameraFrameUniforms* cameraFrameUniforms = nullptr;
    glm::mat4 currentViewProjection{1.0f};
    glm::vec3 currentEyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 currentCameraLookUnit{0.0f, 0.0f, -1.0f};
    glm::vec3 currentCameraRightUnit{1.0f, 0.0f, 0.0f};
    world::SurfaceFrameIdentity frameIdentity{};
    bool enableMicroBounce = true;
    bool enableTemporalRotation = false;
    // Optional non-owning transient textures provided by the Render-Graph TransientGpuResourcePool.
    SDL_GPUTexture* externalRawOcclusionAndBounceTexture = nullptr;
    SDL_GPUTexture* externalFilteredOcclusionAndBounceTexture = nullptr;
};

// Committed previous-frame reprojection anchor tracked across frame submissions to safely sample previous linear HDR.
struct VisibilityBitmaskPreviousFrameHistory {
    SDL_GPUTexture* sceneColorTexture = nullptr;
    glm::mat4 viewProjection{1.0f};
    glm::vec3 eyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 cameraLookUnit{0.0f, 0.0f, -1.0f};
    glm::vec3 cameraRightUnit{1.0f, 0.0f, 0.0f};
    world::SurfaceFrameIdentity frameIdentity{};
    std::uint32_t viewportOriginX = 0U;
    std::uint32_t viewportOriginY = 0U;
    std::uint32_t viewportWidthPixels = 0U;
    std::uint32_t viewportHeightPixels = 0U;
    std::uint32_t backingWidthPixels = 0U;
    std::uint32_t backingHeightPixels = 0U;
    bool valid = false;
};

} // namespace derivean::render::visibilityBitmaskOcclusion
