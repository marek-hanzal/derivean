#pragma once

#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "surface-clipmap/schema/SurfaceClipmapUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::radianceCascades {

// Non-owning frame inputs required to evaluate 4-level Radiance Cascades global illumination.
struct RadianceCascadesPassInputs {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    SDL_GPUBuffer* visibilityDepthBuffer = nullptr;
    SDL_GPUBuffer* resolvedSurfaceBuffer = nullptr;
    SDL_GPUTexture* hierarchicalDepthPyramidTexture = nullptr;
    std::uint32_t hierarchicalDepthPyramidMipCount = 0U;
    SDL_GPUTexture* previousSceneColorTexture = nullptr;
    SDL_GPUTexture* surfaceClipmapHeightRadianceTexture = nullptr;
    SDL_GPUSampler* surfaceClipmapSampler = nullptr;
    const world::SurfaceClipmapUniforms* surfaceClipmapUniforms = nullptr;
    const visibilityBuffer::VisibilityCameraFrameUniforms* cameraFrameUniforms = nullptr;
    glm::mat4 currentViewProjection{1.0f};
    glm::vec3 currentEyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 currentCameraLookUnit{0.0f, 0.0f, -1.0f};
    glm::vec3 currentCameraRightUnit{1.0f, 0.0f, 0.0f};
    float planetRadiusMeters = 6371000.0f;
    float atmospherePressureScale = 0.0f;
    glm::vec4 localSunDirectionAndIrradiance{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 ambientMoltenSkinParameters{0.0f, 0.0f, 0.0f, 0.0f};
    world::SurfaceFrameIdentity frameIdentity{};
    bool enableSkyDomeEmission = false;
    bool treatSceneColorAsCurrentFrameDirect = false;
    float indirectGain = 1.0f;
    // Optional non-owning 4-mip RGBA16F scene radiance pyramid provided by the Render-Graph TransientGpuResourcePool.
    SDL_GPUTexture* externalSceneRadiancePyramidTexture = nullptr;
};

// Committed previous-frame camera and viewport geometry gating safe temporal HDR radiance reprojection.
struct RadianceCascadesPreviousFrameHistory {
    world::SurfaceFrameIdentity committedIdentity{};
    SDL_GPUTexture* previousRadianceTexture = nullptr;
    glm::mat4 previousViewProjectionMatrix{1.0f};
    glm::vec3 previousEyeMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 previousLookUnit{0.0f, 0.0f, -1.0f};
    glm::vec3 previousRightUnit{1.0f, 0.0f, 0.0f};
    glm::uvec4 previousViewportRectPixels{0U, 0U, 0U, 0U};
    glm::uvec2 previousBackingDimensionsPixels{0U, 0U};
    glm::vec4 previousSunDirectionAndIrradiance{0.0f, 1.0f, 0.0f, 0.0f};
    float previousAtmospherePressureScale = 0.0f;
    bool hasCommittedFrame = false;
};

} // namespace derivean::render::radianceCascades
