#pragma once

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::render::adaptiveTerrain {

// Previous-frame Reversed-Z Hi-Z occlusion culling inputs (Uludag 2014; Karis, Stubbe & Wihlidal 2021; docs/credits.md)
// consumed by SubdivideAdaptiveTerrainQuadtree.comp.slang with motion-scaled guard bands and camera-cut fallback.
struct AdaptiveTerrainHiZCullingInputs {
    SDL_GPUTexture* previousHiZPyramidTexture = nullptr;
    glm::mat4 previousViewProjection{1.0f};
    glm::vec3 previousEyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 previousCameraLookUnit{0.0f, 0.0f, -1.0f};
    std::optional<SDL_Rect> previousViewport{};
    std::uint32_t hiZWidthPixels = 0U;
    std::uint32_t hiZHeightPixels = 0U;
    std::uint32_t hiZMipCount = 0U;
    float nearPlaneMeters = 0.1f;
    float guardBandPixels = 6.0f;
    float verticalMotionMarginMeters = 0.0f;
    bool enabled = false;
};

} // namespace derivean::render::adaptiveTerrain
