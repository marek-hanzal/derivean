#pragma once

#include "temporal-super-resolution/schema/TemporalSuperResolutionFramePlan.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <optional>

namespace derivean::render::world {

// Resolved backing depth extent, linear HDR target handle, and active internal scene viewport (after TSR/DRS
// planning) shared across Step 3 (GPU terrain/fluid build + Hi-Z validation) and Step 4 (visibility + shading).
struct PlanetSurfaceFrameTargetPlan {
    std::uint32_t depthTargetWidthPixels = 0U;
    std::uint32_t depthTargetHeightPixels = 0U;
    SDL_GPUTexture* hdrSceneTarget = nullptr;
    bool useLinearHdrPipeline = false;
    bool useTemporalSuperResolution = false;
    std::optional<SDL_Rect> activeSceneViewport{};
    temporalSuperResolution::TemporalSuperResolutionFramePlan temporalFramePlan{};
};

} // namespace derivean::render::world
