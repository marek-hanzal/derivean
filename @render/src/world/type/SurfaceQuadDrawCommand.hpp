#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// The leading four words are consumed directly by SDL_DrawGPUPrimitivesIndirect.
struct SurfaceQuadDrawCommand {
    SDL_GPUIndirectDrawCommand draw{0U, 1U, 0U, 0U};
    std::uint32_t requestedQuadCount = 0U;
    std::uint32_t droppedQuadCount = 0U;
};

static_assert(sizeof(SDL_GPUIndirectDrawCommand) == 16U);
static_assert(offsetof(SurfaceQuadDrawCommand, requestedQuadCount) == 16U);
static_assert(offsetof(SurfaceQuadDrawCommand, droppedQuadCount) == 20U);
static_assert(sizeof(SurfaceQuadDrawCommand) == 24U);

} // namespace derivean::render::world
