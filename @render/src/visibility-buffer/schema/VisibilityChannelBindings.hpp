#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::visibilityBuffer {

// Non-owning GPU arena buffer bindings for every hardware-rasterized opaque channel active in the current frame.
// Compute visibility resolve dispatches only channels whose bit is set in activeChannelMask.
struct VisibilityChannelBindings {
    std::uint32_t activeChannelMask = 0U;
    SDL_GPUBuffer* cdlodVertexBuffer = nullptr;
    SDL_GPUBuffer* cdlodIndexBuffer = nullptr;
    SDL_GPUBuffer* volumetricVertexBuffer = nullptr;
    SDL_GPUBuffer* volumetricIndexBuffer = nullptr;
    SDL_GPUBuffer* archetypeInstanceRecordBuffer = nullptr;
    SDL_GPUBuffer* archetypeInstanceVertexBuffer = nullptr;
    SDL_GPUBuffer* archetypeInstanceIndexBuffer = nullptr;
    SDL_GPUBuffer* opaqueFluidVertexBuffer = nullptr;
    SDL_GPUBuffer* opaqueFluidIndexBuffer = nullptr;
    SDL_GPUBuffer* dynamicVoxelRecordBuffer = nullptr;
    SDL_GPUBuffer* dynamicVoxelVertexBuffer = nullptr;
    SDL_GPUBuffer* dynamicVoxelIndexBuffer = nullptr;
};

} // namespace derivean::render::visibilityBuffer
