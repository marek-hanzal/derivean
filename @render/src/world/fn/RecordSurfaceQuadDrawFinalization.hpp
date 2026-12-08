#pragma once

#include "device/type/ComputePipelineSpecification.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::world {

inline constexpr device::ComputePipelineSpecification surfaceQuadEmissionPipelineSpecification{
    .resourcePath = "shader/simulation/SurfaceEmitVisibleQuads.comp",
    .readOnlyStorageBufferCount = 3U,
    .readWriteStorageBufferCount = 3U,
    .uniformBufferCount = 1U,
    .threadCountX = 8U,
    .threadCountY = 8U,
};

inline constexpr device::ComputePipelineSpecification surfaceQuadFinalizationPipelineSpecification{
    .resourcePath = "shader/simulation/SurfaceFinalizeQuadDraw.comp",
    .readWriteStorageBufferCount = 1U,
    .uniformBufferCount = 1U,
    .threadCountX = 1U,
};

bool recordSurfaceQuadDrawFinalization(
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUComputePipeline* pipeline,
    SDL_GPUBuffer* indirectDrawCommandBuffer,
    std::uint32_t maximumQuadCapacity
) noexcept;

} // namespace derivean::render::world
