#pragma once

#include "device/schema/GpuCommandCounters.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::device {

void resetCurrentThreadGpuCommandCounters() noexcept;
[[nodiscard]] GpuCommandCounters readCurrentThreadGpuCommandCounters() noexcept;
void recordGpuDrawCall(std::uint32_t drawCount = 1U) noexcept;
void recordGpuIndirectDrawCall(std::uint32_t drawCount = 1U) noexcept;
void recordGpuIndirectComputeDispatch(std::uint32_t dispatchCount = 1U) noexcept;

inline void drawGpuPrimitives(SDL_GPURenderPass* renderPass, std::uint32_t vertexCount, std::uint32_t instanceCount,
                              std::uint32_t firstVertex, std::uint32_t firstInstance) noexcept {
    recordGpuDrawCall(1U);
    SDL_DrawGPUPrimitives(renderPass, vertexCount, instanceCount, firstVertex, firstInstance);
}

inline void drawGpuIndexedPrimitives(SDL_GPURenderPass* renderPass, std::uint32_t indexCount,
                                     std::uint32_t instanceCount, std::uint32_t firstIndex, std::int32_t vertexOffset,
                                     std::uint32_t firstInstance) noexcept {
    recordGpuDrawCall(1U);
    SDL_DrawGPUIndexedPrimitives(renderPass, indexCount, instanceCount, firstIndex, vertexOffset, firstInstance);
}

inline void drawGpuPrimitivesIndirect(SDL_GPURenderPass* renderPass, SDL_GPUBuffer* buffer, std::uint32_t offsetBytes,
                                      std::uint32_t drawCount) noexcept {
    recordGpuIndirectDrawCall(drawCount);
    SDL_DrawGPUPrimitivesIndirect(renderPass, buffer, offsetBytes, drawCount);
}

inline void drawGpuIndexedPrimitivesIndirect(SDL_GPURenderPass* renderPass, SDL_GPUBuffer* buffer,
                                             std::uint32_t offsetBytes, std::uint32_t drawCount) noexcept {
    recordGpuIndirectDrawCall(drawCount);
    SDL_DrawGPUIndexedPrimitivesIndirect(renderPass, buffer, offsetBytes, drawCount);
}

inline void dispatchGpuComputeIndirect(SDL_GPUComputePass* computePass, SDL_GPUBuffer* buffer,
                                       std::uint32_t offsetBytes) noexcept {
    recordGpuIndirectComputeDispatch(1U);
    SDL_DispatchGPUComputeIndirect(computePass, buffer, offsetBytes);
}

} // namespace derivean::render::device
