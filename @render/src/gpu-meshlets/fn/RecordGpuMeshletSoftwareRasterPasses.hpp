#pragma once

#include "device/fn/GpuCommandCounters.hpp"
#include "gpu-meshlets/schema/GpuMeshletSoftwareRasterUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::render::gpuMeshlets {

struct GpuMeshletSoftwareRasterDispatchInputs {
    SDL_GPUComputePipeline* clearSoftwareVisibilityPipeline = nullptr;
    SDL_GPUComputePipeline* softwareRasterizePipeline = nullptr;
    SDL_GPUBuffer* softwareVisibilityBuffer = nullptr;
    SDL_GPUBuffer* softwareVisibleMeshletIndicesBuffer = nullptr;
    SDL_GPUBuffer* meshletVerticesBuffer = nullptr;
    SDL_GPUBuffer* meshletQuantizationBoundsBuffer = nullptr;
    SDL_GPUBuffer* indirectDispatchBuffer = nullptr;
    std::uint32_t softwareListBaseOffset = 0U;
    std::uint32_t softwareCountWordOffset = 0U;
    std::uint32_t softwareDispatchByteOffset = 0U;
    std::uint32_t clearDispatchByteOffset = 0U;
    std::uint32_t maximumMeshletCount = 0U;
    bool recordClearPass = true;
};

[[nodiscard]] inline std::uint32_t computeClearSoftwareVisibilityRowGroupsX(
    std::uint32_t viewportWidthPixels) noexcept {
    return std::max(1U, (std::max(viewportWidthPixels, 1U) + 1023U) / 1024U);
}

[[nodiscard]] inline std::uint32_t computeClearSoftwareVisibilityGroupCountX(
    std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels) noexcept {
    return std::max(1U,
                    std::max(viewportHeightPixels, 1U) * computeClearSoftwareVisibilityRowGroupsX(viewportWidthPixels));
}

// Shared Nanite-style indirect Software Visibility Buffer clear + 64-bit atomicMax compute rasterizer dispatch
// reused identically by AdaptiveTerrainRenderer and GpuTerrainMeshletRenderer (0 workgroups when swCount == 0).
[[nodiscard]] inline bool recordGpuMeshletSoftwareRasterPasses(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const GpuMeshletSoftwareRasterDispatchInputs& dispatchInputs) noexcept {
    if (commandBuffer == nullptr || dispatchInputs.clearSoftwareVisibilityPipeline == nullptr ||
        dispatchInputs.softwareRasterizePipeline == nullptr || dispatchInputs.softwareVisibilityBuffer == nullptr ||
        dispatchInputs.softwareVisibleMeshletIndicesBuffer == nullptr ||
        dispatchInputs.meshletVerticesBuffer == nullptr || dispatchInputs.meshletQuantizationBoundsBuffer == nullptr ||
        dispatchInputs.indirectDispatchBuffer == nullptr) {
        return false;
    }

    const std::uint32_t viewportWidthPixels = cameraFrameUniforms.viewportExtentAndReserved.x > 0U
                                                  ? cameraFrameUniforms.viewportExtentAndReserved.x
                                                  : cameraFrameUniforms.targetAndViewportDimensions.x;
    const std::uint32_t viewportHeightPixels = cameraFrameUniforms.viewportExtentAndReserved.y > 0U
                                                   ? cameraFrameUniforms.viewportExtentAndReserved.y
                                                   : cameraFrameUniforms.targetAndViewportDimensions.y;
    const std::uint32_t clearRowGroupCountX = computeClearSoftwareVisibilityRowGroupsX(viewportWidthPixels);

    GpuMeshletSoftwareRasterUniforms rasterUniforms{
        .dispatchAndPassOptions =
            {
                dispatchInputs.softwareListBaseOffset,
                dispatchInputs.softwareCountWordOffset,
                dispatchInputs.maximumMeshletCount,
                0U,
            },
        .clearGridAndReserved =
            {
                clearRowGroupCountX,
                viewportHeightPixels,
                0U,
                0U,
            },
    };

    const SDL_GPUStorageBufferReadWriteBinding softwareBufferWriteBinding{
        .buffer = dispatchInputs.softwareVisibilityBuffer,
        .cycle = false,
    };

    if (dispatchInputs.recordClearPass) {
        SDL_GPUComputePass* clearPass =
            SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &softwareBufferWriteBinding, 1U);
        if (clearPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(clearPass, dispatchInputs.clearSoftwareVisibilityPipeline);
        SDL_BindGPUComputeStorageBuffers(clearPass, 0U, &dispatchInputs.indirectDispatchBuffer, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &rasterUniforms, sizeof(rasterUniforms));
        device::dispatchGpuComputeIndirect(clearPass, dispatchInputs.indirectDispatchBuffer,
                                           dispatchInputs.clearDispatchByteOffset);
        SDL_EndGPUComputePass(clearPass);
    }

    const std::array<SDL_GPUBuffer*, 4U> readOnlyBuffers{{
        dispatchInputs.softwareVisibleMeshletIndicesBuffer,
        dispatchInputs.meshletVerticesBuffer,
        dispatchInputs.meshletQuantizationBoundsBuffer,
        dispatchInputs.indirectDispatchBuffer,
    }};

#if defined(_WIN32)
    // DXIL Shader Model 6.2 lacks native 64-bit buffer atomics: run deterministic 2-phase 32-bit atomicMax
    // (phase 0 commits winning depthBits, phase 1 commits winning packedVisibilityPayload at matching depthBits).
    constexpr std::uint32_t rasterPhaseCount = 2U;
#else
    // macOS Metal (atomic_max_explicit on device atomic_ulong*) & Vulkan SPIR-V 1.4 run single-pass 64-bit atomicMax.
    constexpr std::uint32_t rasterPhaseCount = 1U;
#endif
    for (std::uint32_t passPhase = 0U; passPhase < rasterPhaseCount; ++passPhase) {
        rasterUniforms.dispatchAndPassOptions.w = passPhase;
        SDL_GPUComputePass* rasterPass =
            SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &softwareBufferWriteBinding, 1U);
        if (rasterPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(rasterPass, dispatchInputs.softwareRasterizePipeline);
        SDL_BindGPUComputeStorageBuffers(rasterPass, 0U, readOnlyBuffers.data(),
                                         static_cast<std::uint32_t>(readOnlyBuffers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &rasterUniforms, sizeof(rasterUniforms));
        device::dispatchGpuComputeIndirect(rasterPass, dispatchInputs.indirectDispatchBuffer,
                                           dispatchInputs.softwareDispatchByteOffset);
        SDL_EndGPUComputePass(rasterPass);
    }
    return true;
}

} // namespace derivean::render::gpuMeshlets
