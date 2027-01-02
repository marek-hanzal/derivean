#pragma once

#include "adaptive-terrain/constant/AdaptiveTerrainConstants.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainPipelineSet.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainRasterClassifyUniforms.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainResources.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/RecordGpuMeshletSoftwareRasterPasses.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::render::adaptiveTerrain {

// Classifies active adaptive terrain leaves into the Hardware Rasterizer indirect draw queue vs the Software
// Rasterizer indirect compute queue using the exact jittered camera & viewport.
[[nodiscard]] inline bool recordAdaptiveTerrainClassifyRasterQueuesPasses(
    SDL_GPUCommandBuffer* commandBuffer, const AdaptiveTerrainPipelineSet& pipelines,
    const AdaptiveTerrainFrameSlot& frameSlot, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms, bool enableSoftwareRasterizer,
    float maximumTriangleSpanPixelsOverride, float maximumMeshletExtentPixelsOverride) noexcept {
    if (commandBuffer == nullptr || pipelines.classifyRasterQueuesPipeline == nullptr) {
        return false;
    }

    const std::uint32_t viewportWidthPixels = cameraFrameUniforms.viewportExtentAndReserved.x > 0U
                                                  ? cameraFrameUniforms.viewportExtentAndReserved.x
                                                  : cameraFrameUniforms.targetAndViewportDimensions.x;
    const std::uint32_t viewportHeightPixels = cameraFrameUniforms.viewportExtentAndReserved.y > 0U
                                                   ? cameraFrameUniforms.viewportExtentAndReserved.y
                                                   : cameraFrameUniforms.targetAndViewportDimensions.y;
    const std::uint32_t clearRowGroupsX = gpuMeshlets::computeClearSoftwareVisibilityRowGroupsX(viewportWidthPixels);

    const float maximumTriangleSpanPixels = maximumTriangleSpanPixelsOverride > 0.0f
                                                ? maximumTriangleSpanPixelsOverride
                                                : gpuMeshlets::gpuTerrainSoftwareRasterDefaultMaximumTriangleSpanPixels;
    const float maximumMeshletExtentPixels =
        maximumMeshletExtentPixelsOverride > 0.0f
            ? std::clamp(maximumMeshletExtentPixelsOverride, 4.0f,
                         gpuMeshlets::gpuTerrainSoftwareRasterMaximumSafeExtentPixels)
            : gpuMeshlets::gpuTerrainSoftwareRasterDefaultMaximumMeshletExtentPixels;

    const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> classifyWriteBindings{{
        {.buffer = frameSlot.hardwareVisibleLeafIndicesBuffer, .cycle = false},
        {.buffer = frameSlot.softwareVisibleLeafIndicesBuffer, .cycle = false},
        {.buffer = frameSlot.rasterQueueIndirectCommandsBuffer, .cycle = false},
    }};
    const std::array<SDL_GPUBuffer*, 2U> classifyReadBuffers{{
        frameSlot.quadtreeCountersBuffer,
        frameSlot.patchQuantizationBoundsBuffer,
    }};

    AdaptiveTerrainRasterClassifyUniforms classifyUniforms{
        .modeAndClearGrid =
            {
                0U,
                enableSoftwareRasterizer ? 1U : 0U,
                clearRowGroupsX,
                std::max(viewportHeightPixels, 1U),
            },
        .thresholdsAndNearPlane =
            {
                maximumTriangleSpanPixels,
                maximumMeshletExtentPixels,
                std::max(cameraFrameUniforms.viewLookAndNearPlaneMeters.w, 0.02f),
                0.0f,
            },
    };

    // Pass 1: Reset rasterQueueIndirectCommandsBuffer ({576, 0, 0, 0, 0}, {0, 1, 1}, {0, 1, 1}).
    {
        SDL_GPUComputePass* resetPass =
            SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, classifyWriteBindings.data(),
                                    static_cast<std::uint32_t>(classifyWriteBindings.size()));
        if (resetPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(resetPass, pipelines.classifyRasterQueuesPipeline);
        SDL_BindGPUComputeStorageBuffers(resetPass, 0U, classifyReadBuffers.data(),
                                         static_cast<std::uint32_t>(classifyReadBuffers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &classifyUniforms, sizeof(classifyUniforms));
        SDL_DispatchGPUCompute(resetPass, 1U, 1U, 1U);
        SDL_EndGPUComputePass(resetPass);
    }

    // Pass 2: Parallel screen-space classification of all active leaves into HW vs SW queues.
    classifyUniforms.modeAndClearGrid.x = 1U;
    {
        SDL_GPUComputePass* classifyPass =
            SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, classifyWriteBindings.data(),
                                    static_cast<std::uint32_t>(classifyWriteBindings.size()));
        if (classifyPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(classifyPass, pipelines.classifyRasterQueuesPipeline);
        SDL_BindGPUComputeStorageBuffers(classifyPass, 0U, classifyReadBuffers.data(),
                                         static_cast<std::uint32_t>(classifyReadBuffers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &classifyUniforms, sizeof(classifyUniforms));
        SDL_DispatchGPUCompute(classifyPass, (adaptiveTerrainMaximumLeafPatches + 63U) / 64U, 1U, 1U);
        SDL_EndGPUComputePass(classifyPass);
    }
    return true;
}

// Executes indirect Clear + 64-bit atomicMax Software Rasterization (0 workgroups when softwareLeafCount == 0).
// Fully hazard-independent of the Hardware Visibility Render Pass so both overlap concurrently on AsyncCompute.
[[nodiscard]] inline bool recordAdaptiveTerrainSoftwareRasterDispatchPasses(
    SDL_GPUCommandBuffer* commandBuffer, const AdaptiveTerrainPipelineSet& pipelines,
    const AdaptiveTerrainFrameSlot& frameSlot, SDL_GPUBuffer* softwareVisibilityBuffer,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms) noexcept {
    if (commandBuffer == nullptr || softwareVisibilityBuffer == nullptr) {
        return false;
    }
    return gpuMeshlets::recordGpuMeshletSoftwareRasterPasses(
        commandBuffer, surfaceUniforms, cameraFrameUniforms,
        gpuMeshlets::GpuMeshletSoftwareRasterDispatchInputs{
            .clearSoftwareVisibilityPipeline = pipelines.clearSoftwareVisibilityPipeline,
            .softwareRasterizePipeline = pipelines.softwareRasterizePipeline,
            .softwareVisibilityBuffer = softwareVisibilityBuffer,
            .softwareVisibleMeshletIndicesBuffer = frameSlot.softwareVisibleLeafIndicesBuffer,
            .meshletVerticesBuffer = frameSlot.patchVerticesBuffer,
            .meshletQuantizationBoundsBuffer = frameSlot.patchQuantizationBoundsBuffer,
            .indirectDispatchBuffer = frameSlot.rasterQueueIndirectCommandsBuffer,
            .softwareListBaseOffset = 0U,
            .softwareCountWordOffset = adaptiveTerrainRasterQueueSoftwareDispatchWordOffset,
            .softwareDispatchByteOffset = adaptiveTerrainRasterQueueSoftwareDispatchByteOffset,
            .clearDispatchByteOffset = adaptiveTerrainRasterQueueClearDispatchByteOffset,
            .maximumMeshletCount = adaptiveTerrainMaximumLeafPatches,
            .recordClearPass = true,
        });
}

// Serial convenience wrapper invoking classification followed immediately by indirect software rasterization.
[[nodiscard]] inline bool recordAdaptiveTerrainClassifyAndSoftwareRasterPasses(
    SDL_GPUCommandBuffer* commandBuffer, const AdaptiveTerrainPipelineSet& pipelines,
    const AdaptiveTerrainFrameSlot& frameSlot, SDL_GPUBuffer* softwareVisibilityBuffer,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms, bool enableSoftwareRasterizer,
    float maximumTriangleSpanPixelsOverride, float maximumMeshletExtentPixelsOverride) noexcept {
    const bool runSoftwareRasterizer = enableSoftwareRasterizer && softwareVisibilityBuffer != nullptr;
    if (!recordAdaptiveTerrainClassifyRasterQueuesPasses(
            commandBuffer, pipelines, frameSlot, surfaceUniforms, cameraFrameUniforms, runSoftwareRasterizer,
            maximumTriangleSpanPixelsOverride, maximumMeshletExtentPixelsOverride)) {
        return false;
    }
    if (!runSoftwareRasterizer) {
        return true;
    }
    return recordAdaptiveTerrainSoftwareRasterDispatchPasses(
        commandBuffer, pipelines, frameSlot, softwareVisibilityBuffer, surfaceUniforms, cameraFrameUniforms);
}

} // namespace derivean::render::adaptiveTerrain
