#pragma once

#include "device/fn/GpuCommandCounters.hpp"
#include "gpu-fluid/constant/GpuFluidConstants.hpp"
#include "gpu-fluid/fn/AcquireGpuFluidPipelines.hpp"
#include "gpu-fluid/fn/GpuFluidBufferResources.hpp"
#include "gpu-fluid/schema/GpuFluidIndirectDrawUniforms.hpp"
#include "gpu-fluid/schema/GpuFluidMeshletBuildUniforms.hpp"
#include "gpu-fluid/schema/GpuFluidMeshletCullUniforms.hpp"
#include "gpu-meshlets/fn/ExtractFrustumPlanes.hpp"
#include "gpu-meshlets/fn/GpuTerrainMeshletBufferResources.hpp"
#include "gpu-meshlets/fn/RecordGpuTerrainMeshletPasses.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::render::gpuFluid {

[[nodiscard]] inline bool recordGpuFluidSynthesisPass(SDL_GPUCommandBuffer* commandBuffer,
                                                      const GpuFluidPipelineSet& pipelines,
                                                      const GpuFluidBufferResources& resources,
                                                      const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms,
                                                      const GpuFluidMeshletBuildUniforms& buildUniforms,
                                                      SDL_GPUBuffer* columnContextClipmapBuffer) noexcept {
    const std::uint32_t dispatchCount = std::bit_cast<std::uint32_t>(buildUniforms.planetRadiusAndReserved.y);
    if (dispatchCount == 0U) {
        return true;
    }
    return gpuMeshlets::recordGpuMeshletSynthesisComputePass(
        commandBuffer, pipelines.buildMeshletsPipeline, resources.fluidMeshletVerticesBuffer,
        resources.fluidMeshletDescriptorsBuffer, columnContextClipmapBuffer, gridUniforms, &buildUniforms,
        static_cast<std::uint32_t>(sizeof(buildUniforms)), dispatchCount);
}

inline void dispatchGpuFluidMeshletCullIntoComputePass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePass* cullPass, const GpuFluidPipelineSet& pipelines,
    const GpuFluidBufferResources& resources, SDL_GPUSampler* nearestClampSampler,
    const world::PlanetSurfaceUniforms& surfaceUniforms, std::uint32_t targetFluidKind, std::uint32_t indirectSlotIndex,
    float nearPlaneMeters, float farPlaneMeters, bool enableHiZ, SDL_GPUTexture* hiZPyramidTexture,
    std::uint32_t hiZWidthPixels, std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount,
    const glm::mat4& hiZViewProjection, const glm::vec3& hiZEyeDeltaMeters, float guardBandPixels, float depthBias,
    const std::optional<SDL_Rect>& hiZViewport) noexcept {
    SDL_BindGPUComputePipeline(cullPass, pipelines.cullMeshletsPipeline);
    const bool useHiZ =
        enableHiZ && hiZPyramidTexture != nullptr && hiZWidthPixels > 0U && hiZHeightPixels > 0U && hiZMipCount > 0U;
    const SDL_GPUTextureSamplerBinding hiZBinding{useHiZ ? hiZPyramidTexture : resources.fallbackHiZTexture,
                                                  nearestClampSampler};
    SDL_BindGPUComputeSamplers(cullPass, 0U, &hiZBinding, 1U);
    SDL_BindGPUComputeStorageBuffers(cullPass, 0U, &resources.fluidMeshletDescriptorsBuffer, 1U);

    const GpuFluidMeshletCullUniforms cullUniforms{
        .cullViewProjection = surfaceUniforms.viewProjection,
        .hiZViewProjection = useHiZ ? hiZViewProjection : surfaceUniforms.viewProjection,
        .frustumPlanes = gpuMeshlets::extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection),
        .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
        .hiZDimensionsAndTargetKind = {std::max(hiZWidthPixels, 1U), std::max(hiZHeightPixels, 1U),
                                       std::max(hiZMipCount, 1U), targetFluidKind},
        .bufferOffsetsAndCounts = {gpuFluidMeshletTotalCount, indirectSlotIndex * gpuFluidMeshletTotalCount,
                                   indirectSlotIndex, 0U},
        .hiZViewportOriginAndScaleNormalized = useHiZ ? gpuMeshlets::computeHiZViewportNormalizedOriginAndScale(
                                                            hiZViewport, hiZWidthPixels, hiZHeightPixels)
                                                      : glm::vec4{0.0f, 0.0f, 1.0f, 1.0f},
        .hiZNearFarAndOptions = {nearPlaneMeters, farPlaneMeters, useHiZ ? 1.0f : 0.0f, depthBias},
        .hiZEyeDeltaAndGuardBandPixels = {hiZEyeDeltaMeters.x, hiZEyeDeltaMeters.y, hiZEyeDeltaMeters.z,
                                          std::max(guardBandPixels, 0.0f)},
    };
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cullUniforms, sizeof(cullUniforms));
    SDL_DispatchGPUCompute(cullPass, (gpuFluidMeshletTotalCount + 63U) / 64U, 1U, 1U);
}

[[nodiscard]] inline bool recordGpuFluidMeshletCullPass(
    SDL_GPUCommandBuffer* commandBuffer, const GpuFluidPipelineSet& pipelines, const GpuFluidBufferResources& resources,
    SDL_GPUSampler* nearestClampSampler, const world::PlanetSurfaceUniforms& surfaceUniforms,
    std::uint32_t targetFluidKind, std::uint32_t indirectSlotIndex, float nearPlaneMeters, float farPlaneMeters,
    bool enableHiZ, SDL_GPUTexture* hiZPyramidTexture, std::uint32_t hiZWidthPixels, std::uint32_t hiZHeightPixels,
    std::uint32_t hiZMipCount, const glm::mat4& hiZViewProjection, const glm::vec3& hiZEyeDeltaMeters,
    float guardBandPixels, float depthBias, const std::optional<SDL_Rect>& hiZViewport) noexcept {
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> cullWriteBindings{{
        {.buffer = resources.visibleFluidIndicesBuffer, .cycle = false},
        {.buffer = resources.indirectCommandsBuffer, .cycle = false},
        {.buffer = resources.cullCountersBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* cullPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cullWriteBindings.data(), 3U);
    if (cullPass == nullptr) {
        return false;
    }
    dispatchGpuFluidMeshletCullIntoComputePass(
        commandBuffer, cullPass, pipelines, resources, nearestClampSampler, surfaceUniforms, targetFluidKind,
        indirectSlotIndex, nearPlaneMeters, farPlaneMeters, enableHiZ, hiZPyramidTexture, hiZWidthPixels,
        hiZHeightPixels, hiZMipCount, hiZViewProjection, hiZEyeDeltaMeters, guardBandPixels, depthBias, hiZViewport);
    SDL_EndGPUComputePass(cullPass);
    return true;
}

[[nodiscard]] inline bool recordGpuFluidOpaqueCull(
    SDL_GPUCommandBuffer* commandBuffer, const GpuFluidPipelineSet& pipelines, const GpuFluidBufferResources& resources,
    SDL_GPUSampler* nearestClampSampler, const world::PlanetSurfaceUniforms& surfaceUniforms, float nearPlaneMeters,
    float farPlaneMeters, bool enablePreviousHiZ, SDL_GPUTexture* previousHiZPyramidTexture,
    std::uint32_t hiZWidthPixels, std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount,
    const glm::mat4& previousHiZViewProjection, const glm::vec3& previousHiZEyeProjectedMeters, float guardBandPixels,
    const std::optional<SDL_Rect>& previousViewport) noexcept {
    const glm::vec3 currentEyeProjected{surfaceUniforms.eyeMetersAndRadius};
    const glm::vec3 eyeDeltaMeters =
        enablePreviousHiZ ? (currentEyeProjected - previousHiZEyeProjectedMeters) : glm::vec3(0.0f);
    return recordGpuFluidMeshletCullPass(commandBuffer, pipelines, resources, nearestClampSampler, surfaceUniforms,
                                         gpuFluidKindOpaque, gpuFluidIndirectSlotOpaqueCamera, nearPlaneMeters,
                                         farPlaneMeters, enablePreviousHiZ, previousHiZPyramidTexture, hiZWidthPixels,
                                         hiZHeightPixels, hiZMipCount, previousHiZViewProjection, eyeDeltaMeters,
                                         guardBandPixels, 1.0e-4f, previousViewport);
}

[[nodiscard]] inline bool recordGpuFluidTranslucentHiZCull(
    SDL_GPUCommandBuffer* commandBuffer, const GpuFluidPipelineSet& pipelines, const GpuFluidBufferResources& resources,
    SDL_GPUSampler* nearestClampSampler, const world::PlanetSurfaceUniforms& surfaceUniforms, float nearPlaneMeters,
    float farPlaneMeters, SDL_GPUTexture* currentHiZPyramidTexture, std::uint32_t hiZWidthPixels,
    std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount, const std::optional<SDL_Rect>& viewport) noexcept {
    return recordGpuFluidMeshletCullPass(commandBuffer, pipelines, resources, nearestClampSampler, surfaceUniforms,
                                         gpuFluidKindTranslucent, gpuFluidIndirectSlotTranslucentCamera,
                                         nearPlaneMeters, farPlaneMeters, true, currentHiZPyramidTexture,
                                         hiZWidthPixels, hiZHeightPixels, hiZMipCount, surfaceUniforms.viewProjection,
                                         glm::vec3(0.0f), 0.0f, 2.0e-5f, viewport);
}

inline void recordGpuFluidOpaqueIndexedIndirectDraw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                                    SDL_GPUGraphicsPipeline* pipeline,
                                                    const GpuFluidBufferResources& resources,
                                                    const world::PlanetSurfaceUniforms& uniforms,
                                                    SDL_GPUBuffer* staticMeshletIndexBuffer,
                                                    std::uint32_t indirectCommandSlot) noexcept {
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    const std::array<SDL_GPUBuffer*, 2U> vertexBuffers{resources.visibleFluidIndicesBuffer,
                                                       resources.fluidMeshletVerticesBuffer};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexBuffers.data(), 2U);
    const SDL_GPUBufferBinding indexBinding{staticMeshletIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    const GpuFluidIndirectDrawUniforms drawUniforms{
        .visibleBaseOffsetAndReserved = {indirectCommandSlot * gpuFluidMeshletTotalCount, 0U, 0U, 0U},
    };
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_PushGPUVertexUniformData(commandBuffer, 1U, &drawUniforms, sizeof(drawUniforms));
    device::drawGpuIndexedPrimitivesIndirect(
        renderPass, resources.indirectCommandsBuffer,
        indirectCommandSlot * static_cast<std::uint32_t>(sizeof(SDL_GPUIndexedIndirectDrawCommand)), 1U);
}

} // namespace derivean::render::gpuFluid
