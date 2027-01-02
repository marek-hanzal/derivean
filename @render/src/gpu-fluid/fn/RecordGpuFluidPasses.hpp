#pragma once

#include "cascade-shadows/schema/CascadeShadowFramePlan.hpp"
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

[[nodiscard]] inline bool recordGpuFluidOpaqueAndShadowCulls(
    SDL_GPUCommandBuffer* commandBuffer, const GpuFluidPipelineSet& pipelines, const GpuFluidBufferResources& resources,
    SDL_GPUSampler* nearestClampSampler, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const world::CascadeShadowFramePlan& shadowPlan, float nearPlaneMeters, float farPlaneMeters) noexcept {
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> cullWriteBindings{{
        {.buffer = resources.visibleFluidIndicesBuffer, .cycle = false},
        {.buffer = resources.indirectCommandsBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* cullPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cullWriteBindings.data(), 2U);
    if (cullPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(cullPass, pipelines.cullMeshletsPipeline);
    const SDL_GPUTextureSamplerBinding hiZBinding{resources.fallbackHiZTexture, nearestClampSampler};
    SDL_BindGPUComputeSamplers(cullPass, 0U, &hiZBinding, 1U);
    SDL_BindGPUComputeStorageBuffers(cullPass, 0U, &resources.fluidMeshletDescriptorsBuffer, 1U);

    const std::uint32_t dispatchGroups = (gpuFluidMeshletTotalCount + 63U) / 64U;
    const GpuFluidMeshletCullUniforms cameraUniforms{
        .cullViewProjection = surfaceUniforms.viewProjection,
        .hiZViewProjection = surfaceUniforms.viewProjection,
        .frustumPlanes = gpuMeshlets::extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection),
        .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
        .hiZDimensionsAndTargetKind = {1U, 1U, 1U, gpuFluidKindOpaque},
        .bufferOffsetsAndCounts = {gpuFluidMeshletTotalCount,
                                   gpuFluidIndirectSlotOpaqueCamera * gpuFluidMeshletTotalCount,
                                   gpuFluidIndirectSlotOpaqueCamera, 0U},
        .hiZViewportOriginAndScaleNormalized = {0.0f, 0.0f, 1.0f, 1.0f},
        .hiZNearFarAndOptions = {nearPlaneMeters, farPlaneMeters, 0.0f, 0.0f},
    };
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraUniforms, sizeof(cameraUniforms));
    SDL_DispatchGPUCompute(cullPass, dispatchGroups, 1U, 1U);

    if (shadowPlan.shadowPassActive) {
        for (std::uint32_t cascadeIndex = 0U; cascadeIndex < gpuFluidShadowCascadeCount; ++cascadeIndex) {
            const std::uint32_t slot = gpuFluidIndirectSlotOpaqueShadowBase + cascadeIndex;
            const glm::mat4& lightViewProjection = shadowPlan.shaderUniforms.lightViewProjectionMatrices[cascadeIndex];
            const GpuFluidMeshletCullUniforms shadowUniforms{
                .cullViewProjection = lightViewProjection,
                .hiZViewProjection = lightViewProjection,
                .frustumPlanes = gpuMeshlets::extractNormalizedFrustumPlanesZeroToOneDepth(lightViewProjection),
                .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
                .hiZDimensionsAndTargetKind = {1U, 1U, 1U, gpuFluidKindOpaque},
                .bufferOffsetsAndCounts = {gpuFluidMeshletTotalCount, slot * gpuFluidMeshletTotalCount, slot, 0U},
                .hiZViewportOriginAndScaleNormalized = {0.0f, 0.0f, 1.0f, 1.0f},
                .hiZNearFarAndOptions = {nearPlaneMeters, farPlaneMeters, 0.0f, 0.0f},
            };
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &shadowUniforms, sizeof(shadowUniforms));
            SDL_DispatchGPUCompute(cullPass, dispatchGroups, 1U, 1U);
        }
    }
    SDL_EndGPUComputePass(cullPass);
    return true;
}

[[nodiscard]] inline bool recordGpuFluidTranslucentHiZCull(
    SDL_GPUCommandBuffer* commandBuffer, const GpuFluidPipelineSet& pipelines, const GpuFluidBufferResources& resources,
    SDL_GPUSampler* nearestClampSampler, const world::PlanetSurfaceUniforms& surfaceUniforms, float nearPlaneMeters,
    float farPlaneMeters, SDL_GPUTexture* currentHiZPyramidTexture, std::uint32_t hiZWidthPixels,
    std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount, const std::optional<SDL_Rect>& viewport) noexcept {
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> cullWriteBindings{{
        {.buffer = resources.visibleFluidIndicesBuffer, .cycle = false},
        {.buffer = resources.indirectCommandsBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* cullPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cullWriteBindings.data(), 2U);
    if (cullPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(cullPass, pipelines.cullMeshletsPipeline);
    const bool enableHiZ =
        currentHiZPyramidTexture != nullptr && hiZWidthPixels > 0U && hiZHeightPixels > 0U && hiZMipCount > 0U;
    const SDL_GPUTextureSamplerBinding hiZBinding{enableHiZ ? currentHiZPyramidTexture : resources.fallbackHiZTexture,
                                                  nearestClampSampler};
    SDL_BindGPUComputeSamplers(cullPass, 0U, &hiZBinding, 1U);
    SDL_BindGPUComputeStorageBuffers(cullPass, 0U, &resources.fluidMeshletDescriptorsBuffer, 1U);

    const GpuFluidMeshletCullUniforms translucentUniforms{
        .cullViewProjection = surfaceUniforms.viewProjection,
        .hiZViewProjection = surfaceUniforms.viewProjection,
        .frustumPlanes = gpuMeshlets::extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection),
        .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
        .hiZDimensionsAndTargetKind = {std::max(hiZWidthPixels, 1U), std::max(hiZHeightPixels, 1U),
                                       std::max(hiZMipCount, 1U), gpuFluidKindTranslucent},
        .bufferOffsetsAndCounts = {gpuFluidMeshletTotalCount,
                                   gpuFluidIndirectSlotTranslucentCamera * gpuFluidMeshletTotalCount,
                                   gpuFluidIndirectSlotTranslucentCamera, 0U},
        .hiZViewportOriginAndScaleNormalized =
            gpuMeshlets::computeHiZViewportNormalizedOriginAndScale(viewport, hiZWidthPixels, hiZHeightPixels),
        .hiZNearFarAndOptions = {nearPlaneMeters, farPlaneMeters, enableHiZ ? 1.0f : 0.0f, 0.0f},
    };
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &translucentUniforms, sizeof(translucentUniforms));
    SDL_DispatchGPUCompute(cullPass, (gpuFluidMeshletTotalCount + 63U) / 64U, 1U, 1U);
    SDL_EndGPUComputePass(cullPass);
    return true;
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
