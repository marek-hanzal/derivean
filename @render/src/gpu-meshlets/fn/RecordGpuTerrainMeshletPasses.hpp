// Cohesive GPU terrain meshlet synthesis, two-pass Hi-Z + software-raster classification cull, and indirect draw pass
// recorder (258 lines): builds cull uniforms with explicit render viewport bounds decoupled from Hi-Z dimensions.
#pragma once

#include "device/fn/GpuCommandCounters.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/AcquireGpuTerrainMeshletPipelines.hpp"
#include "gpu-meshlets/fn/ExtractFrustumPlanes.hpp"
#include "gpu-meshlets/fn/GpuTerrainMeshletBufferResources.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletBuildUniforms.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletCullUniforms.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletDrawUniforms.hpp"
#include "gpu-meshlets/schema/ResetGpuIndirectUniforms.hpp"
#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"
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

namespace derivean::render::gpuMeshlets {

[[nodiscard]] inline bool recordGpuMeshletSynthesisComputePass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePipeline* buildPipeline, SDL_GPUBuffer* verticesBuffer,
    SDL_GPUBuffer* descriptorsBuffer, SDL_GPUBuffer* columnContextClipmapBuffer,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms, const void* buildUniformsData,
    std::uint32_t buildUniformsByteSize, std::uint32_t meshletGroupCount) noexcept {
    // Persistent vertex & descriptor buffers MUST ALWAYS bind cycle = false so clean rings stay intact!
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> writeBindings{{
        {.buffer = verticesBuffer, .cycle = false},
        {.buffer = descriptorsBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(), 2U);
    if (computePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(computePass, buildPipeline);
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, &columnContextClipmapBuffer, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, buildUniformsData, buildUniformsByteSize);
    SDL_DispatchGPUCompute(computePass, meshletGroupCount, 1U, 1U);
    SDL_EndGPUComputePass(computePass);
    return true;
}

[[nodiscard]] inline bool recordGpuTerrainMeshletSynthesisPass(
    SDL_GPUCommandBuffer* commandBuffer, const GpuTerrainMeshletPipelineSet& pipelines,
    const GpuTerrainMeshletBufferResources& resources, const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms,
    const GpuTerrainMeshletBuildUniforms& buildUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
    const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings& liveMesoBindings) noexcept {
    const std::uint32_t dispatchCount = std::bit_cast<std::uint32_t>(buildUniforms.planetRadiusAndReserved.y);
    if (dispatchCount == 0U) {
        return true;
    }
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> writeBindings{{
        {.buffer = resources.meshletVerticesBuffer, .cycle = false},
        {.buffer = resources.meshletDescriptorsBuffer, .cycle = false},
        {.buffer = resources.meshletQuantizationBoundsBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(), 3U);
    if (computePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(computePass, pipelines.buildMeshletsPipeline);
    const SDL_GPUTextureSamplerBinding mesoElevationBinding{
        .texture = liveMesoBindings.elevationDeltaMetersArray,
        .sampler = liveMesoBindings.linearClampSampler,
    };
    SDL_BindGPUComputeSamplers(computePass, 0U, &mesoElevationBinding, 1U);
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, &columnContextClipmapBuffer, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &buildUniforms, sizeof(buildUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &liveMesoBindings.uniforms, sizeof(liveMesoBindings.uniforms));
    SDL_DispatchGPUCompute(computePass, dispatchCount, 1U, 1U);
    SDL_EndGPUComputePass(computePass);
    return true;
}

[[nodiscard]] inline bool recordGpuIndirectCommandsResetPass(SDL_GPUCommandBuffer* commandBuffer,
                                                             SDL_GPUComputePipeline* resetIndirectPipeline,
                                                             SDL_GPUBuffer* indirectCommandsBuffer,
                                                             SDL_GPUBuffer* cullCountersBuffer,
                                                             std::uint32_t commandSlotCount,
                                                             bool resetSoftwareDispatchSlots = false) noexcept {
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> resetBindings{{
        {.buffer = indirectCommandsBuffer, .cycle = false},
        {.buffer = cullCountersBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* resetPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, resetBindings.data(), 2U);
    if (resetPass == nullptr) {
        return false;
    }
    const ResetGpuIndirectUniforms resetUniforms{
        .countsAndIndices = {commandSlotCount, gpuTerrainMeshletTotalIndexCount, 1U,
                             resetSoftwareDispatchSlots ? 1U : 0U},
    };
    SDL_BindGPUComputePipeline(resetPass, resetIndirectPipeline);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &resetUniforms, sizeof(resetUniforms));
    SDL_DispatchGPUCompute(resetPass, 1U, 1U, 1U);
    SDL_EndGPUComputePass(resetPass);
    return true;
}

[[nodiscard]] inline glm::uvec4 resolveRenderViewportOriginAndExtentPixels(
    const std::optional<SDL_Rect>& viewport, std::uint32_t renderTargetWidthPixels,
    std::uint32_t renderTargetHeightPixels) noexcept {
    if (viewport && viewport->w > 0 && viewport->h > 0) {
        return {
            static_cast<std::uint32_t>(std::max(viewport->x, 0)),
            static_cast<std::uint32_t>(std::max(viewport->y, 0)),
            static_cast<std::uint32_t>(viewport->w),
            static_cast<std::uint32_t>(viewport->h),
        };
    }
    return {0U, 0U, std::max(renderTargetWidthPixels, 1U), std::max(renderTargetHeightPixels, 1U)};
}

[[nodiscard]] inline bool recordGpuTerrainMeshletPassOneCull(
    SDL_GPUCommandBuffer* commandBuffer, const GpuTerrainMeshletPipelineSet& pipelines,
    const GpuTerrainMeshletBufferResources& resources, SDL_GPUSampler* nearestClampSampler,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const glm::vec3& observerChartMeters,
    float bandACutoutRadiusMeters, float nearPlaneMeters, float farPlaneMeters, bool enableHiZ,
    SDL_GPUTexture* hiZPyramidTexture, std::uint32_t hiZWidthPixels, std::uint32_t hiZHeightPixels,
    std::uint32_t hiZMipCount, const glm::mat4& previousHiZViewProjection,
    const glm::vec3& previousHiZEyeProjectedMeters, const std::optional<SDL_Rect>& viewport,
    std::uint32_t renderTargetWidthPixels, std::uint32_t renderTargetHeightPixels,
    float softwareRasterMaximumTriangleSpanPixels = 0.0f,
    float softwareRasterMaximumMeshletExtentPixels =
        gpuTerrainSoftwareRasterDefaultMaximumMeshletExtentPixels) noexcept {
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 5U> cullWriteBindings{{
        {.buffer = resources.visibleMeshletIndicesBuffer, .cycle = false},
        {.buffer = resources.occludedCandidateBuffer, .cycle = false},
        {.buffer = resources.indirectCommandsBuffer, .cycle = false},
        {.buffer = resources.cullCountersBuffer, .cycle = false},
        {.buffer = resources.softwareVisibleMeshletIndicesBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* cullPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cullWriteBindings.data(), 5U);
    if (cullPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(cullPass, pipelines.cullMeshletsPipeline);
    const SDL_GPUTextureSamplerBinding hiZBinding{enableHiZ ? hiZPyramidTexture : resources.fallbackHiZTexture,
                                                  nearestClampSampler};
    const std::array<SDL_GPUBuffer*, 2U> readOnlyBuffers{resources.meshletDescriptorsBuffer,
                                                         resources.passTwoDummySinkBuffer};
    SDL_BindGPUComputeSamplers(cullPass, 0U, &hiZBinding, 1U);
    SDL_BindGPUComputeStorageBuffers(cullPass, 0U, readOnlyBuffers.data(), 2U);

    const std::uint32_t dispatchGroups = (gpuTerrainMeshletTotalCount + 63U) / 64U;
    const glm::vec3 currentEyeProjected{surfaceUniforms.eyeMetersAndRadius};
    const GpuTerrainMeshletCullUniforms cameraCullUniforms{
        .cullViewProjection = surfaceUniforms.viewProjection,
        .hiZViewProjection = enableHiZ ? previousHiZViewProjection : surfaceUniforms.viewProjection,
        .frustumPlanes = extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection),
        .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
        .hiZEyeDeltaAndBandACutout = {currentEyeProjected - previousHiZEyeProjectedMeters, bandACutoutRadiusMeters},
        .observerChartAndReserved = {observerChartMeters, softwareRasterMaximumMeshletExtentPixels},
        .hiZDimensionsAndMode = {std::max(hiZWidthPixels, 1U), std::max(hiZHeightPixels, 1U), std::max(hiZMipCount, 1U),
                                 enableHiZ ? gpuTerrainCullModeCameraPassOnePreviousHiZ
                                           : gpuTerrainCullModeFrustumOnly},
        .bufferOffsetsAndCounts = {gpuTerrainMeshletTotalCount,
                                   gpuTerrainIndirectSlotCameraPassOneNoCutout * gpuTerrainMeshletTotalCount,
                                   gpuTerrainIndirectSlotCameraPassOneNoCutout, gpuTerrainMeshletTotalIndexCount},
        .hiZViewportOriginAndScaleNormalized =
            computeHiZViewportNormalizedOriginAndScale(viewport, hiZWidthPixels, hiZHeightPixels),
        .hiZNearFarAndOptions = {nearPlaneMeters, farPlaneMeters, 1.0f, softwareRasterMaximumTriangleSpanPixels},
        .renderViewportOriginAndExtentPixels =
            resolveRenderViewportOriginAndExtentPixels(viewport, renderTargetWidthPixels, renderTargetHeightPixels),
    };
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraCullUniforms, sizeof(cameraCullUniforms));
    SDL_DispatchGPUCompute(cullPass, dispatchGroups, 1U, 1U);
    SDL_EndGPUComputePass(cullPass);
    return true;
}

[[nodiscard]] inline bool recordGpuTerrainMeshletPassTwoDisocclusionCull(
    SDL_GPUCommandBuffer* commandBuffer, const GpuTerrainMeshletPipelineSet& pipelines,
    const GpuTerrainMeshletBufferResources& resources, SDL_GPUSampler* nearestClampSampler,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const glm::vec3& observerChartMeters,
    float bandACutoutRadiusMeters, float nearPlaneMeters, float farPlaneMeters,
    SDL_GPUTexture* currentHiZPyramidTexture, std::uint32_t hiZWidthPixels, std::uint32_t hiZHeightPixels,
    std::uint32_t hiZMipCount, const std::optional<SDL_Rect>& viewport, std::uint32_t renderTargetWidthPixels,
    std::uint32_t renderTargetHeightPixels, float softwareRasterMaximumTriangleSpanPixels = 0.0f,
    float softwareRasterMaximumMeshletExtentPixels =
        gpuTerrainSoftwareRasterDefaultMaximumMeshletExtentPixels) noexcept {
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 5U> cullWriteBindings{{
        {.buffer = resources.visibleMeshletIndicesBuffer, .cycle = false},
        {.buffer = resources.passTwoDummySinkBuffer, .cycle = false},
        {.buffer = resources.indirectCommandsBuffer, .cycle = false},
        {.buffer = resources.cullCountersBuffer, .cycle = false},
        {.buffer = resources.softwareVisibleMeshletIndicesBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cullWriteBindings.data(), 5U);
    if (computePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(computePass, pipelines.cullMeshletsPipeline);
    const SDL_GPUTextureSamplerBinding hiZBinding{currentHiZPyramidTexture, nearestClampSampler};
    const std::array<SDL_GPUBuffer*, 2U> readOnlyBuffers{resources.meshletDescriptorsBuffer,
                                                         resources.occludedCandidateBuffer};
    SDL_BindGPUComputeSamplers(computePass, 0U, &hiZBinding, 1U);
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, readOnlyBuffers.data(), 2U);

    const GpuTerrainMeshletCullUniforms passTwoUniforms{
        .cullViewProjection = surfaceUniforms.viewProjection,
        .hiZViewProjection = surfaceUniforms.viewProjection,
        .frustumPlanes = extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection),
        .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
        .hiZEyeDeltaAndBandACutout = {0.0f, 0.0f, 0.0f, bandACutoutRadiusMeters},
        .observerChartAndReserved = {observerChartMeters, softwareRasterMaximumMeshletExtentPixels},
        .hiZDimensionsAndMode = {std::max(hiZWidthPixels, 1U), std::max(hiZHeightPixels, 1U), std::max(hiZMipCount, 1U),
                                 gpuTerrainCullModeCameraPassTwoCurrentHiZ},
        .bufferOffsetsAndCounts = {gpuTerrainMeshletTotalCount,
                                   gpuTerrainIndirectSlotCameraPassTwoNoCutout * gpuTerrainMeshletTotalCount,
                                   gpuTerrainIndirectSlotCameraPassTwoNoCutout, gpuTerrainMeshletTotalIndexCount},
        .hiZViewportOriginAndScaleNormalized =
            computeHiZViewportNormalizedOriginAndScale(viewport, hiZWidthPixels, hiZHeightPixels),
        .hiZNearFarAndOptions = {nearPlaneMeters, farPlaneMeters, 1.0f, softwareRasterMaximumTriangleSpanPixels},
        .renderViewportOriginAndExtentPixels =
            resolveRenderViewportOriginAndExtentPixels(viewport, renderTargetWidthPixels, renderTargetHeightPixels),
    };
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &passTwoUniforms, sizeof(passTwoUniforms));
    SDL_DispatchGPUCompute(computePass, (gpuTerrainMeshletTotalCount + 63U) / 64U, 1U, 1U);
    SDL_EndGPUComputePass(computePass);
    return true;
}

inline void recordGpuTerrainMeshletIndexedIndirectDraw(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer, SDL_GPUGraphicsPipeline* pipeline,
    const GpuTerrainMeshletBufferResources& resources, const world::PlanetSurfaceUniforms& uniforms,
    std::uint32_t indirectCommandSlot, const glm::vec3& observerChartMeters, float bandACutoutRadiusMeters) noexcept {
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    const std::array<SDL_GPUBuffer*, 3U> vertexBuffers{resources.visibleMeshletIndicesBuffer,
                                                       resources.meshletVerticesBuffer,
                                                       resources.meshletQuantizationBoundsBuffer};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexBuffers.data(), 3U);
    const SDL_GPUBufferBinding indexBinding{resources.staticIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    const GpuTerrainMeshletDrawUniforms drawUniforms{
        .drawOffsetsAndFlags = {indirectCommandSlot * gpuTerrainMeshletTotalCount, 0U, 0U, 0U},
        .observerChartAndBandACutout = {observerChartMeters, bandACutoutRadiusMeters},
    };
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_PushGPUVertexUniformData(commandBuffer, 1U, &drawUniforms, sizeof(drawUniforms));
    // SINGLE-COMMAND INDIRECT DRAW (draw_count = 1, first_instance = 0): zero CPU loop on Metal, 100% DX12 parity!
    device::drawGpuIndexedPrimitivesIndirect(
        renderPass, resources.indirectCommandsBuffer,
        indirectCommandSlot * static_cast<std::uint32_t>(sizeof(SDL_GPUIndexedIndirectDrawCommand)), 1U);
}

} // namespace derivean::render::gpuMeshlets
