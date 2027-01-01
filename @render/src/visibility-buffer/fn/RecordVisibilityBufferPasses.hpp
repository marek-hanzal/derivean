#pragma once

#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "procedural-pbr-cache/service/ProceduralPbrTextureCache.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "sdf-global-illumination/service/SdfGlobalIlluminationRenderer.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "visibility-buffer/fn/AcquireVisibilityBufferPipelines.hpp"
#include "visibility-buffer/fn/VisibilityBufferResourceHelpers.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <span>

namespace derivean::render::visibilityBuffer::detail {

[[nodiscard]] constexpr std::uint32_t computeVisibilityGroupCount(std::uint32_t extentPixels) noexcept {
    return (extentPixels + visibilityComputeThreadGroupSize - 1U) / visibilityComputeThreadGroupSize;
}

inline void bindDeferredShadingSamplers(
    SDL_GPURenderPass* renderPass, const world::SurfaceLightingClipmap* surfaceClipmap,
    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const world::AtmosphereLookupTextures* atmosphereLookupTextures,
    const world::CascadeShadowRenderer* cascadeShadowRenderer,
    const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
    const sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer,
    const sdfGlobalIllumination::SdfGlobalIlluminationRenderer* sdfGlobalIlluminationRenderer,
    const proceduralPbrCache::ProceduralPbrTextureCache* proceduralPbrTextureCache,
    const VisibilityFallbackTextures& fallbacks, SDL_GPUSampler* linearClampSampler,
    SDL_GPUSampler* nearestClampSampler) noexcept {
    if (surfaceClipmap != nullptr) {
        surfaceClipmap->bind(renderPass);
    } else {
        const std::array<SDL_GPUTextureSamplerBinding, 3U> fallbackClipmap{{
            {fallbacks.fallbackTexture2dArray, linearClampSampler},
            {fallbacks.fallbackTexture2dArray, linearClampSampler},
            {fallbacks.fallbackTexture2dArray, linearClampSampler},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 0U, fallbackClipmap.data(), 3U);
    }
    if (volumetricCloudNoise != nullptr) {
        volumetricCloudNoise->bind(renderPass, 3U);
    } else {
        const std::array<SDL_GPUTextureSamplerBinding, 2U> fallbackClouds{{
            {fallbacks.fallbackTexture3d, linearClampSampler},
            {fallbacks.fallbackTexture3d, linearClampSampler},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 3U, fallbackClouds.data(), 2U);
    }
    if (atmosphereLookupTextures != nullptr) {
        atmosphereLookupTextures->bind(renderPass, 5U);
    } else {
        const std::array<SDL_GPUTextureSamplerBinding, 3U> fallbackAtmosphere{{
            {fallbacks.fallbackTexture3d, linearClampSampler},
            {fallbacks.fallbackTexture3d, linearClampSampler},
            {fallbacks.fallbackColorTexture2d, linearClampSampler},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 5U, fallbackAtmosphere.data(), 3U);
    }
    if (cascadeShadowRenderer != nullptr) {
        cascadeShadowRenderer->bindShadowMap(renderPass, 8U);
    } else {
        const SDL_GPUTextureSamplerBinding fallbackShadow{fallbacks.fallbackTexture2dArray, nearestClampSampler};
        SDL_BindGPUFragmentSamplers(renderPass, 8U, &fallbackShadow, 1U);
    }
    if (screenSpaceOcclusion != nullptr) {
        screenSpaceOcclusion->bind(renderPass, 9U);
    } else {
        const SDL_GPUTextureSamplerBinding fallbackOcclusion{fallbacks.fallbackColorTexture2d, linearClampSampler};
        SDL_BindGPUFragmentSamplers(renderPass, 9U, &fallbackOcclusion, 1U);
    }
    const bool hasSdfGlobalIllumination = sdfGlobalIlluminationRenderer != nullptr &&
                                          sdfGlobalIlluminationRenderer->isActiveThisFrame() &&
                                          sdfGlobalIlluminationRenderer->resolvedTexture() != nullptr;
    const SDL_GPUTextureSamplerBinding sdfGlobalIlluminationBinding{
        hasSdfGlobalIllumination ? sdfGlobalIlluminationRenderer->resolvedTexture() : fallbacks.fallbackColorTexture2d,
        linearClampSampler};
    SDL_BindGPUFragmentSamplers(renderPass, 10U, &sdfGlobalIlluminationBinding, 1U);
    if (proceduralPbrTextureCache != nullptr && proceduralPbrTextureCache->isInitialized()) {
        proceduralPbrTextureCache->bindFragmentSamplers(renderPass, 11U);
    } else {
        const std::array<SDL_GPUTextureSamplerBinding, 2U> fallbackProceduralPbr{{
            {fallbacks.fallbackTexture2dArray, linearClampSampler},
            {fallbacks.fallbackTexture2dArray, linearClampSampler},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 11U, fallbackProceduralPbr.data(), 2U);
    }
    const bool hasSparseSdfIndirection = sparseSignedDistanceRenderer != nullptr &&
                                         sparseSignedDistanceRenderer->isActiveForCurrentFrame() &&
                                         sparseSignedDistanceRenderer->indirectionClipmapTexture() != nullptr;
    SDL_GPUTexture* indirectionTexture = hasSparseSdfIndirection
                                             ? sparseSignedDistanceRenderer->indirectionClipmapTexture()
                                             : fallbacks.fallbackIndirectionTexture3d;
    SDL_BindGPUFragmentStorageTextures(renderPass, 0U, &indirectionTexture, 1U);
}

inline void dispatchResolveChannel(SDL_GPUComputePass* computePass, SDL_GPUComputePipeline* pipeline,
                                   SDL_GPUTexture* visibilityPayloadTexture,
                                   std::span<SDL_GPUBuffer* const> readOnlyStorageBuffers, std::uint32_t groupCountX,
                                   std::uint32_t groupCountY) noexcept {
    SDL_BindGPUComputePipeline(computePass, pipeline);
    SDL_BindGPUComputeStorageTextures(computePass, 0U, &visibilityPayloadTexture, 1U);
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, readOnlyStorageBuffers.data(),
                                     static_cast<std::uint32_t>(readOnlyStorageBuffers.size()));
    SDL_DispatchGPUCompute(computePass, groupCountX, groupCountY, 1U);
}

inline void dispatchActiveVisibilityChannelResolves(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePass* computePass, const VisibilityBufferPipelineSet& pipelines,
    const VisibilityBufferResources& resources, const VisibilityFallbackTextures& fallbacks,
    SDL_GPUSampler* linearClampSampler, SDL_GPUBuffer* drawRecordStorageBuffer, std::uint32_t uploadedDrawRecordCount,
    const VisibilityChannelBindings& channelBindings, std::uint32_t groupCountX, std::uint32_t groupCountY) noexcept {
    if ((channelBindings.activeChannelMask &
         visibilityChannelBitMask(VisibilityChannelIdentifier::GpuTerrainMeshlet)) != 0U &&
        channelBindings.gpuTerrainMeshletVertexBuffer != nullptr &&
        channelBindings.gpuTerrainMeshletIndexBuffer != nullptr &&
        channelBindings.columnContextClipmapBuffer != nullptr && channelBindings.stackRecipesBuffer != nullptr &&
        channelBindings.stratigraphyRecordsBuffer != nullptr && channelBindings.sparseSdfGridUniforms != nullptr) {
        const auto& mesoBindings = channelBindings.liveMesoTilePoolBindings;
        SDL_GPUSampler* mesoSampler =
            mesoBindings.linearClampSampler != nullptr ? mesoBindings.linearClampSampler : linearClampSampler;
        const std::array<SDL_GPUTextureSamplerBinding, 4U> mesoSamplers{{
            {mesoBindings.elevationDeltaMetersArray != nullptr ? mesoBindings.elevationDeltaMetersArray
                                                               : fallbacks.fallbackTexture2dArray,
             mesoSampler},
            {mesoBindings.primaryPhysicalMasksArray != nullptr ? mesoBindings.primaryPhysicalMasksArray
                                                               : fallbacks.fallbackTexture2dArray,
             mesoSampler},
            {mesoBindings.secondaryPhysicalMasksArray != nullptr ? mesoBindings.secondaryPhysicalMasksArray
                                                                 : fallbacks.fallbackTexture2dArray,
             mesoSampler},
            {mesoBindings.tertiaryPhysicalMasksArray != nullptr ? mesoBindings.tertiaryPhysicalMasksArray
                                                                : fallbacks.fallbackTexture2dArray,
             mesoSampler},
        }};
        SDL_BindGPUComputeSamplers(computePass, 0U, mesoSamplers.data(), static_cast<Uint32>(mesoSamplers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, channelBindings.sparseSdfGridUniforms,
                                      sizeof(terrain::sparseSdf::SparseSdfGridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 3U, &mesoBindings.uniforms, sizeof(mesoBindings.uniforms));
        const std::array<SDL_GPUBuffer*, 6U> buffers{
            resources.visibilityDepthBuffer,
            channelBindings.gpuTerrainMeshletVertexBuffer,
            channelBindings.gpuTerrainMeshletIndexBuffer,
            channelBindings.columnContextClipmapBuffer,
            channelBindings.stackRecipesBuffer,
            channelBindings.stratigraphyRecordsBuffer,
        };
        dispatchResolveChannel(computePass, pipelines.resolveGpuTerrainMeshletPipeline,
                               resources.visibilityPayloadTexture, buffers, groupCountX, groupCountY);
    }
    if ((channelBindings.activeChannelMask &
         visibilityChannelBitMask(VisibilityChannelIdentifier::ProceduralArchetypeMeshlet)) != 0U &&
        channelBindings.prismaticColumnVertexBuffer != nullptr &&
        channelBindings.prismaticColumnIndexBuffer != nullptr &&
        channelBindings.prismaticColumnInstanceBuffer != nullptr &&
        channelBindings.columnContextClipmapBuffer != nullptr && channelBindings.sparseSdfGridUniforms != nullptr) {
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, channelBindings.sparseSdfGridUniforms,
                                      sizeof(terrain::sparseSdf::SparseSdfGridUniforms));
        const std::array<SDL_GPUBuffer*, 5U> buffers{
            resources.visibilityDepthBuffer,
            channelBindings.prismaticColumnVertexBuffer,
            channelBindings.prismaticColumnIndexBuffer,
            channelBindings.prismaticColumnInstanceBuffer,
            channelBindings.columnContextClipmapBuffer,
        };
        dispatchResolveChannel(computePass, pipelines.resolveProceduralArchetypeMeshletPipeline,
                               resources.visibilityPayloadTexture, buffers, groupCountX, groupCountY);
    }
    if ((channelBindings.activeChannelMask & visibilityChannelBitMask(VisibilityChannelIdentifier::OpaqueFluid)) !=
            0U &&
        channelBindings.opaqueFluidVertexBuffer != nullptr && channelBindings.opaqueFluidIndexBuffer != nullptr) {
        const std::array<SDL_GPUBuffer*, 3U> buffers{resources.visibilityDepthBuffer,
                                                     channelBindings.opaqueFluidVertexBuffer,
                                                     channelBindings.opaqueFluidIndexBuffer};
        dispatchResolveChannel(computePass, pipelines.resolveOpaqueFluidPipeline, resources.visibilityPayloadTexture,
                               buffers, groupCountX, groupCountY);
    }
    if ((channelBindings.activeChannelMask &
         visibilityChannelBitMask(VisibilityChannelIdentifier::DynamicSurfaceVoxel)) != 0U &&
        drawRecordStorageBuffer != nullptr && uploadedDrawRecordCount > 0U &&
        channelBindings.dynamicVoxelRecordBuffer != nullptr && channelBindings.dynamicVoxelVertexBuffer != nullptr &&
        channelBindings.dynamicVoxelIndexBuffer != nullptr) {
        const std::array<SDL_GPUBuffer*, 5U> buffers{
            resources.visibilityDepthBuffer, drawRecordStorageBuffer, channelBindings.dynamicVoxelRecordBuffer,
            channelBindings.dynamicVoxelVertexBuffer, channelBindings.dynamicVoxelIndexBuffer};
        dispatchResolveChannel(computePass, pipelines.resolveDynamicVoxelPipeline, resources.visibilityPayloadTexture,
                               buffers, groupCountX, groupCountY);
    }
}

} // namespace derivean::render::visibilityBuffer::detail
