// Cohesive Visibility Buffer pass-recording helpers (460 lines): sampler bindings, multi-channel compute resolve
// dispatch, 32x32 SIMD wave/subgroup tile classification compute dispatch, and indirect tile-bin draw helpers.
#pragma once

#include "aurora-airglow/service/AuroraAirglowRenderer.hpp"
#include "contact-shadows/service/ContactShadowsRenderer.hpp"
#include "device/fn/GpuCommandCounters.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "procedural-pbr-cache/service/ProceduralPbrTextureCache.hpp"
#include "radiance-cascades/service/RadianceCascadesRenderer.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "virtual-shadow-maps/service/VirtualShadowMapRenderer.hpp"
#include "virtual-terrain-texturing/service/VirtualTerrainTexturingRenderer.hpp"
#include "visibility-bitmask-occlusion/service/VisibilityBitmaskOcclusionRenderer.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "visibility-buffer/fn/AcquireVisibilityBufferPipelines.hpp"
#include "visibility-buffer/fn/VisibilityBufferResourceHelpers.hpp"
#include "visibility-buffer/schema/DeferredSurfaceShadingBindings.hpp"
#include "visibility-buffer/schema/VariableRateShadingClassificationInputs.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"
#include "volumetric-shadows/service/VolumetricShadowMapRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::visibilityBuffer::detail {

[[nodiscard]] constexpr std::uint32_t computeVisibilityGroupCount(std::uint32_t extentPixels) noexcept {
    return (extentPixels + visibilityComputeThreadGroupSize - 1U) / visibilityComputeThreadGroupSize;
}

inline void bindDeferredShadingSamplers(
    SDL_GPURenderPass* renderPass, const world::SurfaceLightingClipmap* surfaceClipmap,
    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const world::AtmosphereLookupTextures* atmosphereLookupTextures,
    const proceduralPbrCache::ProceduralPbrTextureCache* proceduralPbrTextureCache,
    const virtualShadowMaps::VirtualShadowMapRenderer* virtualShadowMapRenderer,
    const contactShadows::ContactShadowsRenderer* contactShadowsRenderer,
    const visibilityBitmaskOcclusion::VisibilityBitmaskOcclusionRenderer* visibilityBitmaskOcclusionRenderer,
    const virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer,
    const radianceCascades::RadianceCascadesRenderer* radianceCascadesRenderer,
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
    if (proceduralPbrTextureCache != nullptr && proceduralPbrTextureCache->isInitialized()) {
        proceduralPbrTextureCache->bindFragmentSamplers(renderPass, 8U);
    } else {
        const std::array<SDL_GPUTextureSamplerBinding, 2U> fallbackProceduralPbr{{
            {fallbacks.fallbackTexture2dArray, linearClampSampler},
            {fallbacks.fallbackTexture2dArray, linearClampSampler},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 8U, fallbackProceduralPbr.data(), 2U);
    }
    SDL_GPUTexture* virtualShadowAtlasTexture =
        (virtualShadowMapRenderer != nullptr && virtualShadowMapRenderer->isActiveForCurrentFrame() &&
         virtualShadowMapRenderer->physicalPagePoolTexture() != nullptr)
            ? virtualShadowMapRenderer->physicalPagePoolTexture()
            : fallbacks.fallbackShadowDepthTexture2d;
    SDL_GPUTexture* contactShadowTexture =
        (contactShadowsRenderer != nullptr && contactShadowsRenderer->outputTexture() != nullptr)
            ? contactShadowsRenderer->outputTexture()
            : fallbacks.fallbackColorTexture2d;
    SDL_GPUTexture* visibilityBitmaskOcclusionTexture = (visibilityBitmaskOcclusionRenderer != nullptr &&
                                                         visibilityBitmaskOcclusionRenderer->outputTexture() != nullptr)
                                                            ? visibilityBitmaskOcclusionRenderer->outputTexture()
                                                            : fallbacks.fallbackColorTexture2d;
    const bool virtualTerrainReady = virtualTerrainTexturingRenderer != nullptr &&
                                     virtualTerrainTexturingRenderer->isActiveForCurrentFrame() &&
                                     virtualTerrainTexturingRenderer->albedoRoughnessAtlasTexture() != nullptr &&
                                     virtualTerrainTexturingRenderer->normalDetailAtlasTexture() != nullptr;
    SDL_GPUTexture* virtualTerrainAlbedoRoughnessAtlas =
        virtualTerrainReady ? virtualTerrainTexturingRenderer->albedoRoughnessAtlasTexture()
                            : fallbacks.fallbackColorTexture2d;
    SDL_GPUTexture* virtualTerrainNormalDetailAtlas = virtualTerrainReady
                                                          ? virtualTerrainTexturingRenderer->normalDetailAtlasTexture()
                                                          : fallbacks.fallbackColorTexture2d;
    SDL_GPUTexture* radianceCascadesIndirectTexture =
        (radianceCascadesRenderer != nullptr && radianceCascadesRenderer->outputTexture() != nullptr)
            ? radianceCascadesRenderer->outputTexture()
            : fallbacks.fallbackColorTexture2d;
    const std::array<SDL_GPUTextureSamplerBinding, 6U> shadowContactOcclusionVirtualTerrainAndRadianceBindings{{
        {virtualShadowAtlasTexture, nearestClampSampler},
        {contactShadowTexture, linearClampSampler},
        {visibilityBitmaskOcclusionTexture, linearClampSampler},
        {virtualTerrainAlbedoRoughnessAtlas, linearClampSampler},
        {virtualTerrainNormalDetailAtlas, linearClampSampler},
        {radianceCascadesIndirectTexture, linearClampSampler},
    }};
    SDL_BindGPUFragmentSamplers(renderPass, 10U, shadowContactOcclusionVirtualTerrainAndRadianceBindings.data(), 6U);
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
    SDL_GPUSampler* linearClampSampler, const VisibilityChannelBindings& channelBindings, std::uint32_t groupCountX,
    std::uint32_t groupCountY) noexcept {
    if ((channelBindings.activeChannelMask &
         visibilityChannelBitMask(VisibilityChannelIdentifier::GpuTerrainMeshlet)) != 0U &&
        channelBindings.gpuTerrainMeshletVertexBuffer != nullptr &&
        channelBindings.gpuTerrainMeshletQuantizationBoundsBuffer != nullptr &&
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
        const std::array<SDL_GPUBuffer*, 7U> buffers{
            resources.visibilityDepthBuffer,
            channelBindings.gpuTerrainMeshletVertexBuffer,
            channelBindings.gpuTerrainMeshletIndexBuffer,
            channelBindings.columnContextClipmapBuffer,
            channelBindings.stackRecipesBuffer,
            channelBindings.stratigraphyRecordsBuffer,
            channelBindings.gpuTerrainMeshletQuantizationBoundsBuffer,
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
        channelBindings.dynamicVoxelRecordBuffer != nullptr && channelBindings.dynamicVoxelVertexBuffer != nullptr &&
        channelBindings.dynamicVoxelIndexBuffer != nullptr) {
        const std::array<SDL_GPUBuffer*, 4U> buffers{
            resources.visibilityDepthBuffer, channelBindings.dynamicVoxelRecordBuffer,
            channelBindings.dynamicVoxelVertexBuffer, channelBindings.dynamicVoxelIndexBuffer};
        dispatchResolveChannel(computePass, pipelines.resolveDynamicVoxelPipeline, resources.visibilityPayloadTexture,
                               buffers, groupCountX, groupCountY);
    }
}

struct alignas(16) DeferredTileClassificationUniforms {
    glm::uvec4 dimensionsAndCapacity{0U, 0U, 0U, 0U};
    glm::mat4 previousUnjitteredViewProjection{1.0f};
    glm::vec4 cameraDisplacementAndFoveaRadius{0.0f, 0.0f, 0.0f, variableRateShadingDefaultFoveaNormalizedRadius};
    glm::vec4 variableRateThresholdsAndJitter{variableRateShadingDefaultMotionThresholdPixels,
                                              variableRateShadingDefaultFogTransmittanceThreshold, 0.0f, 0.0f};
    world::AtmosphereLookupSamplingUniforms atmosphereLookup{};
};

static_assert(sizeof(DeferredTileClassificationUniforms) == 160U);
static_assert(alignof(DeferredTileClassificationUniforms) == 16U);

struct alignas(16) DeferredTileDispatchUniforms {
    std::uint32_t tileListBaseOffset = 0U;
    std::uint32_t tileSizePixels = deferredShadingTileSizePixels;
    std::uint32_t coarseHalfResolutionMode = 0U;
    std::uint32_t reservedPaddingOne = 0U;
};

[[nodiscard]] inline bool bindDeferredShadingCommonResources(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
    const VisibilityCameraFrameUniforms& cameraFrameUniforms, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const DeferredSurfaceShadingBindings& bindings, const VisibilityBufferResources& resources,
    const VisibilityFallbackTextures& fallbacks, SDL_GPUSampler* linearClampSampler,
    SDL_GPUSampler* nearestClampSampler) noexcept {
    bindDeferredShadingSamplers(renderPass, bindings.surfaceClipmap, bindings.volumetricCloudNoise,
                                bindings.atmosphereLookupTextures, bindings.proceduralPbrTextureCache,
                                bindings.virtualShadowMapRenderer, bindings.contactShadowsRenderer,
                                bindings.visibilityBitmaskOcclusionRenderer, bindings.virtualTerrainTexturingRenderer,
                                bindings.radianceCascadesRenderer, fallbacks, linearClampSampler, nearestClampSampler);
    SDL_GPUBuffer* sparseSdfGridStateBuffer =
        (bindings.sparseSignedDistanceRenderer != nullptr &&
         bindings.sparseSignedDistanceRenderer->isActiveForCurrentFrame() &&
         bindings.sparseSignedDistanceRenderer->gridStateStorageBuffer() != nullptr)
            ? bindings.sparseSignedDistanceRenderer->gridStateStorageBuffer()
            : fallbacks.fallbackSparseSdfGridStateBuffer;
    SDL_GPUBuffer* virtualShadowPageTableBuffer =
        (bindings.virtualShadowMapRenderer != nullptr && bindings.virtualShadowMapRenderer->isActiveForCurrentFrame() &&
         bindings.virtualShadowMapRenderer->virtualPageTableBuffer() != nullptr)
            ? bindings.virtualShadowMapRenderer->virtualPageTableBuffer()
            : fallbacks.fallbackVirtualShadowPageTableBuffer;
    const bool virtualTerrainActive = bindings.virtualTerrainTexturingRenderer != nullptr &&
                                      bindings.virtualTerrainTexturingRenderer->isActiveForCurrentFrame() &&
                                      bindings.virtualTerrainTexturingRenderer->stateStorageBuffer() != nullptr &&
                                      bindings.virtualTerrainTexturingRenderer->virtualPageTableBuffer() != nullptr;
    SDL_GPUBuffer* virtualTerrainStateBuffer = virtualTerrainActive
                                                   ? bindings.virtualTerrainTexturingRenderer->stateStorageBuffer()
                                                   : fallbacks.fallbackVirtualTerrainStateBuffer;
    SDL_GPUBuffer* virtualTerrainPageTableBuffer =
        virtualTerrainActive ? bindings.virtualTerrainTexturingRenderer->virtualPageTableBuffer()
                             : fallbacks.fallbackVirtualTerrainPageTableBuffer;
    SDL_GPUBuffer* auroraIrradianceBuffer =
        (bindings.auroraAirglowRenderer != nullptr &&
         bindings.auroraAirglowRenderer->ambientIrradianceLobesBufferOrFallback() != nullptr)
            ? bindings.auroraAirglowRenderer->ambientIrradianceLobesBufferOrFallback()
            : fallbacks.fallbackAuroraIrradianceBuffer;
    SDL_GPUBuffer* volumetricBeerShadowBuffer =
        (bindings.volumetricShadowMapRenderer != nullptr &&
         bindings.volumetricShadowMapRenderer->shadowMapStorageBuffer() != nullptr)
            ? bindings.volumetricShadowMapRenderer->shadowMapStorageBuffer()
            : fallbacks.fallbackVolumetricBeerShadowBuffer;
    const std::array<SDL_GPUBuffer*, 8U> fragmentStorageBuffers{
        resources.visibilityDepthBuffer, resources.resolvedSurfaceBuffer, sparseSdfGridStateBuffer,
        virtualShadowPageTableBuffer,    virtualTerrainStateBuffer,       virtualTerrainPageTableBuffer,
        auroraIrradianceBuffer,          volumetricBeerShadowBuffer,
    };
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, fragmentStorageBuffers.data(), 8U);

    const world::AtmosphereLookupSamplingUniforms resolvedLookup = bindings.atmosphereLookupUniforms != nullptr
                                                                       ? *bindings.atmosphereLookupUniforms
                                                                       : world::AtmosphereLookupSamplingUniforms{};
    const proceduralPbrCache::ProceduralPbrCacheUniforms resolvedProceduralPbr =
        bindings.proceduralPbrTextureCache != nullptr ? bindings.proceduralPbrTextureCache->cacheUniforms()
                                                      : proceduralPbrCache::ProceduralPbrCacheUniforms{};
    const virtualShadowMaps::VirtualShadowMapUniforms resolvedVirtualShadow =
        (bindings.virtualShadowMapRenderer != nullptr && bindings.virtualShadowMapRenderer->isActiveForCurrentFrame())
            ? bindings.virtualShadowMapRenderer->currentUniforms()
            : virtualShadowMaps::VirtualShadowMapUniforms{};
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookup, sizeof(resolvedLookup));
    SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &resolvedProceduralPbr, sizeof(resolvedProceduralPbr));
    SDL_PushGPUFragmentUniformData(commandBuffer, 3U, &resolvedVirtualShadow, sizeof(resolvedVirtualShadow));
    return resolvedProceduralPbr.cacheStatusAndCounts.x != 0U;
}

inline void dispatchResetDeferredTileClassificationIntoComputePass(
    SDL_GPUComputePass* computePass, const VisibilityBufferPipelineSet& pipelines) noexcept {
    if (computePass == nullptr || pipelines.resetDeferredTileClassificationPipeline == nullptr) {
        return;
    }
    SDL_BindGPUComputePipeline(computePass, pipelines.resetDeferredTileClassificationPipeline);
    SDL_DispatchGPUCompute(computePass, 1U, 1U, 1U);
}

inline void dispatchClassifyDeferredShadingTilesIntoComputePass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePass* computePass, const VisibilityBufferPipelineSet& pipelines,
    const VisibilityBufferResources& resources, const VisibilityFallbackTextures& fallbacks,
    SDL_GPUSampler* linearClampSampler, const VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer,
    const VariableRateShadingClassificationInputs& variableRateInputs) noexcept {
    const std::uint32_t viewportWidthPixels = cameraFrameUniforms.viewportExtentAndReserved.x > 0U
                                                  ? cameraFrameUniforms.viewportExtentAndReserved.x
                                                  : resources.widthPixels;
    const std::uint32_t viewportHeightPixels = cameraFrameUniforms.viewportExtentAndReserved.y > 0U
                                                   ? cameraFrameUniforms.viewportExtentAndReserved.y
                                                   : resources.heightPixels;
    const std::uint32_t tileGridWidth =
        (viewportWidthPixels + deferredShadingTileSizePixels - 1U) / deferredShadingTileSizePixels;
    const std::uint32_t tileGridHeight =
        (viewportHeightPixels + deferredShadingTileSizePixels - 1U) / deferredShadingTileSizePixels;
    const bool aerialLookupActive = variableRateInputs.aerialPerspectiveOpticalDepthTexture != nullptr &&
                                    variableRateInputs.atmosphereLookupUniforms.aerialRangeAndLookupFlags.z > 0.5f;
    const bool contactShadowsActive = variableRateInputs.contactShadowBentNormalTexture != nullptr;
    const std::uint32_t classificationFlags = (variableRateInputs.enableVariableRateShading ? 1U : 0U) |
                                              (variableRateInputs.hasValidPreviousCamera ? 2U : 0U) |
                                              (aerialLookupActive ? 4U : 0U) | (contactShadowsActive ? 8U : 0U);
    const DeferredTileClassificationUniforms classificationUniforms{
        .dimensionsAndCapacity = {resources.deferredTileCapacityPerBin, tileGridWidth, tileGridHeight,
                                  classificationFlags},
        .previousUnjitteredViewProjection = variableRateInputs.previousUnjitteredViewProjection,
        .cameraDisplacementAndFoveaRadius = {variableRateInputs.cameraDisplacementProjectedMeters,
                                             variableRateInputs.foveaNormalizedRadius},
        .variableRateThresholdsAndJitter = {variableRateInputs.motionThresholdPixels,
                                            variableRateInputs.fogTransmittanceThreshold,
                                            variableRateInputs.currentJitterViewportCoordinates.x,
                                            variableRateInputs.currentJitterViewportCoordinates.y},
        .atmosphereLookup = variableRateInputs.atmosphereLookupUniforms,
    };
    const bool virtualTerrainActive = virtualTerrainTexturingRenderer != nullptr &&
                                      virtualTerrainTexturingRenderer->isActiveForCurrentFrame() &&
                                      virtualTerrainTexturingRenderer->stateStorageBuffer() != nullptr &&
                                      virtualTerrainTexturingRenderer->virtualPageTableBuffer() != nullptr;
    SDL_GPUBuffer* virtualTerrainStateBuffer = virtualTerrainActive
                                                   ? virtualTerrainTexturingRenderer->stateStorageBuffer()
                                                   : fallbacks.fallbackVirtualTerrainStateBuffer;
    SDL_GPUBuffer* virtualTerrainPageTableBuffer = virtualTerrainActive
                                                       ? virtualTerrainTexturingRenderer->virtualPageTableBuffer()
                                                       : fallbacks.fallbackVirtualTerrainPageTableBuffer;
    const std::array<SDL_GPUTextureSamplerBinding, 2U> classifierSamplers{{
        {aerialLookupActive ? variableRateInputs.aerialPerspectiveOpticalDepthTexture : fallbacks.fallbackTexture3d,
         linearClampSampler},
        {contactShadowsActive ? variableRateInputs.contactShadowBentNormalTexture : fallbacks.fallbackColorTexture2d,
         linearClampSampler},
    }};
    const std::array<SDL_GPUBuffer*, 4U> readOnlyBuffers{
        resources.visibilityDepthBuffer,
        resources.resolvedSurfaceBuffer,
        virtualTerrainStateBuffer,
        virtualTerrainPageTableBuffer,
    };
    SDL_BindGPUComputePipeline(computePass, pipelines.classifyDeferredShadingTilesPipeline);
    SDL_BindGPUComputeSamplers(computePass, 0U, classifierSamplers.data(), 2U);
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, readOnlyBuffers.data(), 4U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &classificationUniforms, sizeof(classificationUniforms));
    SDL_DispatchGPUCompute(computePass, tileGridWidth, tileGridHeight, 1U);
}

inline void recordDeferredTileTelemetryCopyPass(SDL_GPUCommandBuffer* commandBuffer,
                                                const VisibilityBufferResources& resources,
                                                bool captureTelemetryCounters) noexcept {
    if (captureTelemetryCounters && resources.vrsTelemetrySnapshotBuffer != nullptr &&
        resources.deferredTileIndirectDrawBuffer != nullptr) {
        if (SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer); copyPass != nullptr) {
            constexpr std::uint32_t snapshotByteSize = deferredTileBinCount * deferredIndirectDrawCommandByteSize;
            const SDL_GPUBufferLocation sourceLocation{resources.deferredTileIndirectDrawBuffer, 0U};
            const SDL_GPUBufferLocation destinationLocation{resources.vrsTelemetrySnapshotBuffer, 0U};
            SDL_CopyGPUBufferToBuffer(copyPass, &sourceLocation, &destinationLocation, snapshotByteSize, false);
            SDL_EndGPUCopyPass(copyPass);
        }
    }
}

[[nodiscard]] inline bool recordDeferredTileClassificationComputePass(
    SDL_GPUCommandBuffer* commandBuffer, const VisibilityBufferPipelineSet& pipelines,
    const VisibilityBufferResources& resources, const VisibilityFallbackTextures& fallbacks,
    SDL_GPUSampler* linearClampSampler, const VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer,
    const VariableRateShadingClassificationInputs& variableRateInputs) noexcept {
    if (commandBuffer == nullptr || pipelines.resetDeferredTileClassificationPipeline == nullptr ||
        pipelines.classifyDeferredShadingTilesPipeline == nullptr || resources.visibilityDepthBuffer == nullptr ||
        resources.resolvedSurfaceBuffer == nullptr || resources.deferredTileIndirectDrawBuffer == nullptr ||
        resources.deferredClassifiedTileRecordsBuffer == nullptr || resources.deferredTileCapacityPerBin == 0U ||
        fallbacks.fallbackVirtualTerrainStateBuffer == nullptr ||
        fallbacks.fallbackVirtualTerrainPageTableBuffer == nullptr || fallbacks.fallbackTexture3d == nullptr ||
        fallbacks.fallbackColorTexture2d == nullptr || linearClampSampler == nullptr) {
        return false;
    }

    const SDL_GPUStorageBufferReadWriteBinding resetIndirectBinding{resources.deferredTileIndirectDrawBuffer, false, 0U,
                                                                    0U, 0U};
    SDL_GPUComputePass* resetPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &resetIndirectBinding, 1U);
    if (resetPass == nullptr) {
        return false;
    }
    dispatchResetDeferredTileClassificationIntoComputePass(resetPass, pipelines);
    SDL_EndGPUComputePass(resetPass);

    const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> classifyWriteBindings{{
        {resources.deferredTileIndirectDrawBuffer, false, 0U, 0U, 0U},
        {resources.deferredClassifiedTileRecordsBuffer, false, 0U, 0U, 0U},
    }};
    SDL_GPUComputePass* classifyPass =
        SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, classifyWriteBindings.data(), 2U);
    if (classifyPass == nullptr) {
        return false;
    }
    dispatchClassifyDeferredShadingTilesIntoComputePass(commandBuffer, classifyPass, pipelines, resources, fallbacks,
                                                        linearClampSampler, cameraFrameUniforms, surfaceUniforms,
                                                        virtualTerrainTexturingRenderer, variableRateInputs);
    SDL_EndGPUComputePass(classifyPass);

    recordDeferredTileTelemetryCopyPass(commandBuffer, resources, variableRateInputs.captureTelemetryCounters);
    return true;
}

inline void recordClassifiedDeferredTileBinDraw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                                SDL_GPUGraphicsPipeline* pipeline, SDL_GPUBuffer* indirectDrawBuffer,
                                                std::uint32_t binIndex, std::uint32_t tileCapacityPerBin,
                                                bool bindPipeline, bool coarseHalfResolutionMode = false) noexcept {
    if (bindPipeline) {
        SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    }
    const DeferredTileDispatchUniforms dispatchUniforms{
        .tileListBaseOffset = binIndex * tileCapacityPerBin,
        .tileSizePixels = deferredShadingTileSizePixels,
        .coarseHalfResolutionMode = coarseHalfResolutionMode ? 1U : 0U,
    };
    SDL_PushGPUVertexUniformData(commandBuffer, 1U, &dispatchUniforms, sizeof(dispatchUniforms));
    device::drawGpuPrimitivesIndirect(renderPass, indirectDrawBuffer, binIndex * deferredIndirectDrawCommandByteSize,
                                      1U);
}

} // namespace derivean::render::visibilityBuffer::detail
