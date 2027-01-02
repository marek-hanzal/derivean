// Cohesive RAII GPU service (360 lines): owns portable 32-bit Visibility Buffer targets, shared Reversed-Z Hi-Z
// occlusion pyramid, analytical compute resolve dispatch, 32x32 TBDR SIMD tile classification, and deferred shading.
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "visibility-buffer/fn/HierarchicalDepthPyramidHelpers.hpp"
#include "visibility-buffer/fn/RecordVisibilityBufferPasses.hpp"

#include <array>
#include <chrono>
#include <cstring>

namespace derivean::render::visibilityBuffer {

VisibilityBufferRenderer::~VisibilityBufferRenderer() {
    release();
}

bool VisibilityBufferRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }
    pipelines_ = acquireVisibilityBufferPipelineSet(graphicsDevice);
    if (!pipelines_.isComplete() || !fallbackTextures_.create(device_)) {
        release();
        return false;
    }
    return true;
}

void VisibilityBufferRenderer::release() noexcept {
    detail::releaseVisibilityBufferResources(device_, resources_);
    detail::releaseHiZPyramidResources(device_, hiZResources_);
    fallbackTextures_.release(device_);
    device_ = nullptr;
    linearClampSampler_ = nearestClampSampler_ = nullptr;
    pipelines_ = {};
    lastVisibilityPassEncodeMilliseconds_ = lastResolvePassEncodeMilliseconds_ =
        lastDeferredShadingEncodeMilliseconds_ = 0.0;
    hasValidTileClassification_ = false;
}

void VisibilityBufferRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && fallbackTextures_.pendingInitialization) {
        fallbackTextures_.initialized = true;
    }
    fallbackTextures_.pendingInitialization = false;
    if (wasSubmitted && hiZResources_.hasPendingCommit) {
        hiZResources_.previousViewProjectionMatrix = hiZResources_.pendingViewProjectionMatrix;
        hiZResources_.previousEyeProjectedMeters = hiZResources_.pendingEyeProjectedMeters;
        hiZResources_.previousCameraLookUnit = hiZResources_.pendingCameraLookUnit;
        hiZResources_.previousFrameIdentity = hiZResources_.pendingFrameIdentity;
        hiZResources_.previousViewport = hiZResources_.pendingViewport;
        hiZResources_.hasValidPreviousFrame = true;
    }
    hiZResources_.hasPendingCommit = false;
}

bool VisibilityBufferRenderer::ensureResources(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                               const VisibilityBufferTransientOverrides& transientOverrides) noexcept {
    const bool alreadyAllocated = resources_.isAllocatedFor(widthPixels, heightPixels, transientOverrides);
    const bool visibilityReady = detail::ensureVisibilityBufferResourcesAllocated(device_, widthPixels, heightPixels,
                                                                                  resources_, transientOverrides);
    if (!alreadyAllocated) {
        hasValidTileClassification_ = false;
    }
    const bool hiZReady = visibilityReady && detail::ensureHiZPyramidResourcesAllocated(
                                                 device_, widthPixels, heightPixels, hiZResources_,
                                                 transientOverrides.hierarchicalDepthScratchBufferA,
                                                 transientOverrides.hierarchicalDepthScratchBufferB);
    return visibilityReady && hiZReady;
}

bool VisibilityBufferRenderer::ensureSurfelWinnerBuffer() noexcept {
    return detail::ensureVisibilitySurfelWinnerBufferAllocated(device_, resources_);
}

bool VisibilityBufferRenderer::initializeFallbackTexturesOnce(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (device_ == nullptr || commandBuffer == nullptr) {
        return false;
    }
    return fallbackTextures_.initializeOnce(device_, commandBuffer);
}

SDL_GPURenderPass* VisibilityBufferRenderer::beginVisibilityPassWithLoadOp(SDL_GPUCommandBuffer* commandBuffer,
                                                                           const std::optional<SDL_Rect>& viewport,
                                                                           SDL_GPULoadOp loadOperation) noexcept {
    if (device_ == nullptr || commandBuffer == nullptr || resources_.visibilityPayloadTexture == nullptr ||
        resources_.visibilityHardwareDepthTexture == nullptr) {
        return nullptr;
    }
    const SDL_GPUColorTargetInfo payloadTargetInformation{
        .texture = resources_.visibilityPayloadTexture,
        .clear_color = SDL_FColor{0.0f, 0.0f, 0.0f, 0.0f},
        .load_op = loadOperation,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = resources_.visibilityHardwareDepthTexture,
        .clear_depth = 0.0f,
        .load_op = loadOperation,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* renderPass =
        SDL_BeginGPURenderPass(commandBuffer, &payloadTargetInformation, 1U, &depthTargetInformation);
    if (renderPass == nullptr) {
        return nullptr;
    }
    if (viewport && viewport->w > 0 && viewport->h > 0) {
        const SDL_Rect& bounds = *viewport;
        const SDL_GPUViewport gpuViewport{static_cast<float>(bounds.x),
                                          static_cast<float>(bounds.y),
                                          static_cast<float>(bounds.w),
                                          static_cast<float>(bounds.h),
                                          0.0f,
                                          1.0f};
        SDL_SetGPUViewport(renderPass, &gpuViewport);
        SDL_SetGPUScissor(renderPass, &bounds);
    }
    return renderPass;
}

SDL_GPURenderPass* VisibilityBufferRenderer::beginVisibilityRenderPass(
    SDL_GPUCommandBuffer* commandBuffer, const std::optional<SDL_Rect>& viewport) noexcept {
    return beginVisibilityPassWithLoadOp(commandBuffer, viewport, SDL_GPU_LOADOP_CLEAR);
}

SDL_GPURenderPass* VisibilityBufferRenderer::beginVisibilityOverlayRenderPass(
    SDL_GPUCommandBuffer* commandBuffer, const std::optional<SDL_Rect>& viewport) noexcept {
    return beginVisibilityPassWithLoadOp(commandBuffer, viewport, SDL_GPU_LOADOP_LOAD);
}

bool VisibilityBufferRenderer::recordSyncVisibilityDepthPass(
    SDL_GPUCommandBuffer* commandBuffer, const VisibilityCameraFrameUniforms& cameraFrameUniforms) noexcept {
    if (device_ == nullptr || commandBuffer == nullptr || pipelines_.syncVisibilityDepthPipeline == nullptr ||
        resources_.visibilityHardwareDepthTexture == nullptr || resources_.visibilityDepthBuffer == nullptr) {
        return false;
    }
    const SDL_GPUStorageBufferReadWriteBinding depthWriteBinding{resources_.visibilityDepthBuffer, false, 0U, 0U, 0U};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &depthWriteBinding, 1U);
    if (computePass == nullptr) {
        return false;
    }
    const SDL_GPUTextureSamplerBinding hardwareDepthBinding{resources_.visibilityHardwareDepthTexture,
                                                            nearestClampSampler_};
    SDL_BindGPUComputePipeline(computePass, pipelines_.syncVisibilityDepthPipeline);
    SDL_BindGPUComputeSamplers(computePass, 0U, &hardwareDepthBinding, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_DispatchGPUCompute(computePass, detail::computeVisibilityGroupCount(resources_.widthPixels),
                           detail::computeVisibilityGroupCount(resources_.heightPixels), 1U);
    SDL_EndGPUComputePass(computePass);
    return true;
}

bool VisibilityBufferRenderer::recordBuildHiZPyramidPass(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    return detail::recordHiZPyramidBuildPasses(commandBuffer, resources_.visibilityDepthBuffer,
                                               pipelines_.buildHiZMultiMipPipeline, hiZResources_);
}

void VisibilityBufferRenderer::stageHiZFrameCommit(const glm::mat4& viewProjectionMatrix,
                                                   const glm::vec3& eyeProjectedMeters, const glm::vec3& cameraLookUnit,
                                                   const world::SurfaceFrameIdentity& frameIdentity,
                                                   const std::optional<SDL_Rect>& viewport) noexcept {
    hiZResources_.pendingViewProjectionMatrix = viewProjectionMatrix;
    hiZResources_.pendingEyeProjectedMeters = eyeProjectedMeters;
    hiZResources_.pendingCameraLookUnit = cameraLookUnit;
    hiZResources_.pendingFrameIdentity = frameIdentity;
    hiZResources_.pendingViewport = viewport;
    hiZResources_.hasPendingCommit = true;
}

void VisibilityBufferRenderer::invalidateHiZHistory() noexcept {
    hiZResources_.hasValidPreviousFrame = false;
    hiZResources_.hasPendingCommit = false;
}

bool VisibilityBufferRenderer::hasValidPreviousHiZ(const world::SurfaceFrameIdentity& currentFrameIdentity,
                                                   const glm::vec3& currentEyeProjectedMeters,
                                                   const glm::vec3& currentCameraLookUnit,
                                                   const std::optional<SDL_Rect>& currentViewport,
                                                   std::uint32_t targetWidthPixels,
                                                   std::uint32_t targetHeightPixels) const noexcept {
    return detail::isPreviousHiZReusableForCamera(hiZResources_, currentFrameIdentity, currentEyeProjectedMeters,
                                                  currentCameraLookUnit, currentViewport, targetWidthPixels,
                                                  targetHeightPixels);
}

bool VisibilityBufferRenderer::recordResolveVisibilitySurfacePass(
    SDL_GPUCommandBuffer* commandBuffer, const VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const VisibilityChannelBindings& channelBindings,
    bool classifyDeferredTiles) noexcept {
    lastResolvePassEncodeMilliseconds_ = 0.0;
    if (device_ == nullptr || commandBuffer == nullptr || resources_.visibilityPayloadTexture == nullptr ||
        resources_.visibilityDepthBuffer == nullptr || resources_.resolvedSurfaceBuffer == nullptr) {
        return false;
    }
    if (channelBindings.activeChannelMask == 0U) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    // Always bind persistent resolvedSurfaceBuffer with cycle = false so Channel 6 (Sparse SDF) pre-resolved samples
    // and persistent GPU memory invariants remain strictly preserved.
    const SDL_GPUStorageBufferReadWriteBinding resolvedWriteBinding{resources_.resolvedSurfaceBuffer, false, 0U, 0U,
                                                                    0U};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &resolvedWriteBinding, 1U);
    if (computePass == nullptr) {
        return false;
    }
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    const std::uint32_t groupCountX =
        detail::computeVisibilityGroupCount(cameraFrameUniforms.viewportExtentAndReserved.x);
    const std::uint32_t groupCountY =
        detail::computeVisibilityGroupCount(cameraFrameUniforms.viewportExtentAndReserved.y);
    detail::dispatchActiveVisibilityChannelResolves(commandBuffer, computePass, pipelines_, resources_,
                                                    fallbackTextures_, linearClampSampler_, channelBindings,
                                                    groupCountX, groupCountY);
    SDL_EndGPUComputePass(computePass);
    hasValidTileClassification_ = classifyDeferredTiles && detail::recordDeferredTileClassificationComputePass(
                                                               commandBuffer, pipelines_, resources_, fallbackTextures_,
                                                               cameraFrameUniforms, surfaceUniforms, nullptr);
    lastResolvePassEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool VisibilityBufferRenderer::recordClassifyDeferredShadingTilesPass(
    SDL_GPUCommandBuffer* commandBuffer, const VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer) noexcept {
    hasValidTileClassification_ = detail::recordDeferredTileClassificationComputePass(
        commandBuffer, pipelines_, resources_, fallbackTextures_, cameraFrameUniforms, surfaceUniforms,
        virtualTerrainTexturingRenderer);
    return hasValidTileClassification_;
}

void VisibilityBufferRenderer::recordDeferredSurfaceShadingDraw(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
    const VisibilityCameraFrameUniforms& cameraFrameUniforms, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const DeferredSurfaceShadingBindings& bindings, bool useLinearHdrPipeline, bool useFastFroxelPipeline,
    bool useTileClassification) const noexcept {
    lastDeferredShadingEncodeMilliseconds_ = 0.0;
    if (renderPass == nullptr || commandBuffer == nullptr || resources_.visibilityDepthBuffer == nullptr ||
        resources_.resolvedSurfaceBuffer == nullptr) {
        return;
    }
    const bool useClayFastPipeline = useFastFroxelPipeline && (surfaceUniforms.regionalGeometry.w != 0U);
    const bool tilePathAvailable = useTileClassification && hasValidTileClassification_ && useLinearHdrPipeline &&
                                   useFastFroxelPipeline && resources_.deferredTileIndirectDrawBuffer != nullptr &&
                                   resources_.deferredClassifiedTileRecordsBuffer != nullptr &&
                                   resources_.deferredTileCapacityPerBin > 0U;
    SDL_GPUGraphicsPipeline* fullscreenPipeline =
        useClayFastPipeline
            ? (useLinearHdrPipeline ? pipelines_.deferredShadingClayHdrPipeline
                                    : pipelines_.deferredShadingClaySdrPipeline)
            : (useFastFroxelPipeline ? (useLinearHdrPipeline ? pipelines_.deferredShadingFastFroxelHdrPipeline
                                                             : pipelines_.deferredShadingFastFroxelSdrPipeline)
                                     : (useLinearHdrPipeline ? pipelines_.deferredShadingFullHdrPipeline
                                                             : pipelines_.deferredShadingFullSdrPipeline));
    if (!tilePathAvailable && fullscreenPipeline == nullptr) {
        return;
    }
    const auto started = std::chrono::steady_clock::now();
    detail::bindDeferredShadingSamplers(renderPass, bindings.surfaceClipmap, bindings.volumetricCloudNoise,
                                        bindings.atmosphereLookupTextures, bindings.sparseSignedDistanceRenderer,
                                        bindings.proceduralPbrTextureCache, bindings.virtualShadowMapRenderer,
                                        bindings.contactShadowsRenderer, bindings.visibilityBitmaskOcclusionRenderer,
                                        bindings.virtualTerrainTexturingRenderer, bindings.radianceCascadesRenderer,
                                        fallbackTextures_, linearClampSampler_, nearestClampSampler_);
    SDL_GPUBuffer* sparseSdfGridStateBuffer =
        (bindings.sparseSignedDistanceRenderer != nullptr &&
         bindings.sparseSignedDistanceRenderer->isActiveForCurrentFrame() &&
         bindings.sparseSignedDistanceRenderer->gridStateStorageBuffer() != nullptr)
            ? bindings.sparseSignedDistanceRenderer->gridStateStorageBuffer()
            : fallbackTextures_.fallbackSparseSdfGridStateBuffer;
    SDL_GPUBuffer* virtualShadowPageTableBuffer =
        (bindings.virtualShadowMapRenderer != nullptr && bindings.virtualShadowMapRenderer->isActiveForCurrentFrame() &&
         bindings.virtualShadowMapRenderer->virtualPageTableBuffer() != nullptr)
            ? bindings.virtualShadowMapRenderer->virtualPageTableBuffer()
            : fallbackTextures_.fallbackVirtualShadowPageTableBuffer;
    const bool virtualTerrainActive = bindings.virtualTerrainTexturingRenderer != nullptr &&
                                      bindings.virtualTerrainTexturingRenderer->isActiveForCurrentFrame() &&
                                      bindings.virtualTerrainTexturingRenderer->stateStorageBuffer() != nullptr &&
                                      bindings.virtualTerrainTexturingRenderer->virtualPageTableBuffer() != nullptr;
    SDL_GPUBuffer* virtualTerrainStateBuffer = virtualTerrainActive
                                                   ? bindings.virtualTerrainTexturingRenderer->stateStorageBuffer()
                                                   : fallbackTextures_.fallbackVirtualTerrainStateBuffer;
    SDL_GPUBuffer* virtualTerrainPageTableBuffer =
        virtualTerrainActive ? bindings.virtualTerrainTexturingRenderer->virtualPageTableBuffer()
                             : fallbackTextures_.fallbackVirtualTerrainPageTableBuffer;
    const std::array<SDL_GPUBuffer*, 6U> fragmentStorageBuffers{
        resources_.visibilityDepthBuffer, resources_.resolvedSurfaceBuffer, sparseSdfGridStateBuffer,
        virtualShadowPageTableBuffer,     virtualTerrainStateBuffer,        virtualTerrainPageTableBuffer,
    };
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, fragmentStorageBuffers.data(), 6U);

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

    if (tilePathAvailable) {
        SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &resources_.deferredClassifiedTileRecordsBuffer, 1U);
        const std::uint32_t capacity = resources_.deferredTileCapacityPerBin;
        SDL_GPUBuffer* indirectBuffer = resources_.deferredTileIndirectDrawBuffer;
        const bool proceduralPbrCacheReady = resolvedProceduralPbr.cacheStatusAndCounts.x != 0U;
        if (useClayFastPipeline) {
            detail::recordClassifiedDeferredTileBinDraw(renderPass, commandBuffer,
                                                        pipelines_.deferredTileClayHdrPipeline, indirectBuffer,
                                                        deferredTileBinGeneral, capacity, true);
        } else if (useFastFroxelPipeline && proceduralPbrCacheReady) {
            detail::recordClassifiedDeferredTileBinDraw(
                renderPass, commandBuffer, pipelines_.deferredTileFastVirtualTerrainHdrPipeline, indirectBuffer,
                deferredTileBinFastVirtualTerrain, capacity, true);
            detail::recordClassifiedDeferredTileBinDraw(renderPass, commandBuffer,
                                                        pipelines_.deferredTileFastDrySingleHdrPipeline, indirectBuffer,
                                                        deferredTileBinFastDrySingleHorizontal, capacity, true);
            detail::recordClassifiedDeferredTileBinDraw(renderPass, commandBuffer,
                                                        pipelines_.deferredTileFastDryDualHdrPipeline, indirectBuffer,
                                                        deferredTileBinFastDryDualHorizontal, capacity, true);
            detail::recordClassifiedDeferredTileBinDraw(renderPass, commandBuffer,
                                                        pipelines_.deferredTileFastWetSingleHdrPipeline, indirectBuffer,
                                                        deferredTileBinFastWetSingleHorizontal, capacity, true);
            detail::recordClassifiedDeferredTileBinDraw(
                renderPass, commandBuffer, pipelines_.deferredTileFastDryTriplanarHdrPipeline, indirectBuffer,
                deferredTileBinFastDryTriplanar, capacity, true);
            detail::recordClassifiedDeferredTileBinDraw(renderPass, commandBuffer,
                                                        pipelines_.deferredTileGeneralFastFroxelHdrPipeline,
                                                        indirectBuffer, deferredTileBinGeneral, capacity, true);
        } else {
            for (std::uint32_t binIndex = 0U; binIndex < deferredTileBinCount; ++binIndex) {
                detail::recordClassifiedDeferredTileBinDraw(renderPass, commandBuffer,
                                                            pipelines_.deferredTileGeneralFastFroxelHdrPipeline,
                                                            indirectBuffer, binIndex, capacity, binIndex == 0U);
            }
        }
    } else {
        SDL_BindGPUGraphicsPipeline(renderPass, fullscreenPipeline);
        device::drawGpuPrimitives(renderPass, 3U, 1U, 0U, 0U);
    }
    lastDeferredShadingEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
}

} // namespace derivean::render::visibilityBuffer
