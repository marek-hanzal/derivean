// Cohesive RAII GPU service (575 lines): owns portable 32-bit Visibility Buffer targets, shared Reversed-Z Hi-Z
// occlusion pyramid, analytical compute resolve dispatch, 32x32 TBDR SIMD tile classification with Motion- & Fog-Guided
// 2x2 Variable Rate Shading (VRS), half-resolution coarse VRS shading pass, and full-resolution deferred shading.
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "visibility-buffer/fn/HierarchicalDepthPyramidHelpers.hpp"
#include "visibility-buffer/fn/RecordVisibilityBufferPasses.hpp"
#include "visibility-buffer/fn/VisibilityVariableRateTelemetryHelpers.hpp"

#include <algorithm>
#include <array>
#include <chrono>

namespace derivean::render::visibilityBuffer {

VisibilityBufferRenderer::~VisibilityBufferRenderer() {
    release();
}

bool VisibilityBufferRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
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
    previousCameraHistory_ = {};
    variableRateTelemetry_ = {};
    nextVariableRateTelemetrySlotIndex_ = 0U;
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    linearClampSampler_ = nearestClampSampler_ = nullptr;
    pipelines_ = {};
    lastVisibilityPassEncodeMilliseconds_ = lastResolvePassEncodeMilliseconds_ =
        lastDeferredShadingEncodeMilliseconds_ = 0.0;
    hasValidTileClassification_ = false;
    hasPreparedCoarseVrsPass_ = false;
    hasPendingVariableRateTelemetrySnapshot_ = false;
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
    if (wasSubmitted && previousCameraHistory_.hasPendingCommit) {
        previousCameraHistory_.previousUnjitteredViewProjection =
            previousCameraHistory_.pendingUnjitteredViewProjection;
        previousCameraHistory_.previousEyeProjectedMeters = previousCameraHistory_.pendingEyeProjectedMeters;
        previousCameraHistory_.previousCameraLookUnit = previousCameraHistory_.pendingCameraLookUnit;
        previousCameraHistory_.previousFrameIdentity = previousCameraHistory_.pendingFrameIdentity;
        previousCameraHistory_.hasValidPreviousFrame = true;
    }
    previousCameraHistory_.hasPendingCommit = false;
    if (wasSubmitted && hasPendingVariableRateTelemetrySnapshot_) {
        detail::enqueueVariableRateTelemetryReadback(device_, resources_, nextVariableRateTelemetrySlotIndex_,
                                                     variableRateTelemetry_);
    }
    hasPendingVariableRateTelemetrySnapshot_ = false;
}

void VisibilityBufferRenderer::pollCompletedReadbacks() noexcept {
    detail::pollVariableRateTelemetryReadbacks(device_, resources_, variableRateTelemetry_);
}

VariableRateShadingTelemetry VisibilityBufferRenderer::readbackVariableRateShadingTelemetrySynchronously() noexcept {
    detail::waitAllVariableRateTelemetryReadbacks(device_, resources_, variableRateTelemetry_);
    return variableRateTelemetry_;
}

bool VisibilityBufferRenderer::ensurePersistentCoreBuffers(std::uint32_t widthPixels,
                                                           std::uint32_t heightPixels) noexcept {
    const bool coreChanged = resources_.widthPixels != widthPixels || resources_.heightPixels != heightPixels ||
                             resources_.resolvedSurfaceBuffer == nullptr;
    if (!detail::ensureVisibilityPersistentCoreBuffersAllocated(device_, widthPixels, heightPixels, resources_)) {
        return false;
    }
    if (coreChanged) {
        hasValidTileClassification_ = false;
        hasPreparedCoarseVrsPass_ = false;
    }
    return true;
}

bool VisibilityBufferRenderer::ensureResources(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                               const VisibilityBufferTransientOverrides& transientOverrides) noexcept {
    const bool alreadyAllocated = resources_.isAllocatedFor(widthPixels, heightPixels, transientOverrides);
    const bool visibilityReady = detail::ensureVisibilityBufferResourcesAllocated(device_, widthPixels, heightPixels,
                                                                                  resources_, transientOverrides);
    if (!alreadyAllocated) {
        hasValidTileClassification_ = false;
        hasPreparedCoarseVrsPass_ = false;
    }
    const bool hiZReady = visibilityReady && detail::ensureHiZPyramidResourcesAllocated(
                                                 device_, widthPixels, heightPixels, hiZResources_,
                                                 transientOverrides.hierarchicalDepthScratchBufferA,
                                                 transientOverrides.hierarchicalDepthScratchBufferB);
    return visibilityReady && hiZReady;
}

bool VisibilityBufferRenderer::ensureSoftwareVisibilityBuffer() noexcept {
    return detail::ensureVisibilitySoftwareVisibilityBufferAllocated(device_, resources_);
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

bool VisibilityBufferRenderer::recordSyncVisibilityDepthPass(SDL_GPUCommandBuffer* commandBuffer,
                                                             const VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                                             SDL_GPUBuffer* softwareVisibilityBufferOverride,
                                                             SDL_GPUBuffer* softwareRasterIndirectCommandsBuffer,
                                                             std::uint32_t softwareCountWordOffset) noexcept {
    if (device_ == nullptr || commandBuffer == nullptr || pipelines_.syncVisibilityDepthPipeline == nullptr ||
        resources_.visibilityHardwareDepthTexture == nullptr || resources_.visibilityPayloadTexture == nullptr ||
        resources_.visibilityDepthBuffer == nullptr || fallbackTextures_.fallbackSoftwareVisibilityBuffer == nullptr) {
        return false;
    }
    SDL_GPUBuffer* activeSoftwareVisibilityBuffer = softwareVisibilityBufferOverride != nullptr
                                                        ? softwareVisibilityBufferOverride
                                                        : resources_.softwareVisibilityBuffer;
    const bool mergeSoftwareVisibility =
        activeSoftwareVisibilityBuffer != nullptr && softwareRasterIndirectCommandsBuffer != nullptr;
    const SDL_GPUStorageTextureReadWriteBinding payloadWriteBinding{
        .texture = resources_.visibilityPayloadTexture,
        .mip_level = 0U,
        .layer = 0U,
        .cycle = false,
    };
    const SDL_GPUStorageBufferReadWriteBinding depthWriteBinding{resources_.visibilityDepthBuffer, false, 0U, 0U, 0U};
    SDL_GPUComputePass* computePass =
        SDL_BeginGPUComputePass(commandBuffer, &payloadWriteBinding, 1U, &depthWriteBinding, 1U);
    if (computePass == nullptr) {
        return false;
    }
    const SDL_GPUTextureSamplerBinding hardwareDepthBinding{resources_.visibilityHardwareDepthTexture,
                                                            nearestClampSampler_};
    const std::array<SDL_GPUBuffer*, 2U> readOnlyBuffers{{
        mergeSoftwareVisibility ? activeSoftwareVisibilityBuffer : fallbackTextures_.fallbackSoftwareVisibilityBuffer,
        mergeSoftwareVisibility ? softwareRasterIndirectCommandsBuffer
                                : fallbackTextures_.fallbackSoftwareVisibilityBuffer,
    }};
    VisibilityCameraFrameUniforms syncCameraUniforms = cameraFrameUniforms;
    syncCameraUniforms.viewportExtentAndReserved.z = mergeSoftwareVisibility ? 1U : 0U;
    syncCameraUniforms.viewportExtentAndReserved.w = mergeSoftwareVisibility ? softwareCountWordOffset : 0U;
    SDL_BindGPUComputePipeline(computePass, pipelines_.syncVisibilityDepthPipeline);
    SDL_BindGPUComputeSamplers(computePass, 0U, &hardwareDepthBinding, 1U);
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, readOnlyBuffers.data(),
                                     static_cast<std::uint32_t>(readOnlyBuffers.size()));
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &syncCameraUniforms, sizeof(syncCameraUniforms));
    const std::uint32_t syncGroupsX = (resources_.widthPixels + 31U) / 32U;
    const std::uint32_t syncGroupsY = (resources_.heightPixels + 1U) / 2U;
    SDL_DispatchGPUCompute(computePass, syncGroupsX, syncGroupsY, 1U);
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

void VisibilityBufferRenderer::stageCameraMotionHistory(const glm::mat4& unjitteredViewProjectionMatrix,
                                                        const glm::vec3& eyeProjectedMeters,
                                                        const glm::vec3& cameraLookUnit,
                                                        const world::SurfaceFrameIdentity& frameIdentity) noexcept {
    previousCameraHistory_.pendingUnjitteredViewProjection = unjitteredViewProjectionMatrix;
    previousCameraHistory_.pendingEyeProjectedMeters = eyeProjectedMeters;
    previousCameraHistory_.pendingCameraLookUnit = cameraLookUnit;
    previousCameraHistory_.pendingFrameIdentity = frameIdentity;
    previousCameraHistory_.hasPendingCommit = true;
}

void VisibilityBufferRenderer::invalidateHiZHistory() noexcept {
    hiZResources_.hasValidPreviousFrame = false;
    hiZResources_.hasPendingCommit = false;
    previousCameraHistory_.hasValidPreviousFrame = false;
    previousCameraHistory_.hasPendingCommit = false;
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

bool VisibilityBufferRenderer::hasValidPreviousCameraMotion(const world::SurfaceFrameIdentity& currentFrameIdentity,
                                                            const glm::vec3& currentEyeProjectedMeters,
                                                            const glm::vec3& currentCameraLookUnit) const noexcept {
    return detail::isPreviousCameraHistoryValidForMotion(previousCameraHistory_, currentFrameIdentity,
                                                         currentEyeProjectedMeters, currentCameraLookUnit);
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
    hasPreparedCoarseVrsPass_ = false;
    hasValidTileClassification_ =
        classifyDeferredTiles &&
        detail::recordDeferredTileClassificationComputePass(commandBuffer, pipelines_, resources_, fallbackTextures_,
                                                            linearClampSampler_, cameraFrameUniforms, surfaceUniforms,
                                                            nullptr, VariableRateShadingClassificationInputs{});
    lastResolvePassEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool VisibilityBufferRenderer::canClassifyDeferredShadingTiles() const noexcept {
    return pipelines_.resetDeferredTileClassificationPipeline != nullptr &&
           pipelines_.classifyDeferredShadingTilesPipeline != nullptr && resources_.visibilityDepthBuffer != nullptr &&
           resources_.resolvedSurfaceBuffer != nullptr && resources_.deferredTileIndirectDrawBuffer != nullptr &&
           resources_.deferredClassifiedTileRecordsBuffer != nullptr && resources_.deferredTileCapacityPerBin != 0U &&
           fallbackTextures_.fallbackVirtualTerrainStateBuffer != nullptr &&
           fallbackTextures_.fallbackVirtualTerrainPageTableBuffer != nullptr &&
           fallbackTextures_.fallbackTexture3d != nullptr && fallbackTextures_.fallbackColorTexture2d != nullptr &&
           linearClampSampler_ != nullptr;
}

void VisibilityBufferRenderer::dispatchResetDeferredTileClassificationIntoComputePass(
    SDL_GPUComputePass* computePass) const noexcept {
    detail::dispatchResetDeferredTileClassificationIntoComputePass(computePass, pipelines_);
}

bool VisibilityBufferRenderer::dispatchClassifyDeferredShadingTilesIntoComputePass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePass* computePass,
    const VisibilityCameraFrameUniforms& cameraFrameUniforms, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer,
    const VariableRateShadingClassificationInputs& variableRateInputs) noexcept {
    pollCompletedReadbacks();
    hasPreparedCoarseVrsPass_ = false;
    variableRateTelemetry_.variableRateShadingEnabled = variableRateInputs.enableVariableRateShading;
    variableRateTelemetry_.vrsPassMilliseconds = 0.0;
    if (commandBuffer == nullptr || computePass == nullptr || !canClassifyDeferredShadingTiles()) {
        hasValidTileClassification_ = false;
        hasPendingVariableRateTelemetrySnapshot_ = false;
        return false;
    }
    detail::dispatchClassifyDeferredShadingTilesIntoComputePass(
        commandBuffer, computePass, pipelines_, resources_, fallbackTextures_, linearClampSampler_, cameraFrameUniforms,
        surfaceUniforms, virtualTerrainTexturingRenderer, variableRateInputs);
    hasValidTileClassification_ = true;
    hasPendingVariableRateTelemetrySnapshot_ = variableRateInputs.captureTelemetryCounters;
    return true;
}

void VisibilityBufferRenderer::finishDeferredTileClassificationCopyPass(SDL_GPUCommandBuffer* commandBuffer,
                                                                        bool captureTelemetryCounters) const noexcept {
    if (commandBuffer != nullptr && hasValidTileClassification_) {
        detail::recordDeferredTileTelemetryCopyPass(commandBuffer, resources_, captureTelemetryCounters);
    }
}

bool VisibilityBufferRenderer::recordClassifyDeferredShadingTilesPass(
    SDL_GPUCommandBuffer* commandBuffer, const VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer,
    const VariableRateShadingClassificationInputs& variableRateInputs) noexcept {
    pollCompletedReadbacks();
    hasPreparedCoarseVrsPass_ = false;
    variableRateTelemetry_.variableRateShadingEnabled = variableRateInputs.enableVariableRateShading;
    variableRateTelemetry_.vrsPassMilliseconds = 0.0;
    hasValidTileClassification_ = detail::recordDeferredTileClassificationComputePass(
        commandBuffer, pipelines_, resources_, fallbackTextures_, linearClampSampler_, cameraFrameUniforms,
        surfaceUniforms, virtualTerrainTexturingRenderer, variableRateInputs);
    hasPendingVariableRateTelemetrySnapshot_ =
        hasValidTileClassification_ && variableRateInputs.captureTelemetryCounters;
    return hasValidTileClassification_;
}

bool VisibilityBufferRenderer::recordCoarseVariableRateShadingPass(
    SDL_GPUCommandBuffer* commandBuffer, const VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const DeferredSurfaceShadingBindings& bindings) noexcept {
    hasPreparedCoarseVrsPass_ = false;
    variableRateTelemetry_.vrsPassMilliseconds = 0.0;
    if (!hasValidTileClassification_ || commandBuffer == nullptr || resources_.coarseVrsRadianceTexture == nullptr ||
        resources_.deferredTileIndirectDrawBuffer == nullptr ||
        resources_.deferredClassifiedTileRecordsBuffer == nullptr || resources_.deferredTileCapacityPerBin == 0U ||
        resources_.visibilityDepthBuffer == nullptr || resources_.resolvedSurfaceBuffer == nullptr) {
        return false;
    }

    const auto started = std::chrono::steady_clock::now();
    const SDL_GPUColorTargetInfo coarseColorTarget{
        .texture = resources_.coarseVrsRadianceTexture,
        .clear_color = SDL_FColor{0.0f, 0.0f, 0.0f, 1.0f},
        .load_op = SDL_GPU_LOADOP_DONT_CARE,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* coarsePass = SDL_BeginGPURenderPass(commandBuffer, &coarseColorTarget, 1U, nullptr);
    if (coarsePass == nullptr) {
        return false;
    }
    const std::uint32_t viewportWidthPixels = cameraFrameUniforms.viewportExtentAndReserved.x > 0U
                                                  ? cameraFrameUniforms.viewportExtentAndReserved.x
                                                  : resources_.widthPixels;
    const std::uint32_t viewportHeightPixels = cameraFrameUniforms.viewportExtentAndReserved.y > 0U
                                                   ? cameraFrameUniforms.viewportExtentAndReserved.y
                                                   : resources_.heightPixels;
    const std::uint32_t halfViewportWidthPixels =
        std::min(std::max(1U, (viewportWidthPixels + 1U) / 2U), resources_.coarseVrsWidthPixels);
    const std::uint32_t halfViewportHeightPixels =
        std::min(std::max(1U, (viewportHeightPixels + 1U) / 2U), resources_.coarseVrsHeightPixels);
    const SDL_GPUViewport halfViewport{
        0.0f, 0.0f, static_cast<float>(halfViewportWidthPixels), static_cast<float>(halfViewportHeightPixels),
        0.0f, 1.0f};
    const SDL_Rect halfScissor{0, 0, static_cast<int>(halfViewportWidthPixels),
                               static_cast<int>(halfViewportHeightPixels)};
    SDL_SetGPUViewport(coarsePass, &halfViewport);
    SDL_SetGPUScissor(coarsePass, &halfScissor);

    const bool proceduralPbrCacheReady = detail::bindDeferredShadingCommonResources(
        coarsePass, commandBuffer, cameraFrameUniforms, surfaceUniforms, bindings, resources_, fallbackTextures_,
        linearClampSampler_, nearestClampSampler_);
    SDL_BindGPUVertexStorageBuffers(coarsePass, 0U, &resources_.deferredClassifiedTileRecordsBuffer, 1U);
    const std::uint32_t capacity = resources_.deferredTileCapacityPerBin;
    SDL_GPUBuffer* indirectBuffer = resources_.deferredTileIndirectDrawBuffer;
    if (proceduralPbrCacheReady) {
        detail::recordClassifiedDeferredTileBinDraw(
            coarsePass, commandBuffer, pipelines_.deferredTileCoarseFastVirtualTerrainHdrPipeline, indirectBuffer,
            deferredTileBinCoarseFastVirtualTerrain, capacity, true, true);
        detail::recordClassifiedDeferredTileBinDraw(
            coarsePass, commandBuffer, pipelines_.deferredTileCoarseFastDrySingleHdrPipeline, indirectBuffer,
            deferredTileBinCoarseFastDrySingleHorizontal, capacity, true, true);
        detail::recordClassifiedDeferredTileBinDraw(coarsePass, commandBuffer,
                                                    pipelines_.deferredTileCoarseFastDryDualHdrPipeline, indirectBuffer,
                                                    deferredTileBinCoarseFastDryDualHorizontal, capacity, true, true);
        detail::recordClassifiedDeferredTileBinDraw(
            coarsePass, commandBuffer, pipelines_.deferredTileCoarseFastWetSingleHdrPipeline, indirectBuffer,
            deferredTileBinCoarseFastWetSingleHorizontal, capacity, true, true);
        detail::recordClassifiedDeferredTileBinDraw(
            coarsePass, commandBuffer, pipelines_.deferredTileCoarseFastDryTriplanarHdrPipeline, indirectBuffer,
            deferredTileBinCoarseFastDryTriplanar, capacity, true, true);
        detail::recordClassifiedDeferredTileBinDraw(coarsePass, commandBuffer,
                                                    pipelines_.deferredTileCoarseGeneralFastFroxelHdrPipeline,
                                                    indirectBuffer, deferredTileBinCoarseGeneral, capacity, true, true);
    } else {
        for (std::uint32_t binOffset = 0U; binOffset < deferredFullRateTileBinCount; ++binOffset) {
            detail::recordClassifiedDeferredTileBinDraw(
                coarsePass, commandBuffer, pipelines_.deferredTileCoarseGeneralFastFroxelHdrPipeline, indirectBuffer,
                deferredFullRateTileBinCount + binOffset, capacity, binOffset == 0U, true);
        }
    }
    SDL_EndGPURenderPass(coarsePass);
    variableRateTelemetry_.vrsPassMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    hasPreparedCoarseVrsPass_ = true;
    return true;
}

void VisibilityBufferRenderer::recordDeferredSurfaceShadingDraw(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
    const VisibilityCameraFrameUniforms& cameraFrameUniforms, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const DeferredSurfaceShadingBindings& bindings, bool useLinearHdrPipeline, bool useFastFroxelPipeline,
    bool useTileClassification, SDL_GPUTextureFormat destinationColorFormat) const noexcept {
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
    SDL_GPUGraphicsPipeline* fullscreenPipeline = nullptr;
    if (useLinearHdrPipeline) {
        fullscreenPipeline = useClayFastPipeline
                                 ? pipelines_.deferredShadingClayHdrPipeline
                                 : (useFastFroxelPipeline ? pipelines_.deferredShadingFastFroxelHdrPipeline
                                                          : pipelines_.deferredShadingFullHdrPipeline);
    } else {
        const SDL_GPUTextureFormat resolvedColorFormat =
            destinationColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID
                ? destinationColorFormat
                : (graphicsDevice_ != nullptr ? graphicsDevice_->swapchainFormat()
                                              : pipelines_.fallbackColorTargetFormat);
        if (resolvedColorFormat == pipelines_.fallbackColorTargetFormat) {
            fullscreenPipeline = useClayFastPipeline
                                     ? pipelines_.deferredShadingClaySdrPipeline
                                     : (useFastFroxelPipeline ? pipelines_.deferredShadingFastFroxelSdrPipeline
                                                              : pipelines_.deferredShadingFullSdrPipeline);
        } else if (graphicsDevice_ != nullptr && resolvedColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID) {
            fullscreenPipeline = acquireDeferredSurfaceShadingPipelineForMode(
                *graphicsDevice_, resolvedColorFormat, useClayFastPipeline, useFastFroxelPipeline);
        }
    }
    if (!tilePathAvailable && fullscreenPipeline == nullptr) {
        return;
    }
    const auto started = std::chrono::steady_clock::now();
    const bool proceduralPbrCacheReady = detail::bindDeferredShadingCommonResources(
        renderPass, commandBuffer, cameraFrameUniforms, surfaceUniforms, bindings, resources_, fallbackTextures_,
        linearClampSampler_, nearestClampSampler_);

    if (tilePathAvailable) {
        SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &resources_.deferredClassifiedTileRecordsBuffer, 1U);
        const std::uint32_t capacity = resources_.deferredTileCapacityPerBin;
        SDL_GPUBuffer* indirectBuffer = resources_.deferredTileIndirectDrawBuffer;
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
            for (std::uint32_t binIndex = 0U; binIndex < deferredFullRateTileBinCount; ++binIndex) {
                detail::recordClassifiedDeferredTileBinDraw(renderPass, commandBuffer,
                                                            pipelines_.deferredTileGeneralFastFroxelHdrPipeline,
                                                            indirectBuffer, binIndex, capacity, binIndex == 0U);
            }
        }
        if (hasPreparedCoarseVrsPass_ && !useClayFastPipeline && resources_.coarseVrsRadianceTexture != nullptr &&
            pipelines_.deferredTileCoarseVrsCompositeHdrPipeline != nullptr) {
            const SDL_GPUTextureSamplerBinding coarseRadianceSampler{resources_.coarseVrsRadianceTexture,
                                                                     linearClampSampler_};
            SDL_BindGPUFragmentSamplers(renderPass, 0U, &coarseRadianceSampler, 1U);
            SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, &resources_.visibilityDepthBuffer, 1U);
            detail::recordClassifiedDeferredTileBinDraw(
                renderPass, commandBuffer, pipelines_.deferredTileCoarseVrsCompositeHdrPipeline, indirectBuffer,
                deferredTileBinCoarseVrsComposite, capacity, true, false);
        }
    } else {
        SDL_BindGPUGraphicsPipeline(renderPass, fullscreenPipeline);
        device::drawGpuPrimitives(renderPass, 3U, 1U, 0U, 0U);
    }
    lastDeferredShadingEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
}

} // namespace derivean::render::visibilityBuffer
