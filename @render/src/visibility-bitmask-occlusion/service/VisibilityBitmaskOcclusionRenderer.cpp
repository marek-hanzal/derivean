// Cohesive RAII GPU service (414 lines): owns half-resolution Visibility Bitmask AO + 1-bounce micro-bounce and
// full-resolution 2x2-quad joint bilateral upsample pipelines, native backing targets (zero DRS reallocations),
// 1x1 fallback textures, and temporal reprojection history commit lifecycle.
#include "visibility-bitmask-occlusion/service/VisibilityBitmaskOcclusionRenderer.hpp"

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"
#include "visibility-bitmask-occlusion/fn/VisibilityBitmaskReprojectionHelpers.hpp"

#include <array>
#include <chrono>

namespace derivean::render::visibilityBitmaskOcclusion {

VisibilityBitmaskOcclusionRenderer::~VisibilityBitmaskOcclusionRenderer() {
    release();
}

void VisibilityBitmaskOcclusionRenderer::releaseBackingTextures() noexcept {
    if (ownsBackingTextures_) {
        device::releaseTextureIfValid(device_, rawOcclusionAndBounceTexture_);
        device::releaseTextureIfValid(device_, filteredOcclusionAndBounceTexture_);
    } else {
        rawOcclusionAndBounceTexture_ = nullptr;
        filteredOcclusionAndBounceTexture_ = nullptr;
    }
    ownsBackingTextures_ = false;
    backingWidthPixels_ = 0U;
    backingHeightPixels_ = 0U;
}

void VisibilityBitmaskOcclusionRenderer::release() noexcept {
    releaseBackingTextures();
    device::releaseTextureIfValid(device_, fallbackHierarchicalDepthTexture_);
    device::releaseTextureIfValid(device_, fallbackPreviousSceneColorTexture_);
    device_ = nullptr;
    linearClampSampler_ = nullptr;
    nearestClampSampler_ = nullptr;
    computeOcclusionPipeline_ = nullptr;
    filterOcclusionPipeline_ = nullptr;
    textureAllocationCount_ = 0U;
    temporalFrameIndex_ = 0U;
    fallbackTexturesInitialized_ = false;
    fallbackTexturesPendingInitialization_ = false;
    hasPendingHistoryCommit_ = false;
    committedHistory_ = {};
    pendingHistory_ = {};
    latestTelemetry_ = {};
    stagedRawPassEncodeMilliseconds_ = 0.0;
    stagedRawPassReadyForFilter_ = false;
}

void VisibilityBitmaskOcclusionRenderer::invalidateHistory() noexcept {
    committedHistory_ = {};
    pendingHistory_ = {};
    hasPendingHistoryCommit_ = false;
    temporalFrameIndex_ = 0U;
}

void VisibilityBitmaskOcclusionRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && fallbackTexturesPendingInitialization_) {
        fallbackTexturesInitialized_ = true;
    }
    fallbackTexturesPendingInitialization_ = false;
    if (wasSubmitted && hasPendingHistoryCommit_) {
        committedHistory_ = pendingHistory_;
    }
    hasPendingHistoryCommit_ = false;
}

bool VisibilityBitmaskOcclusionRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (isInitialized()) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }

    constexpr engine::stringIdentifier::CompileTimeStringIdentifier computeResourcePath{
        "shader/visibility-bitmask-occlusion/ComputeVisibilityBitmaskOcclusion.comp"};
    constexpr engine::stringIdentifier::CompileTimeStringIdentifier filterResourcePath{
        "shader/visibility-bitmask-occlusion/FilterVisibilityBitmaskOcclusion.comp"};

    computeOcclusionPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = computeResourcePath,
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = visibilityBitmaskComputeThreadGroupSize,
        .threadCountY = visibilityBitmaskComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 2U,
    });
    filterOcclusionPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = filterResourcePath,
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = visibilityBitmaskComputeThreadGroupSize,
        .threadCountY = visibilityBitmaskComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });

    constexpr SDL_GPUTextureUsageFlags fallbackUsage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    fallbackHierarchicalDepthTexture_ =
        device::createTexture2d(device_, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, fallbackUsage);
    fallbackPreviousSceneColorTexture_ =
        device::createTexture2d(device_, 1U, 1U, visibilityBitmaskTextureFormat, fallbackUsage);

    if (computeOcclusionPipeline_ == nullptr || filterOcclusionPipeline_ == nullptr ||
        fallbackHierarchicalDepthTexture_ == nullptr || fallbackPreviousSceneColorTexture_ == nullptr) {
        release();
        return false;
    }
    return true;
}

bool VisibilityBitmaskOcclusionRenderer::ensureResources(std::uint32_t backingWidthPixels,
                                                         std::uint32_t backingHeightPixels,
                                                         SDL_GPUTexture* externalRawTexture,
                                                         SDL_GPUTexture* externalFilteredTexture) noexcept {
    if (device_ == nullptr || backingWidthPixels == 0U || backingHeightPixels == 0U) {
        return false;
    }
    const bool useExternalTextures = (externalRawTexture != nullptr && externalFilteredTexture != nullptr);
    if (useExternalTextures) {
        const bool dimensionsChanged =
            (backingWidthPixels_ != backingWidthPixels || backingHeightPixels_ != backingHeightPixels);
        if (!ownsBackingTextures_ && rawOcclusionAndBounceTexture_ == externalRawTexture &&
            filteredOcclusionAndBounceTexture_ == externalFilteredTexture && !dimensionsChanged) {
            return true;
        }
        if (ownsBackingTextures_) {
            releaseBackingTextures();
        }
        rawOcclusionAndBounceTexture_ = externalRawTexture;
        filteredOcclusionAndBounceTexture_ = externalFilteredTexture;
        ownsBackingTextures_ = false;
        backingWidthPixels_ = backingWidthPixels;
        backingHeightPixels_ = backingHeightPixels;
        if (dimensionsChanged || textureAllocationCount_ == 0U) {
            ++textureAllocationCount_;
        }
        latestTelemetry_.textureAllocationCount = textureAllocationCount_;
        return true;
    }
    if (ownsBackingTextures_ && rawOcclusionAndBounceTexture_ != nullptr &&
        filteredOcclusionAndBounceTexture_ != nullptr && backingWidthPixels_ == backingWidthPixels &&
        backingHeightPixels_ == backingHeightPixels) {
        return true;
    }
    releaseBackingTextures();
    constexpr SDL_GPUTextureUsageFlags targetUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    const std::uint32_t halfBackingWidthPixels = (backingWidthPixels + 1U) / 2U;
    const std::uint32_t halfBackingHeightPixels = (backingHeightPixels + 1U) / 2U;
    rawOcclusionAndBounceTexture_ = device::createTexture2d(device_, halfBackingWidthPixels, halfBackingHeightPixels,
                                                            visibilityBitmaskTextureFormat, targetUsage);
    filteredOcclusionAndBounceTexture_ = device::createTexture2d(device_, backingWidthPixels, backingHeightPixels,
                                                                 visibilityBitmaskTextureFormat, targetUsage);
    if (rawOcclusionAndBounceTexture_ == nullptr || filteredOcclusionAndBounceTexture_ == nullptr) {
        ownsBackingTextures_ = true;
        releaseBackingTextures();
        return false;
    }
    ownsBackingTextures_ = true;
    backingWidthPixels_ = backingWidthPixels;
    backingHeightPixels_ = backingHeightPixels;
    ++textureAllocationCount_;
    latestTelemetry_.textureAllocationCount = textureAllocationCount_;
    return true;
}

bool VisibilityBitmaskOcclusionRenderer::ensureFallbackTexturesInitialized(
    SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (fallbackTexturesInitialized_ || fallbackTexturesPendingInitialization_) {
        return true;
    }
    if (!device::clearSinglePixelFallbackTexture(commandBuffer, fallbackHierarchicalDepthTexture_, 0.0f) ||
        !device::clearSinglePixelFallbackTexture(commandBuffer, fallbackPreviousSceneColorTexture_, 0.0f)) {
        return false;
    }
    fallbackTexturesPendingInitialization_ = true;
    return true;
}

bool VisibilityBitmaskOcclusionRenderer::recordPassWithUniforms(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* visibilityDepthBuffer, SDL_GPUBuffer* resolvedSurfaceBuffer,
    SDL_GPUTexture* hierarchicalDepthPyramidTexture, SDL_GPUTexture* previousSceneColorTexture,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const VisibilityBitmaskOcclusionUniforms& occlusionUniforms,
    const VisibilityBitmaskFilterUniforms& filterUniforms) noexcept {
    if (!isInitialized() || commandBuffer == nullptr || visibilityDepthBuffer == nullptr ||
        resolvedSurfaceBuffer == nullptr) {
        return false;
    }
    const std::uint32_t backingWidthPixels = cameraFrameUniforms.targetAndViewportDimensions.x;
    const std::uint32_t backingHeightPixels = cameraFrameUniforms.targetAndViewportDimensions.y;
    const std::uint32_t viewportWidthPixels = cameraFrameUniforms.viewportExtentAndReserved.x;
    const std::uint32_t viewportHeightPixels = cameraFrameUniforms.viewportExtentAndReserved.y;
    if (viewportWidthPixels == 0U || viewportHeightPixels == 0U ||
        !((rawOcclusionAndBounceTexture_ != nullptr && filteredOcclusionAndBounceTexture_ != nullptr &&
           backingWidthPixels_ == backingWidthPixels && backingHeightPixels_ == backingHeightPixels) ||
          ensureResources(backingWidthPixels, backingHeightPixels)) ||
        !ensureFallbackTexturesInitialized(commandBuffer)) {
        return false;
    }

    const auto encodeStarted = std::chrono::steady_clock::now();
    const std::uint32_t halfViewportWidthPixels = (viewportWidthPixels + 1U) / 2U;
    const std::uint32_t halfViewportHeightPixels = (viewportHeightPixels + 1U) / 2U;
    const std::uint32_t halfGroupCountX = computeVisibilityBitmaskGroupCount(halfViewportWidthPixels);
    const std::uint32_t halfGroupCountY = computeVisibilityBitmaskGroupCount(halfViewportHeightPixels);
    const std::array<SDL_GPUBuffer*, 2U> sharedReadBuffers{visibilityDepthBuffer, resolvedSurfaceBuffer};

    // Pass 1: Half-resolution 32-bit cosine-weighted sector Visibility Bitmask AO + 1-bounce indirect micro-bounce.
    {
        const SDL_GPUStorageTextureReadWriteBinding rawOutputBinding{
            rawOcclusionAndBounceTexture_, 0U, 0U, false, 0U, 0U, 0U};
        SDL_GPUComputePass* occlusionPass = SDL_BeginGPUComputePass(commandBuffer, &rawOutputBinding, 1U, nullptr, 0U);
        if (occlusionPass == nullptr) {
            return false;
        }
        const std::array<SDL_GPUTextureSamplerBinding, 2U> occlusionSamplers{{
            {hierarchicalDepthPyramidTexture != nullptr ? hierarchicalDepthPyramidTexture
                                                        : fallbackHierarchicalDepthTexture_,
             nearestClampSampler_},
            {previousSceneColorTexture != nullptr ? previousSceneColorTexture : fallbackPreviousSceneColorTexture_,
             linearClampSampler_},
        }};
        SDL_BindGPUComputePipeline(occlusionPass, computeOcclusionPipeline_);
        SDL_BindGPUComputeSamplers(occlusionPass, 0U, occlusionSamplers.data(),
                                   static_cast<std::uint32_t>(occlusionSamplers.size()));
        SDL_BindGPUComputeStorageBuffers(occlusionPass, 0U, sharedReadBuffers.data(),
                                         static_cast<std::uint32_t>(sharedReadBuffers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &occlusionUniforms, sizeof(occlusionUniforms));
        SDL_DispatchGPUCompute(occlusionPass, halfGroupCountX, halfGroupCountY, 1U);
        SDL_EndGPUComputePass(occlusionPass);
    }

    // Pass 2: Full-resolution joint depth-and-normal-guided 3x3 bilateral upsample over the active DRS viewport.
    {
        const SDL_GPUStorageTextureReadWriteBinding filteredOutputBinding{
            filteredOcclusionAndBounceTexture_, 0U, 0U, false, 0U, 0U, 0U};
        SDL_GPUComputePass* filterPass =
            SDL_BeginGPUComputePass(commandBuffer, &filteredOutputBinding, 1U, nullptr, 0U);
        if (filterPass == nullptr) {
            return false;
        }
        const SDL_GPUTextureSamplerBinding rawSamplerBinding{rawOcclusionAndBounceTexture_, nearestClampSampler_};
        SDL_BindGPUComputePipeline(filterPass, filterOcclusionPipeline_);
        SDL_BindGPUComputeSamplers(filterPass, 0U, &rawSamplerBinding, 1U);
        SDL_BindGPUComputeStorageBuffers(filterPass, 0U, &visibilityDepthBuffer, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &filterUniforms, sizeof(filterUniforms));
        SDL_DispatchGPUCompute(filterPass, halfGroupCountX, halfGroupCountY, 1U);
        SDL_EndGPUComputePass(filterPass);
    }

    latestTelemetry_.visibilityBitmaskOcclusionPassMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    latestTelemetry_.visibilityBitmaskOcclusionEnabled = true;
    latestTelemetry_.previousSceneColorReprojected =
        (occlusionUniforms.flagsAndHierarchyInfo.x & visibilityBitmaskFlagPreviousColorValid) != 0U;
    latestTelemetry_.textureAllocationCount = textureAllocationCount_;
    return true;
}

void VisibilityBitmaskOcclusionRenderer::dispatchFilterIntoComputePass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePass* computePass, SDL_GPUBuffer* visibilityDepthBuffer,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms) noexcept {
    if (commandBuffer == nullptr || computePass == nullptr || visibilityDepthBuffer == nullptr ||
        filterOcclusionPipeline_ == nullptr || rawOcclusionAndBounceTexture_ == nullptr) {
        return;
    }
    const auto encodeStarted = std::chrono::steady_clock::now();
    const std::uint32_t viewportWidthPixels = cameraFrameUniforms.viewportExtentAndReserved.x;
    const std::uint32_t viewportHeightPixels = cameraFrameUniforms.viewportExtentAndReserved.y;
    const std::uint32_t halfGroupCountX = computeVisibilityBitmaskGroupCount((viewportWidthPixels + 1U) / 2U);
    const std::uint32_t halfGroupCountY = computeVisibilityBitmaskGroupCount((viewportHeightPixels + 1U) / 2U);
    const VisibilityBitmaskFilterUniforms filterUniforms = buildDefaultVisibilityBitmaskFilterUniforms();
    const SDL_GPUTextureSamplerBinding rawSamplerBinding{rawOcclusionAndBounceTexture_, nearestClampSampler_};
    SDL_BindGPUComputePipeline(computePass, filterOcclusionPipeline_);
    SDL_BindGPUComputeSamplers(computePass, 0U, &rawSamplerBinding, 1U);
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, &visibilityDepthBuffer, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &filterUniforms, sizeof(filterUniforms));
    SDL_DispatchGPUCompute(computePass, halfGroupCountX, halfGroupCountY, 1U);
    const double filterMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    latestTelemetry_.visibilityBitmaskOcclusionPassMilliseconds = stagedRawPassEncodeMilliseconds_ + filterMilliseconds;
    stagedRawPassReadyForFilter_ = false;
}

bool VisibilityBitmaskOcclusionRenderer::recordFilterPass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* visibilityDepthBuffer,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms) noexcept {
    if (!isInitialized() || commandBuffer == nullptr || visibilityDepthBuffer == nullptr ||
        filteredOcclusionAndBounceTexture_ == nullptr || rawOcclusionAndBounceTexture_ == nullptr) {
        return false;
    }
    const SDL_GPUStorageTextureReadWriteBinding filteredOutputBinding{
        filteredOcclusionAndBounceTexture_, 0U, 0U, false, 0U, 0U, 0U};
    SDL_GPUComputePass* filterPass = SDL_BeginGPUComputePass(commandBuffer, &filteredOutputBinding, 1U, nullptr, 0U);
    if (filterPass == nullptr) {
        return false;
    }
    dispatchFilterIntoComputePass(commandBuffer, filterPass, visibilityDepthBuffer, cameraFrameUniforms);
    SDL_EndGPUComputePass(filterPass);
    return true;
}

bool VisibilityBitmaskOcclusionRenderer::recordRawPass(const VisibilityBitmaskOcclusionPassInputs& inputs) noexcept {
    stagedRawPassEncodeMilliseconds_ = 0.0;
    stagedRawPassReadyForFilter_ = false;
    if (!isInitialized() || inputs.commandBuffer == nullptr || inputs.visibilityDepthBuffer == nullptr ||
        inputs.resolvedSurfaceBuffer == nullptr || inputs.cameraFrameUniforms == nullptr) {
        return false;
    }
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrame = *inputs.cameraFrameUniforms;
    const std::uint32_t targetWidthPixels = cameraFrame.targetAndViewportDimensions.x;
    const std::uint32_t targetHeightPixels = cameraFrame.targetAndViewportDimensions.y;
    const std::uint32_t viewportWidthPixels = cameraFrame.viewportExtentAndReserved.x;
    const std::uint32_t viewportHeightPixels = cameraFrame.viewportExtentAndReserved.y;
    if (viewportWidthPixels == 0U || viewportHeightPixels == 0U) {
        return false;
    }
    const bool previousColorReusable =
        isPreviousSceneColorReusable(committedHistory_, inputs, targetWidthPixels, targetHeightPixels);
    if (!previousColorReusable || !inputs.enableTemporalRotation) {
        temporalFrameIndex_ = 0U;
    } else {
        temporalFrameIndex_ = (temporalFrameIndex_ + 1U) & 63U;
    }
    const VisibilityBitmaskOcclusionUniforms occlusionUniforms =
        buildVisibilityBitmaskOcclusionUniforms(committedHistory_, inputs, previousColorReusable, temporalFrameIndex_);
    SDL_GPUTexture* reprojectionSourceTexture = previousColorReusable ? inputs.previousSceneColorTexture : nullptr;
    if (!ensureResources(targetWidthPixels, targetHeightPixels, inputs.externalRawOcclusionAndBounceTexture,
                         inputs.externalFilteredOcclusionAndBounceTexture) ||
        !ensureFallbackTexturesInitialized(inputs.commandBuffer)) {
        return false;
    }

    const auto encodeStarted = std::chrono::steady_clock::now();
    const std::uint32_t halfGroupCountX = computeVisibilityBitmaskGroupCount((viewportWidthPixels + 1U) / 2U);
    const std::uint32_t halfGroupCountY = computeVisibilityBitmaskGroupCount((viewportHeightPixels + 1U) / 2U);
    const std::array<SDL_GPUBuffer*, 2U> sharedReadBuffers{inputs.visibilityDepthBuffer, inputs.resolvedSurfaceBuffer};
    const SDL_GPUStorageTextureReadWriteBinding rawOutputBinding{
        rawOcclusionAndBounceTexture_, 0U, 0U, false, 0U, 0U, 0U};
    SDL_GPUComputePass* occlusionPass =
        SDL_BeginGPUComputePass(inputs.commandBuffer, &rawOutputBinding, 1U, nullptr, 0U);
    if (occlusionPass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTextureSamplerBinding, 2U> occlusionSamplers{{
        {inputs.hierarchicalDepthPyramidTexture != nullptr ? inputs.hierarchicalDepthPyramidTexture
                                                           : fallbackHierarchicalDepthTexture_,
         nearestClampSampler_},
        {reprojectionSourceTexture != nullptr ? reprojectionSourceTexture : fallbackPreviousSceneColorTexture_,
         linearClampSampler_},
    }};
    SDL_BindGPUComputePipeline(occlusionPass, computeOcclusionPipeline_);
    SDL_BindGPUComputeSamplers(occlusionPass, 0U, occlusionSamplers.data(),
                               static_cast<std::uint32_t>(occlusionSamplers.size()));
    SDL_BindGPUComputeStorageBuffers(occlusionPass, 0U, sharedReadBuffers.data(),
                                     static_cast<std::uint32_t>(sharedReadBuffers.size()));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, &cameraFrame, sizeof(cameraFrame));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, &occlusionUniforms, sizeof(occlusionUniforms));
    SDL_DispatchGPUCompute(occlusionPass, halfGroupCountX, halfGroupCountY, 1U);
    SDL_EndGPUComputePass(occlusionPass);

    stagedRawPassEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    stagedRawPassReadyForFilter_ = true;
    latestTelemetry_.visibilityBitmaskOcclusionPassMilliseconds = stagedRawPassEncodeMilliseconds_;
    latestTelemetry_.visibilityBitmaskOcclusionEnabled = true;
    latestTelemetry_.previousSceneColorReprojected =
        (occlusionUniforms.flagsAndHierarchyInfo.x & visibilityBitmaskFlagPreviousColorValid) != 0U;
    latestTelemetry_.textureAllocationCount = textureAllocationCount_;

    pendingHistory_ = VisibilityBitmaskPreviousFrameHistory{
        .sceneColorTexture = inputs.previousSceneColorTexture,
        .viewProjection = inputs.currentViewProjection,
        .eyeProjectedMeters = inputs.currentEyeProjectedMeters,
        .cameraLookUnit = inputs.currentCameraLookUnit,
        .cameraRightUnit = inputs.currentCameraRightUnit,
        .frameIdentity = inputs.frameIdentity,
        .viewportOriginX = cameraFrame.targetAndViewportDimensions.z,
        .viewportOriginY = cameraFrame.targetAndViewportDimensions.w,
        .viewportWidthPixels = cameraFrame.viewportExtentAndReserved.x,
        .viewportHeightPixels = cameraFrame.viewportExtentAndReserved.y,
        .backingWidthPixels = targetWidthPixels,
        .backingHeightPixels = targetHeightPixels,
        .valid = inputs.previousSceneColorTexture != nullptr,
    };
    hasPendingHistoryCommit_ = true;
    return true;
}

bool VisibilityBitmaskOcclusionRenderer::recordPass(const VisibilityBitmaskOcclusionPassInputs& inputs) noexcept {
    if (!recordRawPass(inputs)) {
        return false;
    }
    return recordFilterPass(inputs.commandBuffer, inputs.visibilityDepthBuffer, *inputs.cameraFrameUniforms);
}

} // namespace derivean::render::visibilityBitmaskOcclusion
