// Cohesive RAII GPU service (282 lines): owns 4-level octahedral Radiance Cascades GI resources, split scene-proxy
// and top-down trace/merge/resolve pass recording for Async Compute Overlap, and temporal history commit lifecycle.
#include "radiance-cascades/service/RadianceCascadesRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "radiance-cascades/fn/RadianceCascadesLayoutHelpers.hpp"

#include <array>
#include <chrono>

namespace derivean::render::radianceCascades {

RadianceCascadesRenderer::~RadianceCascadesRenderer() {
    release();
}

void RadianceCascadesRenderer::release() noexcept {
    detail::releaseBackingTextures(device_, resources_);
    detail::releaseFallbackTextures(device_, fallbacks_);
    device_ = nullptr;
    linearClampSampler_ = nullptr;
    nearestClampSampler_ = nullptr;
    buildSceneProxyPipeline_ = nullptr;
    traceAndMergeCascadePipeline_ = nullptr;
    resolveCascadesPipeline_ = nullptr;
    textureAllocationCount_ = 0U;
    hasPendingHistoryCommit_ = false;
    committedHistory_ = {};
    pendingHistory_ = {};
    latestTelemetry_ = {};
    stagedFrameUniforms_ = {};
    stagedProxyEncodeMilliseconds_ = 0.0;
    hasStagedSceneProxyPass_ = false;
}

void RadianceCascadesRenderer::invalidateHistory() noexcept {
    committedHistory_ = {};
    pendingHistory_ = {};
    hasPendingHistoryCommit_ = false;
}

void RadianceCascadesRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && fallbacks_.pendingInitialization) {
        fallbacks_.initialized = true;
    }
    fallbacks_.pendingInitialization = false;
    if (wasSubmitted && hasPendingHistoryCommit_) {
        committedHistory_ = pendingHistory_;
    }
    hasPendingHistoryCommit_ = false;
}

bool RadianceCascadesRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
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

    buildSceneProxyPipeline_ =
        graphicsDevice.acquireCachedComputePipeline(buildRadianceSceneProxyPipelineSpecification);
    traceAndMergeCascadePipeline_ =
        graphicsDevice.acquireCachedComputePipeline(traceAndMergeRadianceCascadePipelineSpecification);
    resolveCascadesPipeline_ =
        graphicsDevice.acquireCachedComputePipeline(resolveRadianceCascadesPipelineSpecification);

    if (buildSceneProxyPipeline_ == nullptr || traceAndMergeCascadePipeline_ == nullptr ||
        resolveCascadesPipeline_ == nullptr || !detail::createFallbackTextures(device_, fallbacks_)) {
        release();
        return false;
    }
    return true;
}

bool RadianceCascadesRenderer::ensureResources(std::uint32_t backingWidthPixels, std::uint32_t backingHeightPixels,
                                               SDL_GPUTexture* externalSceneRadiancePyramidTexture) noexcept {
    const bool allocated =
        detail::ensureBackingTexturesAllocated(device_, backingWidthPixels, backingHeightPixels, resources_,
                                               textureAllocationCount_, externalSceneRadiancePyramidTexture);
    if (allocated) {
        latestTelemetry_.allocatedGpuBytes = allocatedGpuBytes();
        latestTelemetry_.textureAllocationCount = textureAllocationCount_;
        latestTelemetry_.cascadeCount = radianceCascadeCount;
        latestTelemetry_.baseProbeGridWidth = resources_.layout.baseProbeGridWidth;
        latestTelemetry_.baseProbeGridHeight = resources_.layout.baseProbeGridHeight;
    }
    return allocated;
}

bool RadianceCascadesRenderer::recordSceneProxyPass(const RadianceCascadesPassInputs& inputs) noexcept {
    hasStagedSceneProxyPass_ = false;
    stagedProxyEncodeMilliseconds_ = 0.0;
    if (!isInitialized() || inputs.commandBuffer == nullptr || inputs.visibilityDepthBuffer == nullptr ||
        inputs.resolvedSurfaceBuffer == nullptr || inputs.cameraFrameUniforms == nullptr) {
        return false;
    }

    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrame = *inputs.cameraFrameUniforms;
    const std::uint32_t backingWidthPixels = cameraFrame.targetAndViewportDimensions.x;
    const std::uint32_t backingHeightPixels = cameraFrame.targetAndViewportDimensions.y;
    const std::uint32_t viewportWidthPixels = cameraFrame.viewportExtentAndReserved.x;
    const std::uint32_t viewportHeightPixels = cameraFrame.viewportExtentAndReserved.y;
    if (viewportWidthPixels == 0U || viewportHeightPixels == 0U ||
        !ensureResources(backingWidthPixels, backingHeightPixels, inputs.externalSceneRadiancePyramidTexture) ||
        !detail::ensureFallbackTexturesInitialized(inputs.commandBuffer, fallbacks_)) {
        return false;
    }

    const auto encodeStarted = std::chrono::steady_clock::now();
    const bool previousColorReusable =
        isPreviousSceneColorReusable(committedHistory_, inputs, backingWidthPixels, backingHeightPixels);
    stagedFrameUniforms_ =
        buildRadianceCascadesFrameUniforms(resources_.layout, committedHistory_, inputs, previousColorReusable);
    const std::array<SDL_GPUBuffer*, 2U> sharedReadBuffers{inputs.visibilityDepthBuffer, inputs.resolvedSurfaceBuffer};

    // Pass 1: Single-pass 16x16 groupshared 4-mip Scene Radiance (RGBA16F) + Max-Depth (R32F) proxy pyramid.
    {
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 8U> proxyMipOutputs{{
            {resources_.sceneRadiancePyramidTexture, 0U, 0U, false, 0U, 0U, 0U},
            {resources_.sceneRadiancePyramidTexture, 1U, 0U, false, 0U, 0U, 0U},
            {resources_.sceneRadiancePyramidTexture, 2U, 0U, false, 0U, 0U, 0U},
            {resources_.sceneRadiancePyramidTexture, 3U, 0U, false, 0U, 0U, 0U},
            {resources_.sceneDepthMaxPyramidTexture, 0U, 0U, false, 0U, 0U, 0U},
            {resources_.sceneDepthMaxPyramidTexture, 1U, 0U, false, 0U, 0U, 0U},
            {resources_.sceneDepthMaxPyramidTexture, 2U, 0U, false, 0U, 0U, 0U},
            {resources_.sceneDepthMaxPyramidTexture, 3U, 0U, false, 0U, 0U, 0U},
        }};
        SDL_GPUComputePass* proxyPass =
            SDL_BeginGPUComputePass(inputs.commandBuffer, proxyMipOutputs.data(),
                                    static_cast<std::uint32_t>(proxyMipOutputs.size()), nullptr, 0U);
        if (proxyPass == nullptr) {
            return false;
        }
        const SDL_GPUTextureSamplerBinding previousSceneBinding{
            previousColorReusable ? inputs.previousSceneColorTexture : fallbacks_.fallbackColorTexture2d,
            linearClampSampler_,
        };
        SDL_BindGPUComputePipeline(proxyPass, buildSceneProxyPipeline_);
        SDL_BindGPUComputeSamplers(proxyPass, 0U, &previousSceneBinding, 1U);
        SDL_BindGPUComputeStorageBuffers(proxyPass, 0U, sharedReadBuffers.data(),
                                         static_cast<std::uint32_t>(sharedReadBuffers.size()));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, &cameraFrame, sizeof(cameraFrame));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, &stagedFrameUniforms_, sizeof(stagedFrameUniforms_));
        SDL_DispatchGPUCompute(
            proxyPass,
            computeDispatchGroupCount(resources_.layout.sceneProxyWidthPixels, radianceSceneProxyThreadGroupSize),
            computeDispatchGroupCount(resources_.layout.sceneProxyHeightPixels, radianceSceneProxyThreadGroupSize), 1U);
        SDL_EndGPUComputePass(proxyPass);
    }

    stagedProxyEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    hasStagedSceneProxyPass_ = true;
    return true;
}

bool RadianceCascadesRenderer::recordTraceMergeAndResolvePasses(const RadianceCascadesPassInputs& inputs) noexcept {
    if (!hasStagedSceneProxyPass_ || !isInitialized() || inputs.commandBuffer == nullptr ||
        inputs.visibilityDepthBuffer == nullptr || inputs.resolvedSurfaceBuffer == nullptr ||
        inputs.cameraFrameUniforms == nullptr) {
        return false;
    }
    hasStagedSceneProxyPass_ = false;
    const auto encodeStarted = std::chrono::steady_clock::now();
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrame = *inputs.cameraFrameUniforms;
    const std::uint32_t backingWidthPixels = cameraFrame.targetAndViewportDimensions.x;
    const std::uint32_t backingHeightPixels = cameraFrame.targetAndViewportDimensions.y;
    const std::uint32_t viewportWidthPixels = cameraFrame.viewportExtentAndReserved.x;
    const std::uint32_t viewportHeightPixels = cameraFrame.viewportExtentAndReserved.y;
    const RadianceCascadesFrameUniforms& frameUniforms = stagedFrameUniforms_;
    const std::array<SDL_GPUBuffer*, 2U> sharedReadBuffers{inputs.visibilityDepthBuffer, inputs.resolvedSurfaceBuffer};

    // Pass 2: Fused top-down Sannikov Radiance Cascades trace + merge (Cascade 3 -> 2 -> 1 -> 0) via ping-pong atlases.
    const std::uint32_t cascadeGroupCountX =
        computeDispatchGroupCount(resources_.layout.cascadeAtlasWidthPixels, radianceCascadeThreadGroupSize);
    const std::uint32_t cascadeGroupCountY =
        computeDispatchGroupCount(resources_.layout.cascadeAtlasHeightPixels, radianceCascadeThreadGroupSize);
    SDL_GPUTexture* currentOutputAtlas = nullptr;
    SDL_GPUTexture* previousUpperAtlas = fallbacks_.fallbackColorTexture2d;
    const bool clipmapActive =
        (frameUniforms.featureFlagsAndHierarchyCounts.x & radianceCascadeFlagSurfaceClipmapActive) != 0U;
    const bool hierarchicalDepthActive =
        (frameUniforms.featureFlagsAndHierarchyCounts.x & radianceCascadeFlagHierarchicalDepthActive) != 0U;

    for (std::uint32_t stepIndex = 0U; stepIndex < radianceCascadeCount; ++stepIndex) {
        const std::uint32_t cascadeIndex = (radianceCascadeCount - 1U) - stepIndex;
        currentOutputAtlas =
            (stepIndex & 1U) == 0U ? resources_.cascadeAtlasPingTexture : resources_.cascadeAtlasPongTexture;
        const SDL_GPUStorageTextureReadWriteBinding atlasOutputBinding{currentOutputAtlas, 0U, 0U, false, 0U, 0U, 0U};
        SDL_GPUComputePass* cascadePass =
            SDL_BeginGPUComputePass(inputs.commandBuffer, &atlasOutputBinding, 1U, nullptr, 0U);
        if (cascadePass == nullptr) {
            return false;
        }
        const std::array<SDL_GPUTextureSamplerBinding, 5U> cascadeSamplers{{
            {resources_.sceneRadiancePyramidTexture, linearClampSampler_},
            {resources_.sceneDepthMaxPyramidTexture, nearestClampSampler_},
            {hierarchicalDepthActive ? inputs.hierarchicalDepthPyramidTexture : fallbacks_.fallbackDepthTexture2d,
             nearestClampSampler_},
            {stepIndex > 0U ? previousUpperAtlas : fallbacks_.fallbackColorTexture2d, linearClampSampler_},
            {clipmapActive ? inputs.surfaceClipmapHeightRadianceTexture : fallbacks_.fallbackClipmapTexture2dArray,
             clipmapActive ? inputs.surfaceClipmapSampler : linearClampSampler_},
        }};
        const RadianceCascadesStepUniforms stepUniforms =
            buildRadianceCascadeStepUniforms(resources_.layout, cascadeIndex);
        SDL_BindGPUComputePipeline(cascadePass, traceAndMergeCascadePipeline_);
        SDL_BindGPUComputeSamplers(cascadePass, 0U, cascadeSamplers.data(),
                                   static_cast<std::uint32_t>(cascadeSamplers.size()));
        SDL_BindGPUComputeStorageBuffers(cascadePass, 0U, sharedReadBuffers.data(),
                                         static_cast<std::uint32_t>(sharedReadBuffers.size()));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, &cameraFrame, sizeof(cameraFrame));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, &frameUniforms, sizeof(frameUniforms));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 2U, &stepUniforms, sizeof(stepUniforms));
        SDL_DispatchGPUCompute(cascadePass, cascadeGroupCountX, cascadeGroupCountY, 1U);
        SDL_EndGPUComputePass(cascadePass);
        previousUpperAtlas = currentOutputAtlas;
    }

    // Pass 3: Groupshared 4x4-probe-tile depth-and-normal bilateral cosine-hemisphere resolve from Cascade 0.
    {
        const SDL_GPUStorageTextureReadWriteBinding resolvedOutputBinding{
            resources_.resolvedIrradianceTexture, 0U, 0U, false, 0U, 0U, 0U};
        SDL_GPUComputePass* resolvePass =
            SDL_BeginGPUComputePass(inputs.commandBuffer, &resolvedOutputBinding, 1U, nullptr, 0U);
        if (resolvePass == nullptr) {
            return false;
        }
        const SDL_GPUTextureSamplerBinding cascadeZeroBinding{currentOutputAtlas, nearestClampSampler_};
        SDL_BindGPUComputePipeline(resolvePass, resolveCascadesPipeline_);
        SDL_BindGPUComputeSamplers(resolvePass, 0U, &cascadeZeroBinding, 1U);
        SDL_BindGPUComputeStorageBuffers(resolvePass, 0U, sharedReadBuffers.data(),
                                         static_cast<std::uint32_t>(sharedReadBuffers.size()));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, &cameraFrame, sizeof(cameraFrame));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, &frameUniforms, sizeof(frameUniforms));
        SDL_DispatchGPUCompute(
            resolvePass,
            computeDispatchGroupCount(frameUniforms.resolveDispatchBounds.z, radianceResolveThreadGroupSize),
            computeDispatchGroupCount(frameUniforms.resolveDispatchBounds.w, radianceResolveThreadGroupSize), 1U);
        SDL_EndGPUComputePass(resolvePass);
    }

    pendingHistory_ = RadianceCascadesPreviousFrameHistory{
        .committedIdentity = inputs.frameIdentity,
        .previousRadianceTexture = inputs.previousSceneColorTexture,
        .previousViewProjectionMatrix = inputs.currentViewProjection,
        .previousEyeMeters = inputs.currentEyeProjectedMeters,
        .previousLookUnit = inputs.currentCameraLookUnit,
        .previousRightUnit = inputs.currentCameraRightUnit,
        .previousViewportRectPixels = {cameraFrame.targetAndViewportDimensions.z,
                                       cameraFrame.targetAndViewportDimensions.w, viewportWidthPixels,
                                       viewportHeightPixels},
        .previousBackingDimensionsPixels = {backingWidthPixels, backingHeightPixels},
        .previousSunDirectionAndIrradiance = inputs.localSunDirectionAndIrradiance,
        .previousAtmospherePressureScale = inputs.atmospherePressureScale,
        .hasCommittedFrame = inputs.previousSceneColorTexture != nullptr,
    };
    hasPendingHistoryCommit_ = true;

    latestTelemetry_.radianceCascadesPassMilliseconds =
        stagedProxyEncodeMilliseconds_ +
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    latestTelemetry_.allocatedGpuBytes = allocatedGpuBytes();
    latestTelemetry_.textureAllocationCount = textureAllocationCount_;
    latestTelemetry_.cascadeCount = radianceCascadeCount;
    latestTelemetry_.baseProbeGridWidth = resources_.layout.baseProbeGridWidth;
    latestTelemetry_.baseProbeGridHeight = resources_.layout.baseProbeGridHeight;
    latestTelemetry_.radianceCascadesEnabled = true;
    latestTelemetry_.previousSceneColorReprojected =
        (frameUniforms.featureFlagsAndHierarchyCounts.x & radianceCascadeFlagReprojectPreviousColor) != 0U;
    return true;
}

bool RadianceCascadesRenderer::recordPass(const RadianceCascadesPassInputs& inputs) noexcept {
    return recordSceneProxyPass(inputs) && recordTraceMergeAndResolvePasses(inputs);
}

} // namespace derivean::render::radianceCascades
