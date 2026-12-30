#include "sdf-global-illumination/service/SdfGlobalIlluminationRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "sdf-global-illumination/constant/SdfGlobalIlluminationSettings.hpp"
#include "sdf-global-illumination/fn/RecordSdfGlobalIlluminationPasses.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "temporal-antialiasing/service/TemporalAntialiasingRenderer.hpp"

namespace derivean::render::sdfGlobalIllumination {

SdfGlobalIlluminationRenderer::~SdfGlobalIlluminationRenderer() {
    release();
}

bool SdfGlobalIlluminationRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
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

    tracePipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sdf-global-illumination/TraceSdfGlobalIllumination.comp",
        .readOnlyStorageBufferCount = 2U,
        .readOnlyStorageTextureCount = 1U,
        .readWriteStorageTextureCount = 2U,
        .uniformBufferCount = 4U,
        .threadCountX = sdfGlobalIlluminationComputeThreadGroupSize,
        .threadCountY = sdfGlobalIlluminationComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 3U,
    });
    filterPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sdf-global-illumination/FilterSdfGlobalIllumination.comp",
        .readOnlyStorageTextureCount = 2U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = sdfGlobalIlluminationComputeThreadGroupSize,
        .threadCountY = sdfGlobalIlluminationComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 5U,
    });

    if (tracePipeline_ == nullptr || filterPipeline_ == nullptr || !fallbacks_.create(device_)) {
        release();
        return false;
    }
    return true;
}

void SdfGlobalIlluminationRenderer::release() noexcept {
    detail::releaseSdfGlobalIlluminationResources(device_, resources_);
    fallbacks_.release(device_);
    device_ = nullptr;
    linearClampSampler_ = nullptr;
    nearestClampSampler_ = nullptr;
    tracePipeline_ = nullptr;
    filterPipeline_ = nullptr;
    invalidateHistory();
}

void SdfGlobalIlluminationRenderer::setInactive() noexcept {
    activeThisFrame_ = false;
    activeResolvedTexture_ = nullptr;
    lastTraceEncodeMilliseconds_ = 0.0;
    lastFilterEncodeMilliseconds_ = 0.0;
    hasCommittedHistory_ = false;
    hasPendingCommit_ = false;
}

void SdfGlobalIlluminationRenderer::invalidateHistory() noexcept {
    committedWriteSlotIndex_ = 0U;
    committedFrameSequenceIndex_ = 0U;
    hasCommittedHistory_ = false;
    hasPendingCommit_ = false;
    pendingWriteSlotIndex_ = 0U;
    pendingFrameSequenceIndex_ = 0U;
    activeThisFrame_ = false;
    activeResolvedTexture_ = nullptr;
    lastTraceEncodeMilliseconds_ = 0.0;
    lastFilterEncodeMilliseconds_ = 0.0;
}

void SdfGlobalIlluminationRenderer::finishSubmission(bool wasSubmitted) noexcept {
    fallbacks_.commitInitialization(wasSubmitted);
    if (wasSubmitted && hasPendingCommit_) {
        committedWriteSlotIndex_ = pendingWriteSlotIndex_;
        committedFrameSequenceIndex_ = pendingFrameSequenceIndex_;
        hasCommittedHistory_ = true;
    }
    hasPendingCommit_ = false;
}

bool SdfGlobalIlluminationRenderer::recordPasses(
    SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityBufferResources& visibilityResources,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const sparseSdf::SparseSignedDistanceRenderer& sparseSignedDistanceRenderer,
    const world::SurfaceLightingClipmap* surfaceClipmap,
    const temporalAntialiasing::TemporalAntialiasingPreparedFrame& temporalFrame,
    const temporalAntialiasing::TemporalAntialiasingRenderer* temporalAntialiasingRenderer) noexcept {
    activeThisFrame_ = false;
    activeResolvedTexture_ = nullptr;
    lastTraceEncodeMilliseconds_ = 0.0;
    lastFilterEncodeMilliseconds_ = 0.0;
    hasPendingCommit_ = false;

    if (!isInitialized() || commandBuffer == nullptr || !sparseSignedDistanceRenderer.isActiveForCurrentFrame() ||
        sparseSignedDistanceRenderer.brickAtlasTexture() == nullptr ||
        sparseSignedDistanceRenderer.indirectionClipmapTexture() == nullptr ||
        visibilityResources.visibilityDepthBuffer == nullptr || visibilityResources.resolvedSurfaceBuffer == nullptr) {
        hasCommittedHistory_ = false;
        return true;
    }

    const std::uint32_t targetWidth = cameraFrameUniforms.targetAndViewportDimensions.x;
    const std::uint32_t targetHeight = cameraFrameUniforms.targetAndViewportDimensions.y;
    if (targetWidth == 0U || targetHeight == 0U) {
        hasCommittedHistory_ = false;
        return true;
    }

    if (!fallbacks_.initializeOnce(commandBuffer)) {
        return false;
    }

    const bool resourcesAlreadyMatching = resources_.isAllocatedFor(targetWidth, targetHeight);
    if (!detail::ensureSdfGlobalIlluminationResourcesAllocated(device_, targetWidth, targetHeight, resources_)) {
        hasCommittedHistory_ = false;
        return false;
    }

    const bool hasPreparedMotionVectors =
        temporalFrame.active && temporalAntialiasingRenderer != nullptr &&
        temporalAntialiasingRenderer->hasPreparedOpaqueMotionVectors() &&
        temporalAntialiasingRenderer->motionVectorTexture() != nullptr &&
        temporalAntialiasingRenderer->disocclusionConfidenceTexture() != nullptr &&
        temporalAntialiasingRenderer->previousHalfResolutionLinearDepthTexture() != nullptr;
    const bool temporalActive = hasPreparedMotionVectors;
    const bool resetHistory =
        !temporalActive || temporalFrame.resetHistory || !resourcesAlreadyMatching || !hasCommittedHistory_;
    const std::uint32_t readSlotIndex = resetHistory ? 1U : committedWriteSlotIndex_;
    const std::uint32_t writeSlotIndex = resetHistory ? 0U : (1U - committedWriteSlotIndex_);
    const std::uint32_t nextFrameSequenceIndex = committedFrameSequenceIndex_ + 1U;

    const bool hasClipmapRadiance = surfaceClipmap != nullptr && surfaceClipmap->hasBakedLighting() &&
                                    surfaceClipmap->heightRadianceTexture() != nullptr &&
                                    surfaceClipmap->heightEmissionTexture() != nullptr &&
                                    surfaceClipmap->sampler() != nullptr;
    SDL_GPUTexture* const clipmapHeightRadianceTexture =
        hasClipmapRadiance ? surfaceClipmap->heightRadianceTexture() : fallbacks_.clipmapTexture2dArray;
    SDL_GPUTexture* const clipmapHeightEmissionTexture =
        hasClipmapRadiance ? surfaceClipmap->heightEmissionTexture() : fallbacks_.clipmapTexture2dArray;
    SDL_GPUSampler* const clipmapSampler = hasClipmapRadiance ? surfaceClipmap->sampler() : linearClampSampler_;

    const bool hasThermalEmission = sparseSignedDistanceRenderer.columnContextClipmapState().hasAnyHighEmissionCells;
    const SdfGlobalIlluminationUniforms uniforms = detail::buildSdfGlobalIlluminationUniforms(
        resources_, cameraFrameUniforms, nextFrameSequenceIndex,
        resetHistory ? 0U : temporalFrame.accumulatedHistoryFrameCount, temporalActive, resetHistory,
        hasClipmapRadiance, hasThermalEmission);

    SDL_GPUTexture* const currentGuideTexture = resources_.guideNormalAndDepthTextures[writeSlotIndex];
    SDL_GPUTexture* const previousGuideTexture =
        resetHistory ? fallbacks_.guideTexture2d : resources_.guideNormalAndDepthTextures[readSlotIndex];
    SDL_GPUTexture* const previousHistoryTexture =
        resetHistory ? fallbacks_.neutralRadianceTexture2d : resources_.historyRadianceTextures[readSlotIndex];
    SDL_GPUTexture* const resolvedHistoryTexture = resources_.historyRadianceTextures[writeSlotIndex];

    SDL_GPUTexture* const motionVectorTexture =
        temporalActive ? temporalAntialiasingRenderer->motionVectorTexture() : fallbacks_.neutralRadianceTexture2d;
    SDL_GPUTexture* const disocclusionTexture = temporalActive
                                                    ? temporalAntialiasingRenderer->disocclusionConfidenceTexture()
                                                    : fallbacks_.neutralRadianceTexture2d;
    SDL_GPUTexture* const previousHalfDepthTexture =
        temporalActive ? temporalAntialiasingRenderer->previousHalfResolutionLinearDepthTexture()
                       : fallbacks_.neutralRadianceTexture2d;

    if (!detail::recordTraceSdfGlobalIlluminationPass(
            commandBuffer, tracePipeline_, linearClampSampler_, sparseSignedDistanceRenderer.brickAtlasTexture(),
            sparseSignedDistanceRenderer.indirectionClipmapTexture(), clipmapHeightRadianceTexture,
            clipmapHeightEmissionTexture, clipmapSampler, visibilityResources.visibilityDepthBuffer,
            visibilityResources.resolvedSurfaceBuffer, resources_.rawRadianceAndSkyTexture, currentGuideTexture,
            cameraFrameUniforms, surfaceUniforms, sparseSignedDistanceRenderer.activeGridUniforms(), uniforms,
            lastTraceEncodeMilliseconds_)) {
        return false;
    }

    if (!detail::recordFilterSdfGlobalIlluminationPass(
            commandBuffer, filterPipeline_, linearClampSampler_, nearestClampSampler_,
            resources_.rawRadianceAndSkyTexture, previousHistoryTexture, motionVectorTexture, disocclusionTexture,
            previousHalfDepthTexture, currentGuideTexture, previousGuideTexture, resolvedHistoryTexture, uniforms,
            lastFilterEncodeMilliseconds_)) {
        return false;
    }

    activeThisFrame_ = true;
    activeResolvedTexture_ = resolvedHistoryTexture;
    pendingWriteSlotIndex_ = writeSlotIndex;
    pendingFrameSequenceIndex_ = nextFrameSequenceIndex;
    hasPendingCommit_ = true;
    return true;
}

} // namespace derivean::render::sdfGlobalIllumination
