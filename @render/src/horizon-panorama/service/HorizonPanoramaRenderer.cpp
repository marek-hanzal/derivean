// Cohesive RAII service implementation for the 50-250 km Horizon Panoramic Cache (323 lines): owns single-writer
// rolling 1/12-azimuth slice scheduling, atomic pending-state commit/rollback, fullscreen composite recording, and
// triple-buffered single-flight non-blocking async active-pixel telemetry readback.
#include "horizon-panorama/service/HorizonPanoramaRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "horizon-panorama/fn/AcquireHorizonPanoramaPipelines.hpp"
#include "horizon-panorama/fn/BuildHorizonPanoramaUniforms.hpp"
#include "horizon-panorama/fn/HorizonPanoramaResourceHelpers.hpp"
#include "horizon-panorama/fn/RecordHorizonPanoramaPasses.hpp"

#include <algorithm>
#include <bit>
#include <chrono>

namespace derivean::render::horizonPanorama {
namespace {

inline constexpr std::uint32_t fullPanoramaSliceBitmask = (1U << horizonPanoramaSliceCount) - 1U;

void captureHorizonObserverSignature(HorizonPanoramaCacheState& cacheStateInOut,
                                     const HorizonPanoramaObserverFrame& frame,
                                     const world::SurfaceFrameIdentity& frameIdentity,
                                     bool updateElevationWindow) noexcept {
    cacheStateInOut.cachedFrameIdentity = frameIdentity;
    cacheStateInOut.cachedObserverChartMeters = frame.observerChartMeters;
    cacheStateInOut.cachedEyeProjectedMeters = frame.eyeProjectedMeters;
    cacheStateInOut.cachedObserverFromCenterMeters = frame.observerFromCenterMeters;
    cacheStateInOut.cachedBasisEastUnit = frame.basisEastUnit;
    cacheStateInOut.cachedBasisUpUnit = frame.basisUpUnit;
    cacheStateInOut.cachedBasisSouthUnit = frame.basisSouthUnit;
    cacheStateInOut.cachedPlanetRadiusMeters = frame.planetRadiusMeters;
    cacheStateInOut.cachedObserverAltitudeMeters = frame.observerAltitudeMeters;
    if (updateElevationWindow || !cacheStateInOut.initialized) {
        cacheStateInOut.cachedMinimumElevationRadians = frame.minimumElevationRadians;
        cacheStateInOut.cachedMaximumElevationRadians = frame.maximumElevationRadians;
    }
    cacheStateInOut.cachedSunDirectionUnit = frame.sunDirectionUnit;
    cacheStateInOut.cachedMoonDirectionUnit = frame.moonDirectionUnit;
    cacheStateInOut.cachedSolarIrradianceScale = frame.solarIrradianceScale;
    cacheStateInOut.cachedLunarIrradianceScale = frame.lunarIrradianceScale;
    cacheStateInOut.cachedAtmospherePressureScale = frame.atmospherePressureScale;
    cacheStateInOut.cachedScaleHeightMeters = frame.scaleHeightMeters;
    cacheStateInOut.cachedLunarEclipseUmbraDepth = frame.lunarEclipseUmbraDepth;
    cacheStateInOut.cachedSolarEclipseActive = frame.solarEclipseActive;
    cacheStateInOut.cachedEclipseMoonCenter = frame.eclipseMoonCenter;
    cacheStateInOut.cachedAtmosphericOptics = frame.atmosphericOptics;
    cacheStateInOut.cachedAmbientMoltenSkinParameters = frame.ambientMoltenSkinParameters;
}

} // namespace

HorizonPanoramaRenderer::~HorizonPanoramaRenderer() {
    release();
}

bool HorizonPanoramaRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (isInitialized()) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr) {
        release();
        return false;
    }
    pipelines_ = acquireHorizonPanoramaPipelineSet(graphicsDevice);
    if (!pipelines_.isComplete() || !detail::allocateHorizonPanoramaResources(device_, resources_)) {
        release();
        return false;
    }
    return true;
}

void HorizonPanoramaRenderer::release() noexcept {
    detail::releaseHorizonPanoramaResources(device_, resources_);
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    linearClampSampler_ = nullptr;
    pipelines_ = {};
    cacheState_ = {};
    pendingCacheState_ = {};
    hasPendingSubmission_ = false;
    pendingFallbackInitialization_ = false;
    pendingDispatchedSlices_ = false;
    telemetry_ = {};
}

void HorizonPanoramaRenderer::invalidateForAmortizedSweep() noexcept {
    if (!cacheState_.initialized) {
        return;
    }
    cacheState_.validSliceBitmask = 0U;
    cacheState_.remainingRollingSlices = horizonPanoramaSliceCount;
    cacheState_.nextSliceCursor = 0U;
    telemetry_.horizonPanoramaCompletedSlices = 0U;
}

void HorizonPanoramaRenderer::invalidateCache() noexcept {
    cacheState_.initialized = false;
    cacheState_.pendingFullWarmup = true;
    cacheState_.validSliceBitmask = 0U;
    cacheState_.remainingRollingSlices = 0U;
    cacheState_.nextSliceCursor = 0U;
    cacheState_.hasMeasuredActivePixelCount = false;
    cacheState_.measuredActivePixelCount = 0U;
    telemetry_ = {};
}

bool HorizonPanoramaRenderer::prepareAndUpdateSlices(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
    SDL_GPUTexture* atmosphereDirectTransmittanceTexture,
    const world::AtmosphereLookupSamplingUniforms& atmosphereLookupUniforms,
    const world::SurfaceFrameIdentity& frameIdentity, std::uint32_t dirtyClipmapRingMask,
    bool allowProgressiveSliceStreaming, const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const terrainBounce::TerrainBounceRadianceMap* terrainBounceRadianceMap) noexcept {
    pollCompletedReadbacks();
    telemetry_.horizonPanoramaSlicePassMilliseconds = 0.0;
    hasPendingSubmission_ = false;
    pendingFallbackInitialization_ = false;
    pendingDispatchedSlices_ = false;
    if (!isInitialized() || commandBuffer == nullptr || columnContextClipmapBuffer == nullptr) {
        return true;
    }
    if (!cacheState_.fallbackResourcesInitialized) {
        if (!detail::initializeHorizonPanoramaFallbackResources(device_, commandBuffer, resources_)) {
            return false;
        }
        pendingFallbackInitialization_ = true;
    }

    const HorizonPanoramaObserverFrame currentFrame = extractHorizonPanoramaObserverFrame(surfaceUniforms);
    const bool needsFullRefresh = requiresHorizonPanoramaFullRefresh(cacheState_, currentFrame, frameIdentity);
    const bool needsRollingSweep =
        !needsFullRefresh && requiresHorizonPanoramaAmortizedSweep(cacheState_, currentFrame, dirtyClipmapRingMask);

    HorizonPanoramaCacheState nextState = cacheState_;
    std::uint32_t startColumnIndex = 0U;
    std::uint32_t endColumnIndex = 0U;

    if (needsFullRefresh ||
        (!allowProgressiveSliceStreaming && (needsRollingSweep || nextState.remainingRollingSlices > 0U ||
                                             nextState.validSliceBitmask != fullPanoramaSliceBitmask))) {
        captureHorizonObserverSignature(nextState, currentFrame, frameIdentity, true);
        startColumnIndex = 0U;
        endColumnIndex = horizonPanoramaWidthTexels;
        nextState.validSliceBitmask = fullPanoramaSliceBitmask;
        nextState.remainingRollingSlices = 0U;
        nextState.nextSliceCursor = 0U;
    } else {
        if (needsRollingSweep) {
            captureHorizonObserverSignature(nextState, currentFrame, frameIdentity, false);
            nextState.remainingRollingSlices = horizonPanoramaSliceCount;
        }
        if (nextState.remainingRollingSlices > 0U) {
            const std::uint32_t activeSliceIndex = nextState.nextSliceCursor % horizonPanoramaSliceCount;
            startColumnIndex = computeHorizonPanoramaSliceStartColumn(activeSliceIndex);
            endColumnIndex = computeHorizonPanoramaSliceEndColumn(activeSliceIndex);
            nextState.validSliceBitmask |= (1U << activeSliceIndex);
            nextState.nextSliceCursor = (activeSliceIndex + 1U) % horizonPanoramaSliceCount;
            --nextState.remainingRollingSlices;
        }
    }

    nextState.initialized = true;
    nextState.pendingFullWarmup = false;
    const std::uint32_t columnCount = endColumnIndex > startColumnIndex ? (endColumnIndex - startColumnIndex) : 0U;
    nextState.lastDispatchedColumnCount = columnCount;
    pendingCacheState_ = nextState;
    hasPendingSubmission_ = true;

    if (columnCount == 0U) {
        telemetry_.horizonPanoramaCompletedSlices =
            static_cast<std::uint32_t>(std::popcount(nextState.validSliceBitmask));
        return true;
    }

    const auto encodeStarted = std::chrono::steady_clock::now();
    if (!detail::recordHorizonPanoramaSliceComputePass(
            commandBuffer, pipelines_, resources_, linearClampSampler_, pendingCacheState_, surfaceUniforms,
            gridUniforms, columnContextClipmapBuffer, atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms,
            startColumnIndex, endColumnIndex, volumetricCloudNoise, terrainBounceRadianceMap)) {
        hasPendingSubmission_ = false;
        return false;
    }
    pendingDispatchedSlices_ = true;
    telemetry_.horizonPanoramaSlicePassMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    telemetry_.horizonPanoramaCompletedSlices = static_cast<std::uint32_t>(std::popcount(nextState.validSliceBitmask));
    if (!cacheState_.hasMeasuredActivePixelCount) {
        telemetry_.horizonPanoramaActivePixelCount = columnCount * horizonPanoramaHeightTexels;
    }
    return true;
}

void HorizonPanoramaRenderer::drawComposite(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                            const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                            const world::PlanetSurfaceUniforms& surfaceUniforms,
                                            const glm::vec3& cameraLookUnit, SDL_GPUBuffer* visibilityDepthBuffer,
                                            bool hasLiveVisibilityDepth, bool useLinearHdrPipeline,
                                            SDL_GPUTextureFormat destinationColorFormat) const noexcept {
    telemetry_.horizonPanoramaCompositeMilliseconds = 0.0;
    const HorizonPanoramaCacheState& activeState = hasPendingSubmission_ ? pendingCacheState_ : cacheState_;
    if (!isInitialized() || activeState.validSliceBitmask == 0U || renderPass == nullptr || commandBuffer == nullptr) {
        return;
    }
    SDL_GPUGraphicsPipeline* activeCompositePipeline = nullptr;
    if (useLinearHdrPipeline) {
        activeCompositePipeline = pipelines_.compositeHdrPipeline;
    } else {
        const SDL_GPUTextureFormat resolvedColorFormat =
            destinationColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID
                ? destinationColorFormat
                : (graphicsDevice_ != nullptr ? graphicsDevice_->swapchainFormat()
                                              : pipelines_.compositeFallbackColorFormat);
        activeCompositePipeline =
            (resolvedColorFormat == pipelines_.compositeFallbackColorFormat)
                ? pipelines_.compositeSdrPipeline
                : ((graphicsDevice_ != nullptr && resolvedColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID)
                       ? acquireHorizonPanoramaCompositePipeline(*graphicsDevice_, "horizon-panorama-composite",
                                                                 resolvedColorFormat)
                       : nullptr);
    }
    const auto encodeStarted = std::chrono::steady_clock::now();
    detail::recordHorizonPanoramaCompositeDraw(renderPass, commandBuffer, activeCompositePipeline, resources_,
                                               activeState, cameraFrameUniforms, surfaceUniforms, cameraLookUnit,
                                               visibilityDepthBuffer, hasLiveVisibilityDepth);
    telemetry_.horizonPanoramaCompositeMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
}

void HorizonPanoramaRenderer::scheduleAsyncActivePixelReadback() noexcept {
    if (!isInitialized()) {
        return;
    }
    for (const HorizonPanoramaAsyncReadbackSlot& existingSlot : resources_.readbackSlots) {
        if (existingSlot.completionFence != nullptr) {
            return;
        }
    }
    const std::uint32_t slotIndex = cacheState_.nextReadbackSlotCursor % horizonPanoramaAsyncReadbackSlotCount;
    HorizonPanoramaAsyncReadbackSlot& slot = resources_.readbackSlots[slotIndex];
    if (slot.completionFence != nullptr || slot.downloadTransferBuffer == nullptr) {
        return;
    }
    SDL_GPUCommandBuffer* readbackCommands = SDL_AcquireGPUCommandBuffer(device_);
    if (readbackCommands == nullptr) {
        return;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(readbackCommands);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(readbackCommands);
        return;
    }
    const SDL_GPUBufferRegion sourceRegion{resources_.columnActivePixelCountsBuffer, 0U,
                                           detail::columnActiveCountsByteSize};
    const SDL_GPUTransferBufferLocation destinationLocation{slot.downloadTransferBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    SDL_EndGPUCopyPass(copyPass);
    slot.completionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(readbackCommands);
    if (slot.completionFence != nullptr) {
        cacheState_.nextReadbackSlotCursor = (slotIndex + 1U) % horizonPanoramaAsyncReadbackSlotCount;
    }
}

void HorizonPanoramaRenderer::pollCompletedReadbacks() noexcept {
    if (!isInitialized()) {
        return;
    }
    for (HorizonPanoramaAsyncReadbackSlot& slot : resources_.readbackSlots) {
        if (slot.completionFence == nullptr || slot.downloadTransferBuffer == nullptr) {
            continue;
        }
        if (!SDL_QueryGPUFence(device_, slot.completionFence)) {
            continue;
        }
        const auto* counts =
            static_cast<const std::uint32_t*>(SDL_MapGPUTransferBuffer(device_, slot.downloadTransferBuffer, false));
        if (counts != nullptr) {
            std::uint64_t totalActivePixels = 0U;
            for (std::uint32_t columnIndex = 0U; columnIndex < horizonPanoramaWidthTexels; ++columnIndex) {
                totalActivePixels += counts[columnIndex];
            }
            SDL_UnmapGPUTransferBuffer(device_, slot.downloadTransferBuffer);
            cacheState_.measuredActivePixelCount = static_cast<std::uint32_t>(
                std::min<std::uint64_t>(totalActivePixels, horizonPanoramaWidthTexels * horizonPanoramaHeightTexels));
            cacheState_.hasMeasuredActivePixelCount = true;
            telemetry_.horizonPanoramaActivePixelCount = cacheState_.measuredActivePixelCount;
        }
        SDL_ReleaseGPUFence(device_, slot.completionFence);
        slot.completionFence = nullptr;
    }
}

void HorizonPanoramaRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        if (pendingFallbackInitialization_) {
            cacheState_.fallbackResourcesInitialized = true;
            pendingCacheState_.fallbackResourcesInitialized = true;
        }
        if (hasPendingSubmission_) {
            const bool hadMeasuredCount = cacheState_.hasMeasuredActivePixelCount;
            const std::uint32_t measuredCount = cacheState_.measuredActivePixelCount;
            const std::uint32_t readbackCursor = cacheState_.nextReadbackSlotCursor;
            cacheState_ = pendingCacheState_;
            cacheState_.hasMeasuredActivePixelCount = hadMeasuredCount;
            cacheState_.measuredActivePixelCount = measuredCount;
            cacheState_.nextReadbackSlotCursor = readbackCursor;
            telemetry_.horizonPanoramaCompletedSlices =
                static_cast<std::uint32_t>(std::popcount(cacheState_.validSliceBitmask));
            if (pendingDispatchedSlices_ && cacheState_.remainingRollingSlices == 0U) {
                scheduleAsyncActivePixelReadback();
            }
        }
    }
    hasPendingSubmission_ = false;
    pendingFallbackInitialization_ = false;
    pendingDispatchedSlices_ = false;
}

} // namespace derivean::render::horizonPanorama
