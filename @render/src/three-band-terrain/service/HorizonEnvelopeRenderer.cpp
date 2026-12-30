// Cohesive Band C horizon-envelope ring RAII GPU service (257 lines): manages async ring geometry builds, solar
// shadow refreshes, budgeted GPU uploads, and depth/opaque render-pass submission state.
#include "three-band-terrain/service/HorizonEnvelopeRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/AcquireThreeBandTerrainPipelines.hpp"
#include "three-band-terrain/fn/InternalHorizonEnvelopeGpuDispatch.hpp"
#include "three-band-terrain/fn/InternalThreeBandLiveOverlayOverlap.hpp"

#include <cstddef>
#include <glm/geometric.hpp>
#include <span>
#include <utility>

namespace derivean::render::world {

HorizonEnvelopeRenderer::~HorizonEnvelopeRenderer() {
    release();
}

bool HorizonEnvelopeRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return false;
    }
    const SDL_GPUTextureFormat swapchainFormat = graphicsDevice.swapchainFormat();
    hdrOpaquePipeline_ = acquireHorizonEnvelopeRingOpaquePipeline(graphicsDevice, hdrSceneTextureFormat);
    sdrOpaquePipeline_ = acquireHorizonEnvelopeRingOpaquePipeline(graphicsDevice, swapchainFormat);
    prepassDepthPipeline_ = acquireHorizonEnvelopeRingPrepassPipeline(graphicsDevice);
    if (hdrOpaquePipeline_ == nullptr || sdrOpaquePipeline_ == nullptr || prepassDepthPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void HorizonEnvelopeRenderer::release() noexcept {
    cancelPendingAsyncBuild();
    detail::releaseHorizonEnvelopeGpuBuffers(device_, vertexStorageBuffer_, indexBuffer_, uploadTransferBuffer_);
    vertexCapacityBytes_ = indexCapacityBytes_ = uploadTransferCapacityBytes_ = 0U;
    hdrOpaquePipeline_ = sdrOpaquePipeline_ = prepassDepthPipeline_ = nullptr;
    device_ = nullptr;
    committedState_ = activeState_ = {};
    residentPayload_ = {};
    residentPayloadIdentity_ = {};
    residentSolarDirectionChartUnit_ = {0.0, 1.0, 0.0};
    residentBakedWithIncandescentLiveBolide_ = residentBakedWithIncandescentLiveSeismic_ = false;
    hasPendingUpload_ = pendingBufferMutation_ = deferredGpuUploadPending_ = false;
    completedPyramidBuildCount_ = solarShadowRefreshCount_ = 0U;
    lastUploadedGeometryBytes_ = 0U;
    coveredStaticChunkKeys_.clear();
}

bool HorizonEnvelopeRenderer::uploadResidentPayload(SDL_GPUCommandBuffer* commandBuffer,
                                                    const ThreeBandFrameIdentity& identity,
                                                    glm::dvec3 solarDirectionChartUnit, bool vertexBufferOnly,
                                                    bool allowProgressiveStreaming, double gpuUploadBudgetMilliseconds,
                                                    double* recordedUploadMillisecondsOut) {
    if (!residentPayload_.valid || residentPayload_.vertices.empty() || residentPayload_.triangleIndices.size() < 3U) {
        activeState_.indexCount = 0U;
        return true;
    }
    if (allowProgressiveStreaming && gpuUploadBudgetMilliseconds >= 0.0 && gpuUploadBudgetMilliseconds <= 0.0) {
        deferredGpuUploadPending_ = true;
        return true;
    }
    pendingBufferMutation_ = true;
    std::size_t uploadedBytes = 0U;
    if (!detail::uploadHorizonEnvelopeRingPayloadBuffers(
            device_, commandBuffer, residentPayload_, vertexBufferOnly, vertexStorageBuffer_, vertexCapacityBytes_,
            indexBuffer_, indexCapacityBytes_, uploadTransferBuffer_, uploadTransferCapacityBytes_, uploadedBytes,
            recordedUploadMillisecondsOut)) {
        return false;
    }
    activeState_ = HorizonRingSubmissionState{identity,
                                              residentPayload_.centerOriginChartMeters,
                                              residentPayload_.innerHalfExtentMeters,
                                              residentPayload_.outerHalfExtentMeters,
                                              solarDirectionChartUnit,
                                              residentPayload_.maximumRingElevationMeters,
                                              static_cast<std::uint32_t>(residentPayload_.triangleIndices.size()),
                                              residentBakedWithIncandescentLiveBolide_,
                                              residentBakedWithIncandescentLiveSeismic_};
    lastUploadedGeometryBytes_ = uploadedBytes;
    hasPendingUpload_ = pendingBufferMutation_ = true;
    return true;
}

bool HorizonEnvelopeRenderer::prepareAndUploadFrame(
    SDL_GPUCommandBuffer* commandBuffer, std::span<const glm::vec4> candidateStaticChunks,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief* relief,
    double planetRadiusMeters, const PlanetSurfaceUniforms& surfaceUniforms, core::WorkQueue* workQueue,
    bool allowProgressiveStreaming, std::uint64_t landingGeneration, double gpuUploadBudgetMilliseconds,
    double* recordedUploadMillisecondsOut) {
    lastUploadedGeometryBytes_ = 0U;
    hasPendingUpload_ = pendingBufferMutation_ = deferredGpuUploadPending_ = false;
    activeState_ = committedState_;
    if (device_ == nullptr || commandBuffer == nullptr ||
        !engine::surfaceExplorer::isPlanetarySurfaceTerrainEligible(relief)) {
        activeState_.indexCount = 0U;
        coveredStaticChunkKeys_.clear();
        return true;
    }

    const ThreeBandFrameIdentity targetIdentity =
        makeThreeBandFrameIdentity(explorer, *relief, planetRadiusMeters, landingGeneration);
    const glm::dvec2 targetCenterMeters = snapBandCHorizonRingCenterMeters(explorer.chartMeters);
    const double targetInnerHalfExtentMeters = bandCAlignedInnerHalfExtentMeters;
    const double targetOuterHalfExtentMeters = engine::threeBandTerrain::computeAdaptiveBandCOuterHalfExtentMeters(
        planetRadiusMeters, explorer.altitudeMeters);
    const glm::dvec3 normalizedSolar = detail::normalizeSolarDirectionChartUnit(surfaceUniforms);

    const auto refreshResidentSolarIfNeeded = [&]() {
        if (glm::dot(normalizedSolar, residentSolarDirectionChartUnit_) < bandCSolarRefreshCosineThreshold) {
            refreshBandCHorizonSolarShadows(residentPayload_, normalizedSolar, workQueue);
            residentSolarDirectionChartUnit_ = normalizedSolar;
            ++solarShadowRefreshCount_;
        }
    };

    const auto uploadWithBudget = [&](glm::dvec3 solarDirection, bool vertexOnly, bool progressive,
                                      double budgetMilliseconds) {
        return uploadResidentPayload(commandBuffer, targetIdentity, solarDirection, vertexOnly, progressive,
                                     budgetMilliseconds, recordedUploadMillisecondsOut);
    };

    if (activeState_.indexCount >= 3U && activeState_.identity.initialized && activeState_.identity != targetIdentity &&
        detail::matchesHorizonOverlaySafeIdentity(activeState_.identity, targetIdentity, explorer, *relief,
                                                  planetRadiusMeters, activeState_.centerOriginChartMeters,
                                                  activeState_.bakedWithIncandescentLiveBolide,
                                                  activeState_.bakedWithIncandescentLiveSeismic)) {
        activeState_.identity = committedState_.identity = targetIdentity;
        if (residentPayload_.valid && residentPayloadIdentity_.matchesBasePlanetaryIdentity(targetIdentity)) {
            residentPayloadIdentity_ = targetIdentity;
        }
    }

    if (pendingAsyncBuild_ != nullptr && pendingAsyncBuild_->completed.load(std::memory_order_acquire)) {
        auto completedJob = std::move(pendingAsyncBuild_);
        if (completedJob->payload.valid &&
            detail::matchesHorizonOverlaySafeIdentity(completedJob->identity, targetIdentity, explorer, *relief,
                                                      planetRadiusMeters, completedJob->centerOriginChartMeters,
                                                      completedJob->bakedWithIncandescentLiveBolide,
                                                      completedJob->bakedWithIncandescentLiveSeismic)) {
            residentPayload_ = std::move(completedJob->payload);
            residentPayloadIdentity_ = targetIdentity;
            residentSolarDirectionChartUnit_ = completedJob->solarDirectionChartUnit;
            residentBakedWithIncandescentLiveBolide_ = completedJob->bakedWithIncandescentLiveBolide;
            residentBakedWithIncandescentLiveSeismic_ = completedJob->bakedWithIncandescentLiveSeismic;
            ++completedPyramidBuildCount_;
            refreshResidentSolarIfNeeded();
            if (!uploadWithBudget(residentSolarDirectionChartUnit_, false, allowProgressiveStreaming,
                                  gpuUploadBudgetMilliseconds)) {
                return false;
            }
        }
    }

    const bool activeMatchesIdentity =
        activeState_.indexCount >= 3U && activeState_.identity.initialized && activeState_.identity == targetIdentity;
    if (!activeMatchesIdentity) {
        activeState_.indexCount = 0U;
        coveredStaticChunkKeys_.clear();
        const bool residentReusable =
            residentPayload_.valid && residentPayloadIdentity_ == targetIdentity &&
            !detail::isBandCRingDriftExceeded(explorer.chartMeters, residentPayload_.centerOriginChartMeters);
        if (residentReusable && !deferredGpuUploadPending_) {
            refreshResidentSolarIfNeeded();
            if (!uploadWithBudget(residentSolarDirectionChartUnit_, false, allowProgressiveStreaming,
                                  gpuUploadBudgetMilliseconds)) {
                return false;
            }
        }
    }

    const bool outerExtentExpansionRequired = activeState_.outerHalfExtentMeters + 1.0 < targetOuterHalfExtentMeters;
    const bool centerDriftExceeded =
        !deferredGpuUploadPending_ &&
        (activeState_.indexCount < 3U || activeState_.identity != targetIdentity || outerExtentExpansionRequired ||
         detail::isBandCRingDriftExceeded(explorer.chartMeters, activeState_.centerOriginChartMeters));
    if (centerDriftExceeded) {
        const auto incandescentFlags = detail::detectBandCAnnulusIncandescentLiveOverlays(
            explorer, *relief, planetRadiusMeters, targetCenterMeters);
        const bool needsImmediateColdBuild = !allowProgressiveStreaming;
        if (needsImmediateColdBuild) {
            cancelPendingAsyncBuild();
            residentPayload_ = buildBandCHorizonRingGeometry(explorer, *relief, planetRadiusMeters, targetCenterMeters,
                                                             normalizedSolar, workQueue, targetInnerHalfExtentMeters,
                                                             targetOuterHalfExtentMeters);
            residentPayloadIdentity_ = targetIdentity;
            residentSolarDirectionChartUnit_ = normalizedSolar;
            residentBakedWithIncandescentLiveBolide_ = incandescentFlags.hasIncandescentLiveBolide;
            residentBakedWithIncandescentLiveSeismic_ = incandescentFlags.hasIncandescentLiveSeismic;
            completedPyramidBuildCount_ += residentPayload_.valid ? 1U : 0U;
            if (!uploadWithBudget(normalizedSolar, false, false, -1.0)) {
                return false;
            }
        } else if (pendingAsyncBuild_ == nullptr || pendingAsyncBuild_->identity != targetIdentity ||
                   pendingAsyncBuild_->centerOriginChartMeters != targetCenterMeters ||
                   pendingAsyncBuild_->outerHalfExtentMeters < targetOuterHalfExtentMeters) {
            cancelPendingAsyncBuild();
            pendingAsyncBuild_ = detail::launchAsyncHorizonEnvelopeBuildJob<AsyncHorizonBuildJob>(
                targetIdentity, targetCenterMeters, targetInnerHalfExtentMeters, targetOuterHalfExtentMeters,
                normalizedSolar, incandescentFlags, explorer, *relief, planetRadiusMeters);
        }
    } else if (!deferredGpuUploadPending_ && residentPayload_.valid && residentPayloadIdentity_ == targetIdentity &&
               glm::dot(normalizedSolar, activeState_.solarDirectionChartUnit) < bandCSolarRefreshCosineThreshold) {
        refreshResidentSolarIfNeeded();
        if (!uploadWithBudget(normalizedSolar, true, allowProgressiveStreaming, gpuUploadBudgetMilliseconds)) {
            return false;
        }
    }

    refreshCoveredStaticChunkKeys(candidateStaticChunks);
    return true;
}

void HorizonEnvelopeRenderer::drawDepthPrepass(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                               const PlanetSurfaceUniforms& passUniforms) const noexcept {
    detail::issueHorizonEnvelopeDepthPrepassDraw(renderPass, commandBuffer, prepassDepthPipeline_, vertexStorageBuffer_,
                                                 indexBuffer_, activeState_.indexCount, passUniforms);
}

void HorizonEnvelopeRenderer::drawOpaque(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                         const PlanetSurfaceUniforms& surfaceUniforms,
                                         const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                                         const MagmaCrustShaderUniforms& magmaCrustUniforms,
                                         const SurfaceLightingClipmap* surfaceClipmap,
                                         const VolumetricCloudNoiseTextures* volumetricCloudNoise,
                                         const AtmosphereLookupTextures* atmosphereLookupTextures,
                                         bool useLinearHdrPipeline) const noexcept {
    SDL_GPUGraphicsPipeline* pipeline = useLinearHdrPipeline ? hdrOpaquePipeline_ : sdrOpaquePipeline_;
    detail::issueHorizonEnvelopeOpaqueDraw(renderPass, commandBuffer, pipeline, vertexStorageBuffer_, indexBuffer_,
                                           activeState_.indexCount, surfaceUniforms, atmosphereLookupUniforms,
                                           magmaCrustUniforms, surfaceClipmap, volumetricCloudNoise,
                                           atmosphereLookupTextures);
}

void HorizonEnvelopeRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && hasPendingUpload_) {
        committedState_ = activeState_;
    } else if (!wasSubmitted && pendingBufferMutation_) {
        committedState_ = activeState_ = {};
        coveredStaticChunkKeys_.clear();
    } else if (!wasSubmitted) {
        activeState_ = committedState_;
    }
    hasPendingUpload_ = pendingBufferMutation_ = false;
}

} // namespace derivean::render::world
