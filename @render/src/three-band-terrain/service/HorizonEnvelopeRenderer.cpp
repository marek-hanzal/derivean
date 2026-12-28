#include "three-band-terrain/service/HorizonEnvelopeRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/AcquireThreeBandTerrainPipelines.hpp"
#include "three-band-terrain/fn/InternalHorizonEnvelopeGpuDispatch.hpp"
#include "three-band-terrain/fn/UploadThreeBandGpuBuffers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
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

void HorizonEnvelopeRenderer::cancelPendingAsyncBuild() noexcept {
    pendingAsyncBuild_.reset();
}

void HorizonEnvelopeRenderer::release() noexcept {
    cancelPendingAsyncBuild();
    if (device_ != nullptr) {
        if (vertexStorageBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, vertexStorageBuffer_);
        }
        if (indexBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, indexBuffer_);
        }
        if (uploadTransferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, uploadTransferBuffer_);
        }
    }
    vertexStorageBuffer_ = indexBuffer_ = nullptr;
    uploadTransferBuffer_ = nullptr;
    vertexCapacityBytes_ = indexCapacityBytes_ = uploadTransferCapacityBytes_ = 0U;
    hdrOpaquePipeline_ = sdrOpaquePipeline_ = prepassDepthPipeline_ = nullptr;
    device_ = nullptr;
    committedState_ = activeState_ = {};
    residentPayload_ = {};
    residentPayloadIdentity_ = {};
    residentSolarDirectionChartUnit_ = {0.0, 1.0, 0.0};
    hasPendingUpload_ = pendingBufferMutation_ = false;
    completedPyramidBuildCount_ = solarShadowRefreshCount_ = 0U;
    lastUploadedGeometryBytes_ = 0U;
    coveredStaticChunkKeys_.clear();
}

void HorizonEnvelopeRenderer::refreshCoveredStaticChunkKeys(std::span<const glm::vec4> candidateStaticChunks) {
    collectBandCCoveredStaticChunkKeys(candidateStaticChunks, activeState_.centerOriginChartMeters, hasDrawableRing(),
                                       coveredStaticChunkKeys_);
}

bool HorizonEnvelopeRenderer::uploadResidentPayload(SDL_GPUCommandBuffer* commandBuffer,
                                                    const ThreeBandFrameIdentity& identity,
                                                    glm::dvec3 solarDirectionChartUnit, bool vertexBufferOnly) {
    if (!residentPayload_.valid || residentPayload_.vertices.empty() || residentPayload_.triangleIndices.size() < 3U) {
        activeState_.indexCount = 0U;
        return true;
    }
    pendingBufferMutation_ = true;
    const auto vertexBytes = std::as_bytes(std::span<const HorizonRingGpuVertex>{residentPayload_.vertices});
    const auto indexBytes = (!vertexBufferOnly || indexBuffer_ == nullptr)
                                ? std::as_bytes(std::span<const std::uint32_t>{residentPayload_.triangleIndices})
                                : std::span<const std::byte>{};
    const std::array<detail::GpuBufferUploadSlice, 2U> uploadSlices{{
        {SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, vertexBytes, &vertexStorageBuffer_, &vertexCapacityBytes_},
        {SDL_GPU_BUFFERUSAGE_INDEX, indexBytes, &indexBuffer_, &indexCapacityBytes_},
    }};
    if (!detail::ensureAndUploadGpuBufferBatch(device_, commandBuffer, uploadSlices, uploadTransferBuffer_,
                                               uploadTransferCapacityBytes_)) {
        return false;
    }
    activeState_ = HorizonRingSubmissionState{
        .identity = identity,
        .centerOriginChartMeters = residentPayload_.centerOriginChartMeters,
        .solarDirectionChartUnit = solarDirectionChartUnit,
        .maximumRingElevationMeters = residentPayload_.maximumRingElevationMeters,
        .indexCount = static_cast<std::uint32_t>(residentPayload_.triangleIndices.size()),
    };
    lastUploadedGeometryBytes_ = vertexBytes.size() + indexBytes.size();
    hasPendingUpload_ = pendingBufferMutation_ = true;
    return true;
}

bool HorizonEnvelopeRenderer::prepareAndUploadFrame(
    SDL_GPUCommandBuffer* commandBuffer, std::span<const glm::vec4> candidateStaticChunks,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief* relief,
    double planetRadiusMeters, const PlanetSurfaceUniforms& surfaceUniforms, core::WorkQueue* workQueue,
    bool allowProgressiveStreaming, std::uint64_t landingGeneration) {
    lastUploadedGeometryBytes_ = 0U;
    hasPendingUpload_ = pendingBufferMutation_ = false;
    activeState_ = committedState_;
    if (device_ == nullptr || commandBuffer == nullptr || !isVolumetricTerrainEligible(relief)) {
        activeState_.indexCount = 0U;
        coveredStaticChunkKeys_.clear();
        return true;
    }

    const ThreeBandFrameIdentity targetIdentity =
        makeThreeBandFrameIdentity(explorer, *relief, planetRadiusMeters, landingGeneration);
    const glm::dvec2 targetCenterMeters = snapBandCHorizonRingCenterMeters(explorer.chartMeters);
    const glm::dvec3 normalizedSolar = detail::normalizeSolarDirectionChartUnit(surfaceUniforms);

    const auto refreshResidentSolarIfNeeded = [&]() {
        if (glm::dot(normalizedSolar, residentSolarDirectionChartUnit_) < bandCSolarRefreshCosineThreshold) {
            refreshBandCHorizonSolarShadows(residentPayload_, normalizedSolar, workQueue);
            residentSolarDirectionChartUnit_ = normalizedSolar;
            ++solarShadowRefreshCount_;
        }
    };

    if (pendingAsyncBuild_ != nullptr && pendingAsyncBuild_->completed.load(std::memory_order_acquire)) {
        auto completedJob = std::move(pendingAsyncBuild_);
        if (completedJob->identity == targetIdentity && completedJob->payload.valid) {
            residentPayload_ = std::move(completedJob->payload);
            residentPayloadIdentity_ = completedJob->identity;
            residentSolarDirectionChartUnit_ = completedJob->solarDirectionChartUnit;
            ++completedPyramidBuildCount_;
            refreshResidentSolarIfNeeded();
            if (!uploadResidentPayload(commandBuffer, targetIdentity, residentSolarDirectionChartUnit_, false)) {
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
        if (residentReusable) {
            refreshResidentSolarIfNeeded();
            if (!uploadResidentPayload(commandBuffer, targetIdentity, residentSolarDirectionChartUnit_, false)) {
                return false;
            }
        }
    }

    const bool centerDriftExceeded =
        activeState_.indexCount < 3U || activeState_.identity != targetIdentity ||
        detail::isBandCRingDriftExceeded(explorer.chartMeters, activeState_.centerOriginChartMeters);

    if (centerDriftExceeded) {
        if (!allowProgressiveStreaming) {
            cancelPendingAsyncBuild();
            residentPayload_ = buildBandCHorizonRingGeometry(explorer, *relief, planetRadiusMeters, targetCenterMeters,
                                                             normalizedSolar, workQueue);
            residentPayloadIdentity_ = targetIdentity;
            residentSolarDirectionChartUnit_ = normalizedSolar;
            completedPyramidBuildCount_ += residentPayload_.valid ? 1U : 0U;
            if (!uploadResidentPayload(commandBuffer, targetIdentity, normalizedSolar, false)) {
                return false;
            }
        } else if (pendingAsyncBuild_ == nullptr || pendingAsyncBuild_->identity != targetIdentity ||
                   pendingAsyncBuild_->centerOriginChartMeters != targetCenterMeters) {
            cancelPendingAsyncBuild();
            auto job = std::make_unique<AsyncHorizonBuildJob>();
            job->identity = targetIdentity;
            job->centerOriginChartMeters = targetCenterMeters;
            job->solarDirectionChartUnit = normalizedSolar;
            const auto reliefSnapshot = detail::snapshotImmutableSurfaceReliefForAsyncBuild(*relief);
            const auto explorerSnapshot = explorer;
            AsyncHorizonBuildJob* rawJob = job.get();
            job->workerThread = std::jthread([rawJob, explorerSnapshot, reliefSnapshot, planetRadiusMeters,
                                              targetCenterMeters, normalizedSolar]() {
                core::WorkQueue backgroundQueue(2U);
                rawJob->payload = buildBandCHorizonRingGeometry(explorerSnapshot, reliefSnapshot, planetRadiusMeters,
                                                                targetCenterMeters, normalizedSolar, &backgroundQueue);
                rawJob->completed.store(true, std::memory_order_release);
            });
            pendingAsyncBuild_ = std::move(job);
        }
    } else if (residentPayload_.valid && residentPayloadIdentity_ == targetIdentity &&
               glm::dot(normalizedSolar, activeState_.solarDirectionChartUnit) < bandCSolarRefreshCosineThreshold) {
        refreshResidentSolarIfNeeded();
        if (!uploadResidentPayload(commandBuffer, targetIdentity, normalizedSolar, true)) {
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
                                         const SurfaceLightingClipmap* surfaceClipmap,
                                         const VolumetricCloudNoiseTextures* volumetricCloudNoise,
                                         const AtmosphereLookupTextures* atmosphereLookupTextures,
                                         bool useLinearHdrPipeline) const noexcept {
    SDL_GPUGraphicsPipeline* pipeline = useLinearHdrPipeline ? hdrOpaquePipeline_ : sdrOpaquePipeline_;
    detail::issueHorizonEnvelopeOpaqueDraw(renderPass, commandBuffer, pipeline, vertexStorageBuffer_, indexBuffer_,
                                           activeState_.indexCount, surfaceUniforms, atmosphereLookupUniforms,
                                           surfaceClipmap, volumetricCloudNoise, atmosphereLookupTextures);
}

void HorizonEnvelopeRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        if (hasPendingUpload_) {
            committedState_ = activeState_;
        }
    } else if (pendingBufferMutation_) {
        committedState_ = {};
        activeState_ = {};
        coveredStaticChunkKeys_.clear();
    } else {
        activeState_ = committedState_;
    }
    hasPendingUpload_ = pendingBufferMutation_ = false;
}

} // namespace derivean::render::world
