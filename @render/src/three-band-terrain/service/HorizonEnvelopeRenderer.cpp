#include "three-band-terrain/service/HorizonEnvelopeRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/AcquireThreeBandTerrainPipelines.hpp"
#include "three-band-terrain/fn/UploadThreeBandGpuBuffers.hpp"

#include <algorithm>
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
    }
    vertexStorageBuffer_ = indexBuffer_ = nullptr;
    vertexCapacityBytes_ = indexCapacityBytes_ = uploadedIndexCount_ = 0U;
    hdrOpaquePipeline_ = sdrOpaquePipeline_ = prepassDepthPipeline_ = nullptr;
    device_ = nullptr;
    uploadedIdentity_ = {};
    activeRingCenterMeters_ = {0.0, 0.0};
    maximumRingElevationMeters_ = 0.0;
    lastUploadedGeometryBytes_ = 0U;
    coveredStaticChunkKeys_.clear();
}

void HorizonEnvelopeRenderer::refreshCoveredStaticChunkKeys(std::span<const glm::vec4> candidateStaticChunks) {
    collectBandCCoveredStaticChunkKeys(candidateStaticChunks, activeRingCenterMeters_, hasDrawableRing(),
                                       coveredStaticChunkKeys_);
}

bool HorizonEnvelopeRenderer::uploadReadyPayload(SDL_GPUCommandBuffer* commandBuffer,
                                                 const BuiltBandCHorizonRingPayload& payload) {
    if (!payload.valid || payload.vertices.empty() || payload.triangleIndices.size() < 3U) {
        uploadedIndexCount_ = 0U;
        return true;
    }
    const auto vertexBytes = std::as_bytes(std::span<const HorizonRingGpuVertex>{payload.vertices});
    const auto indexBytes = std::as_bytes(std::span<const std::uint32_t>{payload.triangleIndices});
    if (!detail::ensureAndUploadGpuBufferBytes(device_, commandBuffer, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                                               vertexBytes, vertexStorageBuffer_, vertexCapacityBytes_) ||
        !detail::ensureAndUploadGpuBufferBytes(device_, commandBuffer, SDL_GPU_BUFFERUSAGE_INDEX, indexBytes,
                                               indexBuffer_, indexCapacityBytes_)) {
        return false;
    }
    uploadedIndexCount_ = static_cast<std::uint32_t>(payload.triangleIndices.size());
    activeRingCenterMeters_ = payload.centerOriginChartMeters;
    maximumRingElevationMeters_ = payload.maximumRingElevationMeters;
    lastUploadedGeometryBytes_ = vertexBytes.size() + indexBytes.size();
    return true;
}

bool HorizonEnvelopeRenderer::prepareAndUploadFrame(
    SDL_GPUCommandBuffer* commandBuffer, std::span<const glm::vec4> candidateStaticChunks,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief* relief,
    double planetRadiusMeters, const PlanetSurfaceUniforms& surfaceUniforms, core::WorkQueue* workQueue,
    bool allowProgressiveStreaming, std::uint64_t landingGeneration) {
    lastUploadedGeometryBytes_ = 0U;
    if (device_ == nullptr || commandBuffer == nullptr || !isVolumetricTerrainEligible(relief)) {
        uploadedIndexCount_ = 0U;
        coveredStaticChunkKeys_.clear();
        return true;
    }

    const auto& planetary = *relief->planetaryCells;
    const ThreeBandFrameIdentity targetIdentity =
        makeThreeBandFrameIdentity(explorer, planetary, planetRadiusMeters, landingGeneration);
    const glm::dvec2 targetCenterMeters = snapBandCHorizonRingCenterMeters(explorer.chartMeters);

    if (pendingAsyncBuild_ != nullptr && pendingAsyncBuild_->completed.load(std::memory_order_acquire)) {
        auto completedJob = std::move(pendingAsyncBuild_);
        if (completedJob->identity == targetIdentity && completedJob->payload.valid) {
            if (!uploadReadyPayload(commandBuffer, completedJob->payload)) {
                return false;
            }
            uploadedIdentity_ = completedJob->identity;
        }
    }

    const bool identityMatchesUploaded = uploadedIdentity_.initialized && uploadedIdentity_ == targetIdentity;
    const bool centerDriftExceeded =
        !identityMatchesUploaded ||
        std::max(std::abs(explorer.chartMeters.x - activeRingCenterMeters_.x),
                 std::abs(explorer.chartMeters.y - activeRingCenterMeters_.y)) > bandCMaximumRingReanchorDriftMeters;
    if (!identityMatchesUploaded) {
        uploadedIndexCount_ = 0U;
        coveredStaticChunkKeys_.clear();
    }

    if (centerDriftExceeded) {
        const glm::dvec3 solarDirectionChartUnit{static_cast<double>(surfaceUniforms.localSunAndCellsPerSide.x),
                                                 static_cast<double>(surfaceUniforms.localSunAndCellsPerSide.y),
                                                 static_cast<double>(surfaceUniforms.localSunAndCellsPerSide.z)};
        if (!allowProgressiveStreaming) {
            cancelPendingAsyncBuild();
            const BuiltBandCHorizonRingPayload builtPayload = buildBandCHorizonRingGeometry(
                explorer, planetary, planetRadiusMeters, targetCenterMeters, solarDirectionChartUnit, workQueue);
            if (!uploadReadyPayload(commandBuffer, builtPayload)) {
                return false;
            }
            uploadedIdentity_ = targetIdentity;
        } else {
            const bool alreadyBuildingTarget = pendingAsyncBuild_ != nullptr &&
                                               pendingAsyncBuild_->identity == targetIdentity &&
                                               pendingAsyncBuild_->centerOriginChartMeters == targetCenterMeters;
            if (!alreadyBuildingTarget) {
                cancelPendingAsyncBuild();
                auto job = std::make_unique<AsyncHorizonBuildJob>();
                job->identity = targetIdentity;
                job->centerOriginChartMeters = targetCenterMeters;
                const auto planetaryHandle = relief->planetaryCells;
                const engine::surfaceExplorer::SurfaceExplorer explorerSnapshot = explorer;
                AsyncHorizonBuildJob* rawJob = job.get();
                job->workerThread = std::jthread([rawJob, explorerSnapshot, planetaryHandle, planetRadiusMeters,
                                                  targetCenterMeters, solarDirectionChartUnit]() {
                    core::WorkQueue backgroundQueue(2U);
                    rawJob->payload =
                        buildBandCHorizonRingGeometry(explorerSnapshot, *planetaryHandle, planetRadiusMeters,
                                                      targetCenterMeters, solarDirectionChartUnit, &backgroundQueue);
                    rawJob->completed.store(true, std::memory_order_release);
                });
                pendingAsyncBuild_ = std::move(job);
            }
        }
    }

    refreshCoveredStaticChunkKeys(candidateStaticChunks);
    return true;
}

void HorizonEnvelopeRenderer::drawDepthPrepass(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                               const PlanetSurfaceUniforms& passUniforms) const noexcept {
    if (!hasDrawableRing() || prepassDepthPipeline_ == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, prepassDepthPipeline_);
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer_, 1U);
    const SDL_GPUBufferBinding indexBinding{indexBuffer_, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_32BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));
    SDL_DrawGPUIndexedPrimitives(renderPass, uploadedIndexCount_, 1U, 0U, 0, 0U);
}

void HorizonEnvelopeRenderer::drawOpaque(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                         const PlanetSurfaceUniforms& surfaceUniforms,
                                         const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                                         const SurfaceLightingClipmap* surfaceClipmap,
                                         const VolumetricCloudNoiseTextures* volumetricCloudNoise,
                                         const AtmosphereLookupTextures* atmosphereLookupTextures,
                                         bool useLinearHdrPipeline) const noexcept {
    if (!hasDrawableRing()) {
        return;
    }
    SDL_GPUGraphicsPipeline* pipeline = useLinearHdrPipeline ? hdrOpaquePipeline_ : sdrOpaquePipeline_;
    if (pipeline == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    if (surfaceClipmap != nullptr) {
        surfaceClipmap->bind(renderPass);
    }
    if (volumetricCloudNoise != nullptr) {
        volumetricCloudNoise->bind(renderPass, 3U);
    }
    if (atmosphereLookupTextures != nullptr) {
        atmosphereLookupTextures->bind(renderPass, 5U);
    }
    const AtmosphereLookupSamplingUniforms resolvedLookup =
        atmosphereLookupUniforms != nullptr ? *atmosphereLookupUniforms : AtmosphereLookupSamplingUniforms{};
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookup, sizeof(resolvedLookup));
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer_, 1U);
    const SDL_GPUBufferBinding indexBinding{indexBuffer_, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_32BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_DrawGPUIndexedPrimitives(renderPass, uploadedIndexCount_, 1U, 0U, 0, 0U);
}

void HorizonEnvelopeRenderer::finishSubmission(bool wasSubmitted) noexcept {
    static_cast<void>(wasSubmitted);
}

} // namespace derivean::render::world
